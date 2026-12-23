#!/usr/bin/env python3
"""Agent 1.0 本地可视化服务。

零额外依赖：只用 Python 标准库做 HTTP 服务，复用 agent1.py 里已经测试过的
PDF 读取与规则提取逻辑，把“自动阅读论文 -> 识别实验数据 -> 输出表格”的
过程用 SSE 实时推送到浏览器。

运行：
    uv run python web/server.py --port 8760
然后浏览器打开 http://127.0.0.1:8760
"""

from __future__ import annotations

import csv
import hashlib
import html
import json
import mimetypes
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, fields
from datetime import date
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

PROJECT_DIR = Path(__file__).resolve().parents[1]
STATIC_DIR = Path(__file__).resolve().parent / "static"
sys.path.insert(0, str(PROJECT_DIR))

import agent1  # noqa: E402  (path is set above)
import structures  # noqa: E402

PAPERS_DIR = PROJECT_DIR / "papers"
MANIFEST_PATH = PAPERS_DIR / "paper_manifest.csv"
OUTPUTS_DIR = PROJECT_DIR / "outputs"
CACHE_DIR = PROJECT_DIR / "work" / "web_cache"
THUMB_DIR = CACHE_DIR / "thumbs"

CACHE_DIR.mkdir(parents=True, exist_ok=True)
THUMB_DIR.mkdir(parents=True, exist_ok=True)

# DOI 解析配置。以下来源都免费、不需要密钥，全部走“礼貌池”邮箱。
CONTACT_EMAIL = "agent1-local@example.com"
OPENALEX = "https://api.openalex.org/works/doi:{doi}?mailto={mail}"
UNPAYWALL = "https://api.unpaywall.org/v2/{doi}?email={mail}"
CROSSREF = "https://api.crossref.org/works/{doi}?mailto={mail}"
EUROPEPMC_SEARCH = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    "?query=DOI:%22{doi}%22&format=json&resultType=core&pageSize=5"
)
PMC_OA = "https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmcid}&format=pdf"
USER_AGENT = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
    "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/122.0 Safari/537.36 "
    f"Agent1DOI/1.0 (mailto:{CONTACT_EMAIL})"
)
MAX_UPLOAD_BYTES = 80 * 1024 * 1024  # 单篇 PDF 上限 80 MB

# 最近一次运行的候选结果，供 /api/candidates 返回。
_LAST_RUN: dict[str, object] = {
    "candidates": [],
    "conditions": [],
    "coverage": [],
    "molecules": [],
    "relevance": [],
    "structures": [],
    "finished_at": None,
}
_RUN_LOCK = threading.Lock()


def find_binary(name: str) -> str | None:
    """找到 poppler 工具（pdftotext / pdftoppm / pdfinfo）。"""
    found = shutil.which(name)
    if found:
        return found
    pdftotext = agent1.find_pdftotext()
    if pdftotext:
        sibling = Path(pdftotext).with_name(name)
        if sibling.is_file():
            return str(sibling)
    return None


def load_manifest() -> dict[str, dict[str, str]]:
    return agent1.load_manifest(MANIFEST_PATH)


def list_papers() -> list[dict[str, object]]:
    """列出 papers/ 里的 PDF，并合并 manifest 和上次覆盖率信息。"""
    manifest = load_manifest()
    coverage = {row["paper_id"]: row for row in read_coverage()}
    papers: list[dict[str, object]] = []
    for pdf_path in sorted(PAPERS_DIR.glob("*.pdf")):
        meta = agent1.metadata_for(pdf_path, [], manifest)
        paper_id = meta["paper_id"]
        cov = coverage.get(paper_id)
        papers.append(
            {
                "paper_id": paper_id,
                "file_name": pdf_path.name,
                "title": meta["title"],
                "journal": meta["journal"],
                "year": meta["year"],
                "doi": meta["doi"],
                "size_kb": round(pdf_path.stat().st_size / 1024),
                "status": (cov or {}).get("status", ""),
                "pages": (cov or {}).get("pages", ""),
                "candidate_rows": (cov or {}).get("candidate_rows", ""),
                "thumb": f"/api/page-image?paper={paper_id}&page=1",
            }
        )
    return papers


def read_coverage() -> list[dict[str, str]]:
    path = OUTPUTS_DIR / "coverage.csv"
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_candidates_csv() -> list[dict[str, str]]:
    path = OUTPUTS_DIR / "conductance_candidates.csv"
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_csv_rows(name: str) -> list[dict[str, str]]:
    path = OUTPUTS_DIR / name
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_molecules_csv() -> list[dict[str, str]]:
    return read_csv_rows("molecule_conductance.csv")


def read_conditions_csv() -> list[dict[str, str]]:
    return read_csv_rows("value_conditions.csv")


def read_structures_csv() -> list[dict[str, str]]:
    return read_csv_rows("molecule_structures.csv")


def read_relevance_csv() -> list[dict[str, str]]:
    return read_csv_rows("paper_relevance.csv")


def structure_image_path(cid: str) -> Path | None:
    """Return a cached PubChem PNG only for a strict numeric CID."""
    text = str(cid or "").strip()
    if not re.fullmatch(r"[0-9]+", text):
        return None
    root = (OUTPUTS_DIR / "structure_images").resolve()
    target = (root / f"pubchem_{text}.png").resolve()
    if target.parent != root or not target.is_file():
        return None
    if not structures.is_valid_png(target):
        return None
    return target


# ------------------------- 人工覆盖：分子命名与复核结论 -------------------------

_LABEL_OVERRIDES_PATH = OUTPUTS_DIR / "molecule_label_overrides.json"
_STRUCTURE_OVERRIDES_PATH = OUTPUTS_DIR / "structure_overrides.json"
_REVIEW_OVERRIDES_PATH = OUTPUTS_DIR / "candidate_review_overrides.json"
_MOLECULE_FIELDS = {field.name for field in fields(agent1.MoleculeRow)}
_CANDIDATE_FIELDS = {field.name for field in fields(agent1.Candidate)}
_OVERRIDE_LOCK = threading.Lock()


def row_identifier(row: dict) -> str:
    """分子行的稳定标识：优先用持久化的 row_id，老数据退回 论文::标号。"""
    rid = str(row.get("row_id") or "").strip()
    if rid:
        return rid
    return f"{row.get('paper_id', '')}::{row.get('molecule_label', '')}"


def candidate_identifier(row: dict) -> str:
    """候选行的稳定标识：由关键字段哈希得到，跨重启保持不变。"""
    existing = str(row.get("candidate_id") or "").strip()
    if existing:
        return existing
    raw = "||".join(
        [
            str(row.get("paper_id", "")),
            str(row.get("page", "")),
            str(row.get("molecule_label", "")),
            str(row.get("conductance_as_reported", "")),
            str(row.get("conductance_G0", "")),
            str(row.get("evidence_quote", ""))[:180],
        ]
    )
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


def _read_overrides(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(data, dict):
        return {}
    return {str(key): str(value) for key, value in data.items() if str(value).strip()}


def _write_overrides(path: Path, overrides: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(overrides, ensure_ascii=False, indent=2), encoding="utf-8")


def _molecule_kwargs(row: dict) -> dict:
    """只保留 MoleculeRow 认识的字段，便于用 **kwargs 重建对象。"""
    return {name: row.get(name, "") for name in _MOLECULE_FIELDS}


def _candidate_kwargs(row: dict) -> dict:
    return {name: row.get(name, "") for name in _CANDIDATE_FIELDS}


def apply_label_overrides(rows: list[dict]) -> list[dict]:
    """把手动命名叠加到分子行上，返回可直接展示/落盘的副本。

    额外附带 label_edited / label_editable 两个只读标记，不写入 CSV/Excel。
    """
    overrides = _read_overrides(_LABEL_OVERRIDES_PATH)
    view: list[dict] = []
    for row in rows:
        item = dict(row)
        rid = row_identifier(item)
        item["row_id"] = rid
        edited = overrides.get(rid)
        if edited:
            item["molecule_label"] = edited
            notes = [n for n in str(item.get("review_notes") or "").split("；") if n]
            notes = [n for n in notes if "未给出明确分子标号" not in n]
            item["review_notes"] = "；".join(notes)
            if not notes and str(item.get("needs_review")) in ("1", "1.0", "True", "true"):
                item["needs_review"] = 0
        item["label_edited"] = bool(edited)
        item["label_editable"] = True
        view.append(item)
    return view


def apply_candidate_reviews(rows: list[dict]) -> list[dict]:
    """把手动复核结论叠加到候选行上：confirmed=已确认，review=待复核。"""
    overrides = _read_overrides(_REVIEW_OVERRIDES_PATH)
    view: list[dict] = []
    for row in rows:
        item = dict(row)
        cid = candidate_identifier(item)
        item["candidate_id"] = cid
        decision = overrides.get(cid)
        if decision == "confirmed":
            item["needs_review"] = 0
            item["review_edited"] = True
        elif decision == "review":
            item["needs_review"] = 1
            item["review_edited"] = True
        else:
            item["review_edited"] = False
        view.append(item)
    return view


def _structure_resolver() -> structures.PubChemResolver | None:
    try:
        return structures.PubChemResolver(
            agent1.PUBCHEM_CACHE_PATH,
            agent1.STRUCTURE_IMAGE_DIR,
        )
    except Exception:  # noqa: BLE001 - PubChem must never block the web UI
        return None


def _load_structure_override_map() -> dict[str, dict[str, str]]:
    try:
        return structures._read_structure_overrides(_STRUCTURE_OVERRIDES_PATH)
    except Exception:  # noqa: BLE001 - malformed overrides act as no overrides
        return {}


def _flag_molecule_edits(
    molecules: list[dict],
    structures_rows: list[dict],
) -> list[dict]:
    """Attach read-only edit flags without changing persisted data."""
    overrides = _load_structure_override_map()
    structure_to_molecules: dict[str, set[str]] = {}
    for row in structures_rows:
        structure_id = str(row.get("row_id") or "").strip()
        linked = {
            item.strip()
            for item in re.split(r"[;,]", str(row.get("molecule_row_ids") or ""))
            if item.strip()
        }
        if structure_id:
            structure_to_molecules[structure_id] = linked

    view: list[dict] = []
    for raw in molecules:
        row = dict(raw)
        row_id = str(row.get("row_id") or "").strip()
        structure_id = str(row.get("structure_row_id") or "").strip()
        edited = any(
            key == row_id
            or key == structure_id
            or row_id in linked
            for key, linked in (
                (override_key, structure_to_molecules.get(override_key, set()))
                for override_key in overrides
            )
        )
        row["label_edited"] = bool(edited)
        row["label_editable"] = True
        view.append(row)
    return view


def build_output_views(
    candidate_rows: list[dict],
    molecule_rows: list[dict],
    relevance_rows: list[dict],
    coverage_rows: list[dict],
    condition_rows: list[dict] | None = None,
    structure_rows: list[dict] | None = None,
) -> dict[str, list[dict]]:
    """Apply manual structure overrides and link IDs across all six tables."""
    raw_structures = [
        {name: str(row.get(name, "") or "") for name in structures.STRUCTURE_FIELDS}
        for row in (structure_rows or [])
    ]
    overlaid = structures.apply_structure_overrides(
        raw_structures,
        _STRUCTURE_OVERRIDES_PATH,
        resolver=_structure_resolver(),
        download_images=True,
    )
    molecules, candidates, conditions, linked_structures = (
        structures.sync_structure_to_tables(
            overlaid,
            molecule_rows,
            candidate_rows,
            condition_rows or [],
        )
    )
    candidates_view = apply_candidate_reviews(candidates)
    molecules_view = _flag_molecule_edits(molecules, linked_structures)
    override_keys = set(_load_structure_override_map())
    for row in linked_structures:
        row["label_editable"] = True
        row_id = str(row.get("row_id") or "").strip()
        linked_ids = {
            item.strip()
            for item in re.split(r"[;,]", str(row.get("molecule_row_ids") or ""))
            if item.strip()
        }
        row["label_edited"] = row_id in override_keys or bool(
            linked_ids & override_keys
        )
    return {
        "candidates": candidates_view,
        "molecules": molecules_view,
        "conditions": conditions,
        "structures": linked_structures,
        "relevance": [dict(row) for row in relevance_rows],
        "coverage": [dict(row) for row in coverage_rows],
    }


def write_all_outputs(
    candidate_rows: list[dict],
    molecule_rows: list[dict],
    relevance_rows: list[dict],
    coverage_rows: list[dict],
    condition_rows: list[dict] | None = None,
    structure_rows: list[dict] | None = None,
) -> dict[str, list[dict]]:
    """套用人工覆盖后，写出六张 CSV、覆盖率与七页 Excel。"""
    views = build_output_views(
        candidate_rows,
        molecule_rows,
        relevance_rows,
        coverage_rows,
        condition_rows,
        structure_rows,
    )
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)
    agent1.write_csv(
        views["candidates"], OUTPUTS_DIR / "conductance_candidates.csv"
    )
    agent1.write_molecules(
        views["molecules"], OUTPUTS_DIR / "molecule_conductance.csv"
    )
    agent1.write_conditions(
        views["conditions"], OUTPUTS_DIR / "value_conditions.csv"
    )
    structures.write_structures(
        views["structures"], OUTPUTS_DIR / "molecule_structures.csv"
    )
    if views["relevance"]:
        agent1.write_relevance(
            views["relevance"], OUTPUTS_DIR / "paper_relevance.csv"
        )
    if views["coverage"]:
        agent1.write_coverage(views["coverage"], OUTPUTS_DIR / "coverage.csv")
    try:
        agent1.write_xlsx(
            views["candidates"],
            OUTPUTS_DIR / "conductance_candidates.xlsx",
            relevance=views["relevance"] or None,
            molecules=views["molecules"] or None,
            coverage=views["coverage"] or None,
            conditions=views["conditions"],
            structures=views["structures"],
        )
    except Exception:  # noqa: BLE001 - Excel 是附加产物，失败不应阻断覆盖
        pass
    return views


def _raw_run_tables() -> dict[str, list[dict]]:
    with _RUN_LOCK:
        candidates = list(_LAST_RUN.get("candidates") or [])
        molecules = list(_LAST_RUN.get("molecules") or [])
        conditions = list(_LAST_RUN.get("conditions") or [])
        structures_rows = list(_LAST_RUN.get("structures") or [])
        relevance = list(_LAST_RUN.get("relevance") or [])
        coverage = list(_LAST_RUN.get("coverage") or [])
    if not candidates:
        candidates = read_candidates_csv()
    if not molecules:
        molecules = read_molecules_csv()
    if not conditions:
        conditions = read_conditions_csv()
    if not structures_rows:
        structures_rows = read_structures_csv()
    if not relevance:
        relevance = read_relevance_csv()
    if not coverage:
        coverage = read_coverage()
    return {
        "candidates": candidates,
        "molecules": molecules,
        "conditions": conditions,
        "structures": structures_rows,
        "relevance": relevance,
        "coverage": coverage,
    }


def rebuild_outputs() -> dict[str, list[dict]]:
    """应用所有人工覆盖后重写全部产物，返回六张表的当前视图。"""
    tables = _raw_run_tables()
    return write_all_outputs(
        tables["candidates"],
        tables["molecules"],
        tables["relevance"],
        tables["coverage"],
        tables["conditions"],
        tables["structures"],
    )

def page_image(paper_id: str, page: int) -> Path | None:
    """把某一页 PDF 渲染成 PNG（带缓存）。"""
    pdf_path = resolve_pdf(paper_id)
    if not pdf_path:
        return None
    cache_path = THUMB_DIR / f"{agent1.safe_id(paper_id)}_{page}.png"
    if cache_path.exists() and cache_path.stat().st_size > 0:
        return cache_path
    pdftoppm = find_binary("pdftoppm")
    if not pdftoppm:
        return None
    prefix = cache_path.with_suffix("")
    subprocess.run(
        [
            pdftoppm,
            "-png",
            "-r",
            "90",
            "-f",
            str(page),
            "-l",
            str(page),
            "-singlefile",
            str(pdf_path),
            str(prefix),
        ],
        check=False,
        capture_output=True,
    )
    return cache_path if cache_path.exists() else None


def read_paper_pages(paper_id: str) -> list[str]:
    pdf_path = resolve_pdf(paper_id)
    if not pdf_path:
        return []
    try:
        return agent1.extract_pdf_pages(pdf_path)
    except RuntimeError:
        return []


def resolve_pdf(paper_id: str) -> Path | None:
    """把 paper_id（可能是文件名或 manifest 里的 id）解析成磁盘上的 PDF。"""
    if not paper_id:
        return None
    manifest = load_manifest()
    row = manifest.get(paper_id)
    if row and row.get("file_name"):
        candidate = PAPERS_DIR / row["file_name"]
        if candidate.is_file():
            return candidate
    for pdf_path in sorted(PAPERS_DIR.glob("*.pdf")):
        if pdf_path.name == paper_id or agent1.safe_id(pdf_path.stem) == agent1.safe_id(paper_id):
            return pdf_path
    for pdf_path in sorted(PAPERS_DIR.glob("*.pdf")):
        row2 = manifest.get(pdf_path.name) or {}
        if (row2.get("paper_id") or "") == paper_id:
            return pdf_path
    return None


# --------------------------- 新增文献：上传 / DOI ---------------------------


def display_stem(name: str) -> str:
    """保留中文等字符、只清理文件系统不安全的符号，得到展示用文件名主干。"""
    stem = Path(str(name)).stem.strip()
    stem = re.sub(r'[\\/:*?"<>|\x00-\x1f]+', "_", stem)
    stem = re.sub(r"\s+", " ", stem).strip(" .")
    return stem[:80] or "paper"


def paper_id_for(stem: str) -> str:
    """生成 URL 安全的 paper_id；中文名等无法转写时用内容哈希保证唯一。"""
    slug = re.sub(r"[^A-Za-z0-9._-]+", "-", stem).strip("-._")
    if len(re.sub(r"[^A-Za-z0-9]", "", slug)) < 2:
        slug = "p" + hashlib.sha1(stem.encode("utf-8")).hexdigest()[:10]
    return slug[:64]


def unique_paper_path(name: str) -> Path:
    """根据上传文件名生成不覆盖已有 PDF 的目标路径（保留可读名字）。"""
    stem = display_stem(name)
    candidate = PAPERS_DIR / f"{stem}.pdf"
    index = 1
    while candidate.exists():
        candidate = PAPERS_DIR / f"{stem}_{index}.pdf"
        index += 1
    return candidate


def save_pdf_bytes(name: str, data: bytes) -> Path:
    if not data:
        raise ValueError("文件为空")
    if not data[:1024].lstrip().startswith(b"%PDF"):
        raise ValueError("这不是一个有效的 PDF 文件")
    PAPERS_DIR.mkdir(parents=True, exist_ok=True)
    path = unique_paper_path(name)
    path.write_bytes(data)
    return path


def http_get_bytes(url: str, timeout: int = 40) -> tuple[bytes, str]:
    """下载 URL 内容，返回 (bytes, content_type)。

    优先使用系统 curl：部分受限环境里 Python 的 urllib 走 HTTPS 会被对端重置，
    而 curl 正常。curl 不可用时回退到 urllib。
    """
    curl = shutil.which("curl") or "/usr/bin/curl"
    if Path(curl).exists():
        with tempfile.NamedTemporaryFile(delete=False) as handle:
            tmp_path = Path(handle.name)
        try:
            proc = subprocess.run(
                [
                    curl,
                    "-sL",
                    "-m",
                    str(timeout),
                    "-A",
                    USER_AGENT,
                    "-H",
                    "Accept: */*",
                    "-o",
                    str(tmp_path),
                    "-w",
                    "%{http_code} %{content_type}",
                    url,
                ],
                capture_output=True,
            )
            meta = proc.stdout.decode("utf-8", "replace").strip().split()
            status = int(meta[0]) if meta and meta[0].isdigit() else 0
            content_type = meta[1] if len(meta) > 1 else ""
            if proc.returncode != 0:
                raise urllib.error.URLError(f"curl 退出码 {proc.returncode}")
            if status >= 400 or status == 0:
                raise urllib.error.HTTPError(url, status, f"HTTP {status}", None, None)
            data = tmp_path.read_bytes()
            if len(data) > MAX_UPLOAD_BYTES:
                raise ValueError("下载内容超过 80 MB 上限")
            return data, content_type
        finally:
            tmp_path.unlink(missing_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "*/*"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read(), response.headers.get_content_type()


def normalize_doi(raw: str) -> str:
    doi = (raw or "").strip()
    doi = urllib.parse.unquote(doi)
    doi = doi.split("?", 1)[0].split("#", 1)[0]
    doi = doi.replace("doi:", "").replace("DOI:", "").strip()
    for prefix in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/"):
        if doi.lower().startswith(prefix):
            doi = doi[len(prefix):]
    return doi.strip()


def openalex_lookup(doi: str) -> dict[str, object]:
    """用 OpenAlex 查询 DOI 的元数据与开放获取 PDF 链接。"""
    url = OPENALEX.format(doi=urllib.parse.quote(doi, safe=""), mail=urllib.parse.quote(CONTACT_EMAIL))
    data, _ = http_get_bytes(url)
    work = json.loads(data.decode("utf-8", "replace"))
    best = work.get("best_oa_location") or {}
    pdf_url = best.get("pdf_url")
    license_ = best.get("license") or ""
    if not pdf_url:
        for location in work.get("locations") or []:
            candidate = (location or {}).get("pdf_url")
            if candidate:
                pdf_url = candidate
                license_ = license_ or ((location or {}).get("license") or "")
                break
    source = ((work.get("primary_location") or {}).get("source") or {})
    return {
        "title": work.get("title") or "",
        "year": str(work.get("publication_year") or ""),
        "journal": source.get("display_name") or "",
        "is_oa": bool((work.get("open_access") or {}).get("is_oa")),
        "pdf_url": pdf_url,
        "landing": ((work.get("open_access") or {}).get("oa_url")) or "",
        "license": license_,
    }


def unpaywall_lookup(doi: str) -> dict[str, object]:
    """用 Unpaywall 补充开放获取 PDF 链接（best_oa_location + 全部 oa_locations）。"""
    url = UNPAYWALL.format(doi=urllib.parse.quote(doi, safe=""), mail=urllib.parse.quote(CONTACT_EMAIL))
    data, _ = http_get_bytes(url)
    record = json.loads(data.decode("utf-8", "replace"))
    pdf_urls: list[str] = []
    landing = ""
    license_ = ""
    best = record.get("best_oa_location") or {}
    if best.get("url_for_pdf"):
        pdf_urls.append(best["url_for_pdf"])
    landing = best.get("url_for_landing_page") or ""
    license_ = best.get("license") or ""
    for location in record.get("oa_locations") or []:
        candidate = (location or {}).get("url_for_pdf")
        if candidate and candidate not in pdf_urls:
            pdf_urls.append(candidate)
        if not landing:
            landing = (location or {}).get("url_for_landing_page") or ""
    return {
        "title": (record.get("title") or ""),
        "year": str(record.get("year") or ""),
        "journal": (record.get("journal_name") or ""),
        "is_oa": bool(record.get("is_oa")),
        "pdf_urls": pdf_urls,
        "landing": landing,
        "license": license_,
    }


def crossref_lookup(doi: str) -> dict[str, object]:
    """用 Crossref 补充元数据，并抓取记录里的 PDF 直链与 landing 页。"""
    url = CROSSREF.format(doi=urllib.parse.quote(doi, safe=""), mail=urllib.parse.quote(CONTACT_EMAIL))
    data, _ = http_get_bytes(url)
    message = json.loads(data.decode("utf-8", "replace")).get("message") or {}
    pdf_urls: list[str] = []
    for link in message.get("link") or []:
        if not isinstance(link, dict):
            continue
        target = link.get("URL")
        if target and "pdf" in str(link.get("content-type") or "").lower():
            pdf_urls.append(target)
    landing = message.get("URL") or ""
    title = ""
    title_list = message.get("title") or []
    if isinstance(title_list, list) and title_list:
        title = str(title_list[0])
    year = ""
    parts = ((message.get("issued") or {}).get("date-parts") or [[None]])
    if parts and parts[0] and parts[0][0]:
        year = str(parts[0][0])
    container = message.get("container-title") or []
    journal = str(container[0]) if isinstance(container, list) and container else ""
    return {
        "title": title,
        "year": year,
        "journal": journal,
        "pdf_urls": pdf_urls,
        "landing": landing,
        "license": "",
    }


def europepmc_lookup(doi: str) -> dict[str, object]:
    """用 Europe PMC 查 PMCID，再从 PMC OA 服务拿开放获取 PDF 直链。"""
    url = EUROPEPMC_SEARCH.format(doi=urllib.parse.quote(doi, safe=""))
    data, _ = http_get_bytes(url)
    result = json.loads(data.decode("utf-8", "replace"))
    hits = ((result.get("resultList") or {}).get("result")) or []
    pdf_urls: list[str] = []
    pmcid = ""
    title = ""
    year = ""
    journal = ""
    for hit in hits:
        if not isinstance(hit, dict):
            continue
        pmcid = pmcid or str(hit.get("pmcid") or "")
        title = title or str(hit.get("title") or "")
        year = year or str(hit.get("pubYear") or "")
        journal = journal or str(hit.get("journalTitle") or "")
        if str(hit.get("isOpenAccess") or "").upper() == "Y" and hit.get("pmcid"):
            pdf_urls.append(
                f"https://europepmc.org/articles/{hit['pmcid']}?pdf=render"
            )
    if pmcid:
        try:
            oa_data, _ = http_get_bytes(PMC_OA.format(pmcid=pmcid))
            for match in re.finditer(r'<link[^>]+format="pdf"[^>]+href="([^"]+)"', oa_data.decode("utf-8", "replace")):
                pdf_urls.append(match.group(1))
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, ValueError):
            pass
    unique: list[str] = []
    for candidate in pdf_urls:
        if candidate not in unique:
            unique.append(candidate)
    return {
        "title": title,
        "year": year,
        "journal": journal,
        "pmcid": pmcid,
        "pdf_urls": unique,
        "landing": f"https://europepmc.org/article/PMC/{pmcid}" if pmcid else "",
    }


CITATION_PDF_RE = re.compile(
    r'<meta[^>]+name=["\']citation_pdf_url["\'][^>]+content=["\']([^"\']+)["\']',
    re.IGNORECASE,
)
ANY_PDF_LINK_RE = re.compile(
    r'href=["\']([^"\']+\.pdf(?:\?[^"\']*)?)["\']',
    re.IGNORECASE,
)
# 明显属于“支持信息 / SI”的链接，不作为正文 PDF 兜底，避免下错文件。
SI_LINK_RE = re.compile(
    r"supplement|supporting|\bsi\b|-sup-|sup-000|/esm/|mediaobjects",
    re.IGNORECASE,
)


def scrape_landing_pdf_links(landing_url: str) -> list[str]:
    """抓取 landing 页里的 citation_pdf_url / *.pdf 链接，用于出版社直链兜底。"""
    if not landing_url:
        return []
    try:
        data, content_type = http_get_bytes(landing_url, timeout=20)
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, ValueError):
        return []
    if "html" not in (content_type or "").lower() and "xml" not in (content_type or "").lower():
        return []
    html_text = data.decode("utf-8", "replace")
    links: list[str] = []

    def add(candidate: str) -> None:
        candidate = html.unescape(candidate.strip())
        candidate = urllib.parse.urljoin(landing_url, candidate)
        if candidate.startswith("http") and candidate not in links:
            links.append(candidate)

    # citation_pdf_url 是出版社声明的正文 PDF，优先且不做 SI 过滤。
    for match in CITATION_PDF_RE.finditer(html_text):
        add(match.group(1))
    # 页面上普通的 *.pdf 链接仅作兜底，过滤掉支持信息类链接。
    for match in ANY_PDF_LINK_RE.finditer(html_text):
        raw = html.unescape(match.group(1))
        if SI_LINK_RE.search(raw):
            continue
        add(raw)
    # 只保留前几个候选，避免触发再次抓取很多链接。
    return links[:4]


def collect_pdf_sources(doi: str) -> tuple[dict[str, str], list[dict[str, str]]]:
    """汇总多个免费来源，返回 (合并后的元数据, PDF 候选列表)。

    候选列表元素形如 {"url": ..., "source": ...}，按优先级排序；调用方逐个尝试
    下载并校验 %PDF，命中即止。任何单一来源失败都不会中断整体流程。
    """
    meta: dict[str, str] = {"title": "", "journal": "", "year": "", "license": "", "landing": ""}
    candidates: list[dict[str, str]] = []
    seen: set[str] = set()
    landing_urls: list[str] = []

    def remember_meta(info: dict[str, object]) -> None:
        for key in ("title", "journal", "year", "license"):
            if not meta.get(key) and info.get(key):
                meta[key] = str(info.get(key))
        if not meta.get("landing") and info.get("landing"):
            meta["landing"] = str(info["landing"])

    def add_url(url: object, source: str) -> None:
        text = str(url or "").strip()
        if not text or text in seen:
            return
        seen.add(text)
        candidates.append({"url": text, "source": source})

    # arXiv 特判：DOI 形如 10.48550/arXiv.xxxx 时直接拼 PDF 链接。
    arxiv = re.match(r"10\.48550/arxiv\.(.+)$", doi, flags=re.IGNORECASE)
    if arxiv:
        add_url(f"https://arxiv.org/pdf/{arxiv.group(1)}", "arXiv")

    # bioRxiv / medRxiv 预印本：DOI 前缀 10.1101。
    if doi.lower().startswith("10.1101/"):
        add_url(f"https://www.biorxiv.org/content/{doi}v1.full.pdf", "bioRxiv")
        add_url(f"https://www.medrxiv.org/content/{doi}v1.full.pdf", "medRxiv")

    # 出版社直链特判：开放获取时，这些 pdfdirect 链接通常比聚合商的
    # pdf_url 更稳定（聚合商链接常被出版社 403 拦截）。失败会被忽略并继续。
    if doi.lower().startswith("10.1002/"):
        add_url(f"https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}", "Wiley 直链")

    # 1) OpenAlex：元数据 + 开放获取 PDF。
    try:
        openalex = openalex_lookup(doi)
        remember_meta(openalex)
        add_url(openalex.get("pdf_url"), "OpenAlex")
        if openalex.get("landing"):
            landing_urls.append(str(openalex["landing"]))
    except Exception:  # noqa: BLE001 - 单一来源失败不影响其它来源
        pass

    # 2) Unpaywall：补充 best_oa + 其它 oa_locations 的 PDF 链接。
    try:
        unpaywall = unpaywall_lookup(doi)
        remember_meta(unpaywall)
        for url in unpaywall.get("pdf_urls") or []:
            add_url(url, "Unpaywall")
        if unpaywall.get("landing"):
            landing_urls.append(str(unpaywall["landing"]))
    except Exception:  # noqa: BLE001 - 单一来源失败不影响其它来源
        pass

    # 3) Crossref：元数据 + 记录内 PDF 直链。
    try:
        crossref = crossref_lookup(doi)
        remember_meta(crossref)
        for url in crossref.get("pdf_urls") or []:
            add_url(url, "Crossref")
        if crossref.get("landing"):
            landing_urls.append(str(crossref["landing"]))
    except Exception:  # noqa: BLE001 - 单一来源失败不影响其它来源
        pass

    # 4) Europe PMC / PMC OA：生命科学方向的开放获取 PDF。
    try:
        europepmc = europepmc_lookup(doi)
        remember_meta(europepmc)
        for url in europepmc.get("pdf_urls") or []:
            add_url(url, "Europe PMC")
    except Exception:  # noqa: BLE001 - 单一来源失败不影响其它来源
        pass

    # 5) 出版社 landing 页兜底：抓 citation_pdf_url / *.pdf 直链。
    landing_urls.append(f"https://doi.org/{urllib.parse.quote(doi, safe='/')}")
    for landing in landing_urls[:4]:
        for url in scrape_landing_pdf_links(landing):
            add_url(url, "出版社直链")

    return meta, candidates


def extract_doi_from_text(text: str) -> str:
    match = agent1.DOI_RE.search(text or "")
    return match.group(0) if match else ""


def manifest_keys() -> dict[str, dict[str, str]]:
    return load_manifest()


def append_manifest_row(row: dict[str, str]) -> None:
    fieldnames = [
        "paper_id",
        "file_name",
        "doi",
        "title",
        "journal",
        "year",
        "authors",
        "access_date",
        "source_url",
        "license",
        "notes",
    ]
    existing: list[dict[str, str]] = []
    if MANIFEST_PATH.exists():
        with MANIFEST_PATH.open("r", encoding="utf-8-sig", newline="") as handle:
            existing = list(csv.DictReader(handle))
    deduped = [item for item in existing if (item.get("file_name") or "") != row.get("file_name")]
    deduped.append({name: row.get(name, "") for name in fieldnames})
    with MANIFEST_PATH.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(deduped)


def enrich_and_record(path: Path, doi: str = "", source_url: str = "", license_: str = "") -> dict[str, str]:
    """读取 PDF 文本尝试补全元数据，并写入 manifest。失败时静默降级。"""
    title = ""
    journal = ""
    year = ""
    try:
        pages = agent1.extract_pdf_pages(path)
    except RuntimeError:
        pages = []
    detected = doi or extract_doi_from_text(" ".join(pages[:2]))
    if detected:
        try:
            meta = openalex_lookup(detected)
            title = str(meta.get("title") or "")
            journal = str(meta.get("journal") or "")
            year = str(meta.get("year") or "")
            source_url = source_url or str(meta.get("pdf_url") or meta.get("landing") or "")
            license_ = license_ or str(meta.get("license") or "")
        except (urllib.error.URLError, ValueError, KeyError, json.JSONDecodeError):
            pass
    if not title and pages:
        lines = [line.strip() for line in pages[0].splitlines() if line.strip()]
        title = next((line for line in lines[:20] if len(line) > 25), "")
    append_manifest_row(
        {
            "paper_id": paper_id_for(path.stem),
            "file_name": path.name,
            "doi": detected,
            "title": title,
            "journal": journal,
            "year": year,
            "authors": "",
            "access_date": date.today().isoformat(),
            "source_url": source_url,
            "license": license_,
            "notes": "added via web (upload)",
        }
    )
    return {"paper_id": paper_id_for(path.stem), "file_name": path.name, "title": title, "doi": detected}


def fetch_doi_pdf(raw_doi: str) -> dict[str, object]:
    """按 DOI 多来源解析开放获取 PDF 并下载到 papers/。

    来源依次为：arXiv / bioRxiv 预印本 → OpenAlex → Unpaywall → Crossref →
    Europe PMC → 出版社 landing 页直链。逐个下载并校验 %PDF，命中即止；
    全部失败才提示改用“上传 PDF”。
    """
    doi = normalize_doi(raw_doi)
    if not doi:
        return {"ok": False, "error": "请输入有效的 DOI"}

    # 已经下载过同一 DOI 时直接复用。
    for key, row in manifest_keys().items():
        if (row.get("doi") or "").strip().lower() == doi.lower():
            existing = PAPERS_DIR / (row.get("file_name") or "")
            if existing.exists():
                return {
                    "ok": True,
                    "already": True,
                    "paper_id": row.get("paper_id") or paper_id_for(existing.stem),
                    "file_name": existing.name,
                    "title": row.get("title") or "",
                    "message": "这篇 DOI 已经在文献库里",
                }

    meta, sources = collect_pdf_sources(doi)
    title = meta.get("title", "")
    landing = meta.get("landing", "")

    if not sources:
        return {
            "ok": False,
            "needs_upload": True,
            "error": "各免费来源都没有找到开放获取 PDF，请从数据库下载后改用“上传 PDF”。",
            "title": title,
            "landing": landing,
        }

    pdf_path: Path | None = None
    used_source = ""
    failures: list[str] = []
    for source in sources:
        try:
            data, content_type = http_get_bytes(source["url"])
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, ValueError) as exc:
            failures.append(f"{source['source']}: {exc}")
            continue
        if not data[:1024].lstrip().startswith(b"%PDF"):
            failures.append(f"{source['source']}: 返回的不是 PDF（{content_type or '未知类型'}）")
            continue
        pdf_path = save_pdf_bytes(f"{agent1.safe_id(doi.replace('/', '_'))}.pdf", data)
        used_source = source["source"]
        break

    if pdf_path is None:
        detail = "；".join(failures[:4]) if failures else "没有可用的 PDF 链接"
        return {
            "ok": False,
            "needs_upload": True,
            "error": f"尝试 {len(sources)} 个来源都没拿到 PDF（{detail}）。请改用“上传 PDF”。",
            "title": title,
            "landing": landing,
        }

    path = pdf_path
    append_manifest_row(
        {
            "paper_id": paper_id_for(path.stem),
            "file_name": path.name,
            "doi": doi,
            "title": title,
            "journal": meta.get("journal", ""),
            "year": meta.get("year", ""),
            "authors": "",
            "access_date": date.today().isoformat(),
            "source_url": used_source,
            "license": meta.get("license", ""),
            "notes": "added via web (DOI)",
        }
    )
    return {
        "ok": True,
        "already": False,
        "paper_id": paper_id_for(path.stem),
        "file_name": path.name,
        "title": title,
        "journal": meta.get("journal", ""),
        "year": meta.get("year", ""),
        "source": used_source,
        "message": f"已通过 {used_source} 下载开放获取原文",
    }


def sse(event: str, data: dict[str, object]) -> bytes:
    payload = json.dumps(data, ensure_ascii=False)
    return f"event: {event}\ndata: {payload}\n\n".encode("utf-8")


def run_stream(pace: float):
    """生成“自动阅读 + 提取”的事件流。"""
    manifest = load_manifest()
    papers = sorted(PAPERS_DIR.glob("*.pdf"))
    if not papers:
        yield sse("fatal", {"message": f"papers/ 里没有 PDF：{PAPERS_DIR}"})
        return

    events: queue.Queue[tuple[str, dict[str, object]]] = queue.Queue()
    outcome: dict[str, object] = {}

    def progress(event: str, payload: dict[str, object]) -> None:
        events.put((event, payload))

    def worker() -> None:
        try:
            resolver = _structure_resolver()
            result = agent1.run_extraction_workflow(
                pdf_dir=PAPERS_DIR,
                manifest=manifest,
                resolver=resolver,
                download_images=resolver is not None,
                progress=progress,
            )
            outcome["result"] = result
        except BaseException as exc:  # noqa: BLE001 - forwarded through SSE
            outcome["error"] = exc
        finally:
            events.put(("__end__", {}))

    thread = threading.Thread(target=worker, name="agent1-extract", daemon=True)
    thread.start()

    workflow_total = len(papers)
    paper_index = 0
    while True:
        event, payload = events.get()
        if event == "__end__":
            break
        if event == "start":
            workflow_total = int(payload.get("papers") or workflow_total)
        elif event == "paper_start":
            paper_index += 1
            payload = {
                **payload,
                "index": paper_index,
                "total": workflow_total,
            }
        yield sse(event, payload)
        if event in {"page", "hits"} and pace:
            time.sleep(pace)

    thread.join()
    error = outcome.get("error")
    if error is not None:
        message = str(error) or error.__class__.__name__
        yield sse("fatal", {"message": f"提取失败：{message}"})
        return

    result = outcome.get("result")
    if not isinstance(result, agent1.ExtractionResult):
        yield sse("fatal", {"message": "提取工作流没有返回结果"})
        return

    # Keep the un-overridden tables so cancelling a manual edit can restore the
    # original workflow data on the next rebuild.
    with _RUN_LOCK:
        _LAST_RUN["candidates"] = list(result.candidates)
        _LAST_RUN["conditions"] = list(result.conditions)
        _LAST_RUN["coverage"] = list(result.coverage)
        _LAST_RUN["molecules"] = list(result.molecules)
        _LAST_RUN["relevance"] = list(result.relevance)
        _LAST_RUN["structures"] = list(result.structures)
        _LAST_RUN["finished_at"] = time.time()

    views: dict[str, list[dict]] = {
        "candidates": list(result.candidates),
        "molecules": list(result.molecules),
        "conditions": list(result.conditions),
        "structures": list(result.structures),
        "relevance": list(result.relevance),
        "coverage": list(result.coverage),
    }
    try:
        views = write_all_outputs(
            list(result.candidates),
            list(result.molecules),
            list(result.relevance),
            list(result.coverage),
            list(result.conditions),
            list(result.structures),
        )
    except Exception as exc:  # noqa: BLE001 - 落盘失败不应打断流式反馈
        yield sse("warn", {"file_name": "-", "message": f"写出结果失败：{exc}"})

    yield sse(
        "done",
        {
            "papers": workflow_total,
            "candidates": len(views["candidates"]),
            "molecules": len(views["molecules"]),
            "conditions": len(views["conditions"]),
            "structures": len(views["structures"]),
            "related": sum(
                1
                for item in views["relevance"]
                if str(item.get("relevance") or "") != "unrelated"
            ),
            "csv": "conductance_candidates.csv",
            "xlsx": "conductance_candidates.xlsx",
        },
    )


class Handler(BaseHTTPRequestHandler):
    server_version = "Agent1Web/1.0"

    def log_message(self, *args):  # noqa: D401 - 安静模式
        return

    def _send_json(self, payload: object, status: int = 200) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _send_file(self, path: Path, content_type: str | None = None) -> None:
        if not path.exists() or not path.is_file():
            self.send_error(404, "not found")
            return
        ctype, _ = mimetypes.guess_type(str(path))
        ctype = content_type or ctype or "application/octet-stream"
        body = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:  # noqa: N802 - BaseHTTPRequestHandler API
        parsed = urlparse(self.path)
        route = parsed.path
        query = parse_qs(parsed.query)

        if route in ("/", "/index.html"):
            self._send_file(STATIC_DIR / "index.html")
            return
        if route.startswith("/static/"):
            rel = unquote(route[len("/static/") :])
            target = (STATIC_DIR / rel).resolve()
            if STATIC_DIR.resolve() in target.parents and target.is_file():
                self._send_file(target)
            else:
                self.send_error(404, "not found")
            return

        if route == "/api/papers":
            self._send_json({"papers": list_papers(), "root": str(PAPERS_DIR)})
            return

        if route == "/api/candidates":
            with _RUN_LOCK:
                finished = _LAST_RUN["finished_at"]
            tables = _raw_run_tables()
            views = build_output_views(
                tables["candidates"],
                tables["molecules"],
                tables["relevance"],
                tables["coverage"],
                tables["conditions"],
                tables["structures"],
            )
            self._send_json(
                {
                    "candidates": views["candidates"],
                    "molecules": views["molecules"],
                    "conditions": views["conditions"],
                    "structures": views["structures"],
                    "coverage": views["coverage"],
                    "relevance": views["relevance"],
                    "finished_at": finished,
                }
            )
            return

        if route == "/api/paper-pages":
            paper_id = (query.get("paper") or [""])[0]
            pages = read_paper_pages(paper_id)
            self._send_json({"paper_id": paper_id, "pages": [agent1.clean_text(p) for p in pages]})
            return

        if route == "/api/page-image":
            paper_id = (query.get("paper") or [""])[0]
            try:
                page = int((query.get("page") or ["1"])[0])
            except ValueError:
                page = 1
            image = page_image(paper_id, page)
            if not image:
                self.send_error(404, "no image")
                return
            self._send_file(image)
            return

        if route == "/api/download":
            which = (query.get("which") or ["csv"])[0]
            names = {
                "csv": "conductance_candidates.csv",
                "xlsx": "conductance_candidates.xlsx",
                "coverage": "coverage.csv",
                "molecules": "molecule_conductance.csv",
                "conditions": "value_conditions.csv",
                "structures": "molecule_structures.csv",
                "relevance": "paper_relevance.csv",
            }
            types = {
                "csv": "text/csv; charset=utf-8",
                "xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                "coverage": "text/csv; charset=utf-8",
                "molecules": "text/csv; charset=utf-8",
                "conditions": "text/csv; charset=utf-8",
                "structures": "text/csv; charset=utf-8",
                "relevance": "text/csv; charset=utf-8",
            }
            file_name = names.get(which, names["csv"])
            target = OUTPUTS_DIR / file_name
            if not target.exists():
                self.send_error(404, "output not ready; run the agent first")
                return
            body = target.read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", types.get(which, "application/octet-stream"))
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Content-Disposition", f'attachment; filename="{file_name}"')
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)
            return

        if route == "/api/structure-image":
            cid = (query.get("cid") or [""])[0]
            target = structure_image_path(cid)
            if target is None:
                self.send_error(404, "structure image not found")
                return
            self._send_file(target, "image/png")
            return

        if route == "/api/run":
            pace = float((query.get("pace") or ["0.18"])[0])
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            # 事件流在 done / fatal 后即结束：显式声明 close，让浏览器和 curl 都能
            # 正常收尾（否则 keep-alive 会让客户端一直等待下一条数据）。
            self.send_header("Connection", "close")
            self.end_headers()
            try:
                for chunk in run_stream(pace):
                    self.wfile.write(chunk)
                    self.wfile.flush()
            except (BrokenPipeError, ConnectionResetError):
                return
            return

        self.send_error(404, "not found")

    def _read_body(self) -> bytes:
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = 0
        if length <= 0:
            return b""
        if length > MAX_UPLOAD_BYTES:
            raise ValueError("文件超过 80 MB 上限")
        return self.rfile.read(length)

    def do_POST(self) -> None:  # noqa: N802 - BaseHTTPRequestHandler API
        parsed = urlparse(self.path)
        route = parsed.path
        query = parse_qs(parsed.query)

        if route == "/api/upload":
            name = (query.get("name") or ["upload.pdf"])[0]
            try:
                data = self._read_body()
            except ValueError as exc:
                self._send_json({"ok": False, "error": str(exc)}, status=413)
                return
            try:
                path = save_pdf_bytes(name, data)
            except ValueError as exc:
                self._send_json({"ok": False, "error": str(exc)}, status=400)
                return
            except OSError as exc:
                self._send_json({"ok": False, "error": f"保存失败：{exc}"}, status=500)
                return
            try:
                info = enrich_and_record(path)
            except Exception as exc:  # noqa: BLE001 - 元数据补全失败不应阻断上传
                info = {"paper_id": paper_id_for(path.stem), "file_name": path.name, "title": "", "doi": ""}
                info["note"] = f"metadata skipped: {exc}"
            self._send_json({"ok": True, **info})
            return

        if route == "/api/fetch-doi":
            try:
                payload = json.loads(self._read_body() or b"{}")
            except ValueError:
                payload = {}
            doi = str((payload or {}).get("doi") or "")
            if not doi.strip():
                self._send_json({"ok": False, "error": "请输入 DOI"}, status=400)
                return
            try:
                result = fetch_doi_pdf(doi)
            except Exception as exc:  # noqa: BLE001 - 统一转成前端可读错误
                result = {"ok": False, "error": f"获取失败：{exc}"}
            self._send_json(result, status=200 if result.get("ok") else 409)
            return

        if route == "/api/molecule-label":
            try:
                payload = json.loads(self._read_body() or b"{}")
            except ValueError:
                payload = {}
            row_id = str((payload or {}).get("row_id") or "").strip()
            label = str((payload or {}).get("label") or "").strip()[:60]
            if not row_id:
                self._send_json({"ok": False, "error": "缺少 row_id"}, status=400)
                return
            with _OVERRIDE_LOCK:
                tables = _raw_run_tables()
                structure_key = ""
                linked_ids = {row_id}
                for row in tables["molecules"]:
                    if str(row.get("row_id") or "").strip() == row_id:
                        structure_key = str(row.get("structure_row_id") or "").strip()
                        break
                if not structure_key:
                    for row in tables["structures"]:
                        structure_id = str(row.get("row_id") or "").strip()
                        molecule_ids = {
                            item.strip()
                            for item in re.split(
                                r"[;,]", str(row.get("molecule_row_ids") or "")
                            )
                            if item.strip()
                        }
                        if structure_id == row_id or row_id in molecule_ids:
                            structure_key = structure_id
                            linked_ids.update(molecule_ids)
                            break
                structure_key = structure_key or row_id
                linked_ids.add(structure_key)

                try:
                    raw_overrides = json.loads(
                        _STRUCTURE_OVERRIDES_PATH.read_text(encoding="utf-8")
                    )
                except (OSError, ValueError):
                    raw_overrides = {}
                if not isinstance(raw_overrides, dict):
                    raw_overrides = {}

                if label:
                    # Start from a clean name override: identifiers from the
                    # previous chemical identity must never survive a rename.
                    raw_overrides[structure_key] = {"molecule_label": label}
                else:
                    raw_overrides.pop(structure_key, None)
                _STRUCTURE_OVERRIDES_PATH.parent.mkdir(
                    parents=True, exist_ok=True
                )
                _STRUCTURE_OVERRIDES_PATH.write_text(
                    json.dumps(raw_overrides, ensure_ascii=False, indent=2),
                    encoding="utf-8",
                )

                # Keep the legacy file from resurrecting an old label after a
                # manual override is cleared or renamed.
                legacy = _read_overrides(_LABEL_OVERRIDES_PATH)
                if legacy:
                    changed = False
                    for identifier in linked_ids:
                        if identifier in legacy:
                            legacy.pop(identifier, None)
                            changed = True
                    if changed:
                        _write_overrides(_LABEL_OVERRIDES_PATH, legacy)

                views = rebuild_outputs()
            self._send_json(
                {
                    "ok": True,
                    "label": label,
                    "molecules": views["molecules"],
                    "candidates": views["candidates"],
                    "conditions": views["conditions"],
                    "structures": views["structures"],
                }
            )
            return

        if route == "/api/candidate-review":
            try:
                payload = json.loads(self._read_body() or b"{}")
            except ValueError:
                payload = {}
            candidate_id = str((payload or {}).get("candidate_id") or "").strip()
            status = str((payload or {}).get("status") or "").strip().lower()
            if not candidate_id or status not in ("confirmed", "review", "auto"):
                self._send_json({"ok": False, "error": "参数无效"}, status=400)
                return
            with _OVERRIDE_LOCK:
                overrides = _read_overrides(_REVIEW_OVERRIDES_PATH)
                if status == "auto":
                    overrides.pop(candidate_id, None)
                else:
                    overrides[candidate_id] = status
                _write_overrides(_REVIEW_OVERRIDES_PATH, overrides)
                candidates = rebuild_outputs()["candidates"]
            decision = next(
                (row for row in candidates if row.get("candidate_id") == candidate_id), None
            )
            self._send_json(
                {
                    "ok": True,
                    "status": status,
                    "needs_review": (decision or {}).get("needs_review"),
                }
            )
            return

        self.send_error(404, "not found")


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Agent 1.0 本地可视化服务")
    parser.add_argument("--port", type=int, default=8760)
    parser.add_argument("--host", default="127.0.0.1")
    args = parser.parse_args()

    httpd = ThreadingHTTPServer((args.host, args.port), Handler)
    url = f"http://{args.host}:{args.port}"
    print(f"Agent 1.0 可视化服务已启动：{url}")
    print(f"文献目录：{PAPERS_DIR}")
    print("按 Ctrl+C 停止。")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\n已停止。")
    finally:
        httpd.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
