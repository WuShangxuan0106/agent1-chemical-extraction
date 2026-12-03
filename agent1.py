#!/usr/bin/env python3
"""Agent 1.0: rule-based extraction of molecular conductance data from PDFs.

The first version is deliberately conservative. It extracts candidate numeric
values, keeps the surrounding source text as evidence, normalizes common
conductance units to G0, and marks uncertain rows for manual review.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable


G0_MICROSIEMENS = 77.4809

FIELDNAMES = [
    "paper_id",
    "file_name",
    "doi",
    "title",
    "journal",
    "year",
    "page",
    "section",
    "figure_table",
    "molecule_label",
    "molecule_name",
    "measurement_method",
    "electrode",
    "anchor_group",
    "conductance_as_reported",
    "reported_unit",
    "conductance_G0",
    "log10_G_G0",
    "error_or_range",
    "sample_size",
    "temperature",
    "solvent",
    "context_type",
    "match_kind",
    "evidence_quote",
    "confidence",
    "needs_review",
    "reviewer",
    "review_notes",
]

MANIFEST_FIELDS = [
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

COVERAGE_FIELDS = ["paper_id", "file_name", "pages", "candidate_rows", "status", "notes"]

MOLECULE_FIELDNAMES = [
    "row_id",
    "paper_id",
    "file_name",
    "doi",
    "title",
    "journal",
    "year",
    "molecule_label",
    "molecule_name",
    "n_measurements",
    "n_distinct_values",
    "conductance_G0",
    "log10_G_G0",
    "conductance_as_reported",
    "reported_unit",
    "all_values_G0",
    "measurement_method",
    "electrode",
    "anchor_group",
    "page",
    "evidence_quote",
    "confidence",
    "needs_review",
    "review_notes",
]

RELEVANCE_FIELDNAMES = [
    "paper_id",
    "file_name",
    "doi",
    "title",
    "journal",
    "year",
    "pages",
    "relevance",
    "relevance_score",
    "matched_signals",
    "negative_signals",
    "evidence_page",
    "evidence_quote",
    "notes",
]

MOLECULE_FIELD_NOTES = {
    "row_id": "分子行的稳定编号（论文#序号），供手动命名/修订时定位；跨重启保持不变。",
    "molecule_label": "论文内的分子标号，如 1、1a、T1、TPD；未标注时为空。",
    "n_measurements": "该分子被规则命中的候选条数（原始证据行数）。",
    "n_distinct_values": "该分子出现的不同电导数值个数，>1 说明结果有分歧需复核。",
    "conductance_G0": "该分子的代表电导值（取置信度最高的那一条），单位 G0。",
    "log10_G_G0": "代表值的 log10(G/G0)。",
    "all_values_G0": "该分子所有候选值（G0），用分号分隔，便于发现分歧。",
    "needs_review": "1 表示需要人工对照 PDF 复核后才能作为结论。",
}

RELEVANCE_FIELD_NOTES = {
    "relevance": "related=与分子电导相关；borderline=可能相关需人工确认；unrelated=判定不相关。",
    "relevance_score": "关键词加权得分，仅供排序与筛查，不是最终结论。",
    "matched_signals": "命中的相关性信号（如 single-molecule junction、G0）。",
    "negative_signals": "命中的负向信号（如 ionic conductivity、thermal conductivity）。",
    "evidence_page": "首个正面信号出现的 PDF 页码。",
}

FIELD_NOTES = {
    "paper_id": "Stable ID for one paper, usually the PDF file stem.",
    "file_name": "PDF file name used by the extraction run.",
    "doi": "DOI copied from the paper or publisher page.",
    "title": "Paper title from the manifest or first page.",
    "journal": "Journal name from the manifest.",
    "year": "Publication year from the manifest.",
    "page": "PDF page number where the evidence occurs.",
    "section": "Nearest section heading before the evidence, when detectable.",
    "figure_table": "Nearest Figure, Table, or Scheme label in the context.",
    "molecule_label": "Paper-local label such as compound 1, 1a, or TPD.",
    "molecule_name": "Human-readable molecule name; blank when not found.",
    "measurement_method": "Detected method such as STM-BJ, MCBJ, EC-STMBJ, EGaIn, or CP-AFM.",
    "electrode": "Detected electrode material or platform.",
    "anchor_group": "Detected anchoring group such as thiol, amine, pyridine, or phosphonic acid.",
    "conductance_as_reported": "Raw value text as reported by the paper.",
    "reported_unit": "Raw unit or scale as reported.",
    "conductance_G0": "Converted conductance in units of G0. 1 G0 = 77.4809 microsiemens.",
    "log10_G_G0": "Base-10 logarithm of conductance_G0, when defined.",
    "error_or_range": "Error bar, standard deviation, or range if detected.",
    "sample_size": "Number of junctions, traces, or devices if detected.",
    "temperature": "Temperature condition if detected.",
    "solvent": "Solvent or environment if detected.",
    "context_type": "single-molecule, molecular-assembly, or unclear.",
    "match_kind": "Which rule matched: scientific_g0, power_g0, direct_g0, siemens, log_g0, or conductance_unit.",
    "evidence_quote": "Source text around the numeric value. Verify this against the PDF.",
    "confidence": "Rule-based confidence score from 0 to 1.",
    "needs_review": "1 means a human must verify the row before use.",
    "reviewer": "Name or initials of the human reviewer.",
    "review_notes": "Review decision, correction, or reason for exclusion.",
}


@dataclass
class Candidate:
    paper_id: str
    file_name: str
    doi: str = ""
    title: str = ""
    journal: str = ""
    year: str = ""
    page: int = 0
    section: str = ""
    figure_table: str = ""
    molecule_label: str = ""
    molecule_name: str = ""
    measurement_method: str = ""
    electrode: str = ""
    anchor_group: str = ""
    conductance_as_reported: str = ""
    reported_unit: str = ""
    conductance_G0: str = ""
    log10_G_G0: str = ""
    error_or_range: str = ""
    sample_size: str = ""
    temperature: str = ""
    solvent: str = ""
    context_type: str = ""
    match_kind: str = ""
    evidence_quote: str = ""
    confidence: float = 0.0
    needs_review: int = 1
    reviewer: str = ""
    review_notes: str = ""

    def key(self) -> tuple[str, str, str, str, str]:
        return (
            self.paper_id,
            str(self.page),
            self.molecule_label,
            self.conductance_as_reported,
            self.evidence_quote[:180],
        )


@dataclass
class PaperRelevance:
    """判断一篇论文是否属于“分子电导 / 单分子输运”主题。"""

    paper_id: str
    file_name: str
    doi: str = ""
    title: str = ""
    journal: str = ""
    year: str = ""
    pages: int = 0
    relevance: str = "unrelated"
    relevance_score: float = 0.0
    matched_signals: str = ""
    negative_signals: str = ""
    evidence_page: int = 0
    evidence_quote: str = ""
    notes: str = ""


@dataclass
class MoleculeRow:
    """分子级汇总：每篇论文里每个分子一条代表电导值。"""

    paper_id: str
    file_name: str
    row_id: str = ""
    doi: str = ""
    title: str = ""
    journal: str = ""
    year: str = ""
    molecule_label: str = ""
    molecule_name: str = ""
    n_measurements: int = 0
    n_distinct_values: int = 0
    conductance_G0: str = ""
    log10_G_G0: str = ""
    conductance_as_reported: str = ""
    reported_unit: str = ""
    all_values_G0: str = ""
    measurement_method: str = ""
    electrode: str = ""
    anchor_group: str = ""
    page: int = 0
    evidence_quote: str = ""
    confidence: float = 0.0
    needs_review: int = 1
    review_notes: str = ""


# Characters used for a leading minus sign in exponent notation: - (U+002D),
# U+2212 minus, U+2013 en-dash, U+2014 em-dash.
SIGN = r"[+\-−–—⁻]"
# Superscript characters that PDF text layers sometimes emit instead of a caret.
# They almost always sit inside an exponent such as 10⁻⁴, so we fold them down to
# their ASCII equivalents before running the number patterns. Only the sign glyphs
# are folded: turning superscript digits into plain digits would wrongly merge them
# with the base (10² would become 102).
SUPERSCRIPT_TRANSLATION = str.maketrans({"⁻": "-", "⁺": "+"})
# Optional "± error" tail that sometimes sits between a value and its unit.
ERR = r"(?:\s*(?:±|\+/-)\s*\d+(?:\.\d+)?\s*)?"
UNIT_G0 = r"(?P<unit>G0|G_0|G&#8320;|G₀)"

SCI_G0_RE = re.compile(
    r"(?P<mantissa>\d+(?:\.\d+)?)\s*(?:[xX*×]|\\times)\s*10\s*(?:\^|\*\*)?\s*"
    r"\{?\s*(?P<exponent>" + SIGN + r"?\d+(?:\.\d+)?)\s*\}?\s*" + ERR + UNIT_G0,
    re.IGNORECASE,
)
POWER_G0_RE = re.compile(
    r"(?<![\d.xX×*])10(?:\^|\*\*)?\{?\s*(?P<exponent>" + SIGN + r"?\d+(?:\.\d+)?)\s*\}?\s*"
    + ERR + UNIT_G0,
    re.IGNORECASE,
)
DIRECT_G0_RE = re.compile(
    r"(?<![A-Za-z0-9.\-−–—±⁻])(?P<value>\d+(?:\.\d+)?)[ \t]*"
    r"(?P<unit>G0|G_0|G&#8320;|G₀)(?=$|[^A-Za-z0-9])",
    re.IGNORECASE,
)
SIEMENS_RE = re.compile(
    r"(?<![A-Za-z0-9.\-−–—±⁻])(?P<value>\d+(?:\.\d+)?)[ \t]*"
    r"(?P<unit>pS|nS|µS|μS|uS|mS|S)(?=$|[^A-Za-z0-9])",
)
LOG_G0_RE = re.compile(
    r"log(?:10)?\s*\(?\s*(?:G|conductance)\s*/\s*(?:G0|G_0|G&#8320;|G₀)\s*\)?"
    r"\s*(?:=|≈|~|is|of|at|:)?\s*(?P<value>" + SIGN + r"?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
LOG_G0_REVERSED_RE = re.compile(
    r"(?P<value>" + SIGN + r"?\d+(?:\.\d+)?)\s*(?:in\s+)?log(?:10)?\s*\(?\s*"
    r"(?:G|conductance)\s*/\s*(?:G0|G_0|G&#8320;|G₀)\s*\)?",
    re.IGNORECASE,
)
COND_UNIT_RE = re.compile(
    r"(?i:conductance|peak|plateau|value)[ \t]*(?i:of|is|at|≈|~|=|:)?[ \t]*"
    r"(?P<value>\d+(?:\.\d+)?)[ \t]*"
    r"(?P<unit>(?i:G0|G_0|G&#8320;|G₀)|nS|µS|μS|uS|mS|S)",
)

DOI_RE = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+\b")
SECTION_RE = re.compile(
    r"^\s*(?:\d+[\.\s]+)?"
    r"(ABSTRACT|INTRODUCTION|RESULTS AND DISCUSSION|RESULTS|DISCUSSION|"
    r"CONCLUSIONS?|EXPERIMENTAL|METHODS|SUPPORTING INFORMATION)\s*$",
    re.IGNORECASE | re.MULTILINE,
)
FIGURE_TABLE_RE = re.compile(
    r"\b(?:Figure|Fig\.|Table|Scheme)\s+(?:S?\d+[a-z]?)(?:\s*\([a-z]\))?",
    re.IGNORECASE,
)
MOLECULAR_CONTEXT_RE = re.compile(
    r"single[\s-]?molecule|molecular junction|break junction|STM[\s-]?BJ|MCBJ|"
    r"EC[\s-]?STM|molecular conductance|molecule|SAM|self-assembled monolayer|"
    r"monolayer|unimolecular|molecular wire|junction",
    re.IGNORECASE,
)
METHOD_PATTERNS = [
    ("STM-BJ", re.compile(r"STM[\s-]?BJ|scanning tunneling microscope break junction", re.I)),
    ("MCBJ", re.compile(r"\bMCBJ\b|mechanically controlled break junction", re.I)),
    ("EC-STMBJ", re.compile(r"EC[\s-]?STMBJ|electrochemical scanning tunneling microscope break junction", re.I)),
    ("EGaIn", re.compile(r"EGaIn|GaOx|gallium", re.I)),
    ("CP-AFM", re.compile(r"CP[\s-]?AFM|conducting probe AFM", re.I)),
    ("graphene-molecule-graphene", re.compile(r"graphene[\s-]?molecule[\s-]?graphene|GMG", re.I)),
    ("nanopore", re.compile(r"nanopore", re.I)),
]
ELECTRODE_PATTERNS = [
    ("Au", re.compile(r"\bAu\b|gold electrode|gold electrodes", re.I)),
    ("Ag", re.compile(r"\bAg\b|silver electrode|silver electrodes", re.I)),
    ("Pt", re.compile(r"\bPt\b|platinum electrode|platinum electrodes", re.I)),
    ("graphene", re.compile(r"graphene", re.I)),
    ("ITO", re.compile(r"\bITO\b|indium tin oxide", re.I)),
    ("EGaIn", re.compile(r"EGaIn", re.I)),
    ("Si", re.compile(r"\bSi\b|silicon", re.I)),
]
ANCHOR_PATTERNS = [
    ("thiol", re.compile(r"thiol|sulfur|sulfanyl|\bS\b", re.I)),
    ("amine", re.compile(r"amine|amino|NH2|NH₂", re.I)),
    ("pyridine", re.compile(r"pyridine", re.I)),
    ("carboxyl", re.compile(r"carboxyl|carboxylic acid|COOH", re.I)),
    ("phosphonic acid", re.compile(r"phosphonic acid|phosphonate", re.I)),
]
SOLVENT_PATTERNS = [
    ("water", re.compile(r"\bwater\b", re.I)),
    ("THF", re.compile(r"\bTHF\b|tetrahydrofuran", re.I)),
    ("DMSO", re.compile(r"\bDMSO\b|dimethyl sulfoxide", re.I)),
    ("DMF", re.compile(r"\bDMF\b|dimethylformamide", re.I)),
    ("acetonitrile", re.compile(r"acetonitrile|\bMeCN\b", re.I)),
    ("toluene", re.compile(r"\btoluene\b", re.I)),
    ("ethanol", re.compile(r"\bethanol\b", re.I)),
    ("air", re.compile(r"\bair\b|ambient", re.I)),
]

MOLECULE_LABEL_PATTERNS = [
    re.compile(
        r"(?:compound|molecule|derivative|complex|dye|oligomer|polymer|monomer|SAM)\s+"
        r"([A-Za-z0-9][A-Za-z0-9\-]{0,20})",
        re.IGNORECASE,
    ),
    re.compile(
        r"\b([A-Z][A-Za-z0-9]{1,12}(?:-[A-Za-z0-9]+)?)\b\s*"
        r"(?:molecule|junction|derivative|compound)",
    ),
    # “BIPY junctions”“TPD SAM”这类“名称 + 结构词”的写法。
    re.compile(
        r"\b([A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+){0,3})\s+"
        r"(?:junctions?|molecules?|SAMs?|monolayers?|wires?|derivatives?|complexes?|isomers?)\b",
    ),
    # “junctions of BIPY”“molecule S-T1”这样的倒装写法。
    re.compile(
        r"(?:junctions?|molecules?|compounds?|derivatives?|complexes?|SAMs?|wires?|"
        r"isomers?|dyes?|oligomers?)\s+(?:of\s+|labelled\s+|labeled\s+)?"
        r"([A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+){0,3})\b",
    ),
]

# 这些大写 token 常见于方法、仪器或缩写，不应被当成分子标号。
TECH_STOPWORDS = {
    "stm",
    "bj",
    "mcbj",
    "nmr",
    "dft",
    "homo",
    "lumo",
    "ito",
    "sam",
    "pdf",
    "afm",
    "sem",
    "tem",
    "cv",
    "gc",
    "hplc",
    "xrd",
    "tga",
    "uv",
    "ir",
    "ms",
    "esi",
    "ec",
    "ac",
    "dc",
    "fet",
    "cnt",
    "rgo",
    "fig",
    "eq",
    "ref",
    "au-s",
    "s-au",
}
MOLECULE_STOPWORDS = {
    "the",
    "this",
    "that",
    "these",
    "those",
    "single",
    "molecule",
    "molecules",
    "conductance",
    "junction",
    "junctions",
    "molecular",
    "for",
    "tunnel",
    "be",
    "monolayer",
    "monolayers",
    "film",
    "films",
    "data",
    "values",
    "value",
    "shows",
    "show",
    "figure",
    "table",
    "scheme",
    "derivative",
    "derivatives",
    "article",
    "research",
    "series",
    "structure",
    "structures",
}


# 相关性信号：加权关键词，用来判断“这篇论文是不是在做分子电导/单分子输运”。
# 权重只是启发式排序，不是最终结论；positive 得分高→相关，negative 用来压低
# 那些只谈离子导电、热导、薄膜导电的论文。
RELEVANCE_SIGNALS: list[tuple[str, float, re.Pattern[str]]] = [
    (
        "single-molecule junction",
        3.0,
        re.compile(
            r"single[\s-]?molecule\s+(?:junction|conductance|transport|device|wire|break|"
            r"electronics|circuit)|unimolecular",
            re.IGNORECASE,
        ),
    ),
    (
        "break-junction",
        3.0,
        re.compile(
            r"break[\s-]?junction|\bSTM[\s-]?BJ\b|\bMCBJ\b|scanning\s+tunneling\s+"
            r"microscope\s+break|mechanically\s+controlled\s+break",
            re.IGNORECASE,
        ),
    ),
    (
        "conductance quantum (G0)",
        3.0,
        re.compile(r"conductance\s+quantum|\bG0\b|\bG_0\b|\bG₀\b|quantum\s+of\s+conductance", re.IGNORECASE),
    ),
    (
        "molecular junction",
        2.5,
        re.compile(
            r"molecular\s+junction|molecule[\s-]+junction|"
            r"electrode[\s-]+molecule[\s-]+electrode|metal[\s-]+molecule[\s-]+metal",
            re.IGNORECASE,
        ),
    ),
    (
        "molecular electronics",
        2.0,
        re.compile(
            r"molecular\s+electronic|charge\s+transport\s+(?:through|across)\s+"
            r"(?:a\s+)?(?:single\s+)?molecule|molecular\s+charge\s+transport|"
            r"electron\s+transport\s+(?:through|across)\s+(?:a\s+)?(?:single\s+)?molecule",
            re.IGNORECASE,
        ),
    ),
    (
        "junction method",
        2.0,
        re.compile(r"EGaIn|CP[\s-]?AFM|graphene[\s-]?molecule[\s-]?graphene|nanopore", re.IGNORECASE),
    ),
    (
        "conductance histogram / peak",
        1.5,
        re.compile(
            r"conductance\s+(?:histogram|peak|plateau|trace|measurement|value|of|"
            r"versus|voltage|step)|plateau\s+length|2D\s+histogram",
            re.IGNORECASE,
        ),
    ),
    (
        "quantum interference",
        1.5,
        re.compile(r"quantum\s+interference|destructive\s+quantum|constructive\s+quantum", re.IGNORECASE),
    ),
    (
        "molecular wire / SAM transport",
        1.5,
        re.compile(
            r"molecular\s+wire|self[\s-]assembled\s+monolayer\s+(?:junction|transport|tunnel)|"
            r"molecular\s+monolayer\s+transport",
            re.IGNORECASE,
        ),
    ),
    (
        "anchoring group",
        1.0,
        re.compile(
            r"anchor(?:ing)?\s+group|thiol|pyridin(?:e|yl)\s+anchor|amine\s+anchor|"
            r"phosphonic\s+acid\s+anchor",
            re.IGNORECASE,
        ),
    ),
]

RELEVANCE_NEGATIVES: list[tuple[str, float, re.Pattern[str]]] = [
    (
        "ionic/electrolyte conductivity",
        -3.0,
        re.compile(
            r"ionic\s+conductivit|proton\s+conductivit|electrolyte\s+conductivit|"
            r"lithium[\s-]?ion\s+conductivit|sodium[\s-]?ion\s+conductivit|"
            r"solid\s+electrolyte",
            re.IGNORECASE,
        ),
    ),
    (
        "thermal conductivity",
        -3.0,
        re.compile(r"thermal\s+conductivit|heat\s+conduct", re.IGNORECASE),
    ),
    (
        "bulk/film conductivity",
        -1.5,
        re.compile(
            r"(?:thin\s+)?film\s+conductivit|bulk\s+conductivit|sheet\s+resistance|"
            r"electrical\s+conductivit\s+of\s+the\s+(?:film|polymer|material)",
            re.IGNORECASE,
        ),
    ),
]

RELATED_THRESHOLD = 5.0
BORDERLINE_THRESHOLD = 2.0


def find_pdftotext() -> str | None:
    found = shutil.which("pdftotext")
    if found:
        return found
    candidates: list[Path] = [
        Path("/opt/homebrew/bin/pdftotext"),
        Path("/usr/local/bin/pdftotext"),
        Path("/usr/bin/pdftotext"),
    ]
    runtime_root = Path.home() / ".cache" / "codex-runtimes"
    if runtime_root.exists():
        candidates.extend(runtime_root.glob("**/pdftotext"))
    for path in candidates:
        if path.is_file() and path.stat().st_mode & 0o111:
            return str(path)
    return None


def clean_text(value: str) -> str:
    value = value.replace("\x00", " ")
    value = value.translate(SUPERSCRIPT_TRANSLATION)
    value = value.replace("\r\n", "\n").replace("\r", "\n")
    value = re.sub(r"-\n(?=[a-z])", "", value)
    value = re.sub(r"[ \t]+", " ", value)
    value = re.sub(r"\n{3,}", "\n\n", value)
    return value.strip()


def sanitize_for_excel(value: object) -> object:
    """Remove characters that are illegal in XLSX cells (mostly control chars)."""
    if not isinstance(value, str):
        return value
    return "".join(
        ch if (ch in "\t\n\r" or ord(ch) >= 0x20) and ch not in "\x0b\x0c" else " "
        for ch in value
    )


def extract_pdf_pages(pdf_path: Path) -> list[str]:
    pdftotext = find_pdftotext()
    if pdftotext:
        result = subprocess.run(
            [pdftotext, "-layout", "-enc", "UTF-8", str(pdf_path), "-"],
            check=False,
            capture_output=True,
            text=True,
        )
        if result.returncode == 0 and result.stdout.strip():
            pages = result.stdout.split("\f")
            return [clean_text(page) for page in pages if clean_text(page)]

    try:
        from pypdf import PdfReader  # type: ignore
    except Exception as exc:  # pragma: no cover - depends on local environment
        raise RuntimeError(
            "No usable PDF text extractor. Install Poppler or pypdf, then rerun. "
            "On macOS: brew install poppler"
        ) from exc

    reader = PdfReader(str(pdf_path))  # type: ignore
    pages = [clean_text(page.extract_text() or "") for page in reader.pages]
    return [page for page in pages if page]


def safe_id(value: str) -> str:
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._-")
    return value or "paper"


def load_manifest(path: Path | None) -> dict[str, dict[str, str]]:
    if not path or not path.exists():
        return {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    result: dict[str, dict[str, str]] = {}
    for row in rows:
        for key in ("paper_id", "file_name"):
            value = (row.get(key) or "").strip()
            if value:
                result[value] = row
    return result


def metadata_for(
    pdf_path: Path,
    pages: list[str],
    manifest: dict[str, dict[str, str]],
) -> dict[str, str]:
    paper_id = safe_id(pdf_path.stem)
    row = manifest.get(pdf_path.name) or manifest.get(paper_id) or {}
    first_page = pages[0] if pages else ""
    doi_match = DOI_RE.search(" ".join(pages[:2]))
    title = (row.get("title") or "").strip()
    if not title:
        lines = [line.strip() for line in first_page.splitlines() if line.strip()]
        title = next((line for line in lines[:20] if len(line) > 25), pdf_path.stem)
    return {
        "paper_id": (row.get("paper_id") or paper_id).strip(),
        "file_name": pdf_path.name,
        "doi": (row.get("doi") or (doi_match.group(0) if doi_match else "")).strip(),
        "title": title,
        "journal": (row.get("journal") or "").strip(),
        "year": (row.get("year") or "").strip(),
    }


def nearest_section(full_text: str, absolute_pos: int) -> str:
    prefix = full_text[max(0, absolute_pos - 4000) : absolute_pos]
    matches = list(SECTION_RE.finditer(prefix))
    if not matches:
        return ""
    return clean_text(matches[-1].group(1)).title()


def nearest_figure_table(context: str) -> str:
    matches = list(FIGURE_TABLE_RE.finditer(context))
    if not matches:
        return ""
    return clean_text(matches[-1].group(0))


def looks_like_molecule_label(value: str) -> bool:
    """判断一个 token 是否像分子标号/名称（1、1a、AC1、BIPY、S-T1…）。"""
    value = clean_text(value)
    if not value:
        return False
    lowered = value.lower()
    if lowered in MOLECULE_STOPWORDS or lowered in TECH_STOPWORDS:
        return False
    # 去掉结尾数字后若是通用词（junction32、molecule1），说明上标引用号被粘到了
    # 普通词后面，不是真正的分子标号。
    stem = re.sub(r"\d+$", "", lowered)
    if stem and stem in MOLECULE_STOPWORDS:
        return False
    # 纯数字（化合物编号）通常 1–2 位；三位以上多半是引用号/图表号。
    if value.isdigit():
        return len(value) <= 2
    # 带数字的（1a、AC1、C60、S-T1）几乎一定是分子标号。
    if any(ch.isdigit() for ch in value):
        return True
    # 纯名称（BIPY、TPD、bipyridine-Au）需要至少 3 个字符、含大写字母。
    if len(value) < 3:
        return False
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+)*", value):
        return False
    if not any(ch.isupper() for ch in value):
        return False
    # 无数字时，只接受全大写缩写或带连字符的化学名，避免普通英文词（During/Finally）。
    return value.isupper() or "-" in value


def guess_molecule_label(context: str) -> str:
    for pattern in MOLECULE_LABEL_PATTERNS:
        for match in reversed(list(pattern.finditer(context))):
            value = clean_text(match.group(1))
            if looks_like_molecule_label(value):
                return value
    return ""


def detect_first(context: str, patterns: list[tuple[str, re.Pattern[str]]]) -> str:
    for label, pattern in patterns:
        if pattern.search(context):
            return label
    return ""


def judge_relevance(pages: list[str], metadata: dict[str, str]) -> PaperRelevance:
    """先判断这篇论文是否与分子电导/单分子输运相关。

    采用加权关键词启发式：正面信号（单分子结、break junction、G0 等）累加，
    负面信号（离子导电、热导、薄膜导电）扣分。返回 related / borderline /
    unrelated；只有 related / borderline 才会进入数值提取。
    """
    score = 0.0
    matched: list[str] = []
    negative: list[str] = []
    evidence_quote = ""
    evidence_page = 0

    for page_number, page_text in enumerate(pages, start=1):
        text = page_text or ""
        if not text:
            continue
        for label, weight, pattern in RELEVANCE_SIGNALS:
            hits = list(pattern.finditer(text))
            if not hits:
                continue
            if label not in matched:
                matched.append(label)
            # 出现次数有上限，避免一篇反复出现某个词就无限加分。
            score += weight * min(len(hits), 3)
            if not evidence_quote:
                hit = hits[0]
                evidence_quote = clean_text(text[max(0, hit.start() - 160) : hit.end() + 160])
                evidence_page = page_number
        for label, weight, pattern in RELEVANCE_NEGATIVES:
            hits = list(pattern.finditer(text))
            if not hits:
                continue
            if label not in negative:
                negative.append(label)
            score += weight * min(len(hits), 3)

    if score >= RELATED_THRESHOLD:
        relevance = "related"
        notes = "命中分子电导/单分子输运特征，进入数据提取。"
    elif score >= BORDERLINE_THRESHOLD:
        relevance = "borderline"
        notes = "仅命中部分相关特征，已提取但必须人工确认是否属于分子电导。"
    else:
        relevance = "unrelated"
        notes = "未命中分子电导特征，跳过数据提取。"

    return PaperRelevance(
        paper_id=metadata.get("paper_id", ""),
        file_name=metadata.get("file_name", ""),
        doi=metadata.get("doi", ""),
        title=metadata.get("title", ""),
        journal=metadata.get("journal", ""),
        year=metadata.get("year", ""),
        pages=len(pages),
        relevance=relevance,
        relevance_score=round(score, 1),
        matched_signals="; ".join(matched),
        negative_signals="; ".join(negative),
        evidence_page=evidence_page,
        evidence_quote=evidence_quote,
        notes=notes,
    )


def summarize_molecules(candidates: Iterable[Candidate]) -> list[MoleculeRow]:
    """把候选行按“论文 + 分子标号”聚合成每个分子一条代表电导值。"""
    groups: dict[tuple[str, str], list[Candidate]] = {}
    order: list[tuple[str, str]] = []
    for candidate in candidates:
        if not candidate.conductance_G0:
            continue
        try:
            if float(candidate.conductance_G0) <= 0:
                continue
        except (TypeError, ValueError):
            continue
        key = (candidate.paper_id, candidate.molecule_label or "")
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(candidate)

    rows: list[MoleculeRow] = []
    paper_seq: dict[str, int] = {}
    for key in order:
        items = groups[key]
        # 代表值取置信度最高的一条；同分时取页码更靠前的。
        best = max(items, key=lambda item: (item.confidence, -item.page))
        # 稳定行号：同一篇论文内按出现顺序编号，供手动命名定位，跨重启不变。
        seq = paper_seq.get(best.paper_id, 0)
        paper_seq[best.paper_id] = seq + 1
        distinct = sorted({item.conductance_G0 for item in items}, key=lambda value: float(value))
        needs_review = 1 if (best.needs_review or len(distinct) > 1) else 0
        notes: list[str] = []
        if len(distinct) > 1:
            notes.append(f"同一分子出现 {len(distinct)} 个不同数值，需核对")
        if not best.molecule_label:
            notes.append("论文未给出明确分子标号")
        if best.needs_review:
            notes.append("代表值本身标记待复核")
        rows.append(
            MoleculeRow(
                paper_id=best.paper_id,
                file_name=best.file_name,
                row_id=f"{best.paper_id}#{seq}",
                doi=best.doi,
                title=best.title,
                journal=best.journal,
                year=best.year,
                molecule_label=best.molecule_label,
                molecule_name=best.molecule_name,
                n_measurements=len(items),
                n_distinct_values=len(distinct),
                conductance_G0=best.conductance_G0,
                log10_G_G0=best.log10_G_G0,
                conductance_as_reported=best.conductance_as_reported,
                reported_unit=best.reported_unit,
                all_values_G0="; ".join(distinct),
                measurement_method=best.measurement_method,
                electrode=best.electrode,
                anchor_group=best.anchor_group,
                page=best.page,
                evidence_quote=best.evidence_quote,
                confidence=best.confidence,
                needs_review=needs_review,
                review_notes="；".join(notes),
            )
        )
    return rows


def detect_error_or_range(context: str) -> str:
    patterns = [
        re.compile(r"\d+(?:\.\d+)?\s*(?:±|\+/-)\s*\d+(?:\.\d+)?\s*(?:G0|G_0|G₀|nS|µS|μS|uS|mS|S)?", re.I),
        re.compile(r"(?:from|between)\s+\d+(?:\.\d+)?\s*(?:to|and|-|–)\s*\d+(?:\.\d+)?\s*(?:G0|G_0|G₀|nS|µS|μS|uS|mS|S)?", re.I),
    ]
    for pattern in patterns:
        match = pattern.search(context)
        if match:
            return clean_text(match.group(0))
    return ""


def detect_sample_size(context: str) -> str:
    patterns = [
        re.compile(r"\b(\d[\d,]*)\s+(?:junctions|traces|curves|devices|measurements|samples)\b", re.I),
        re.compile(r"\b(?:n|N)\s*=\s*(\d[\d,]*)", re.I),
    ]
    for pattern in patterns:
        match = pattern.search(context)
        if match:
            return match.group(1).replace(",", "")
    return ""


def detect_temperature(context: str) -> str:
    patterns = [
        re.compile(r"\b\d+(?:\.\d+)?\s*K\b", re.I),
        re.compile(r"\b\d+(?:\.\d+)?\s*°?\s*C\b", re.I),
        re.compile(r"\broom temperature\b", re.I),
    ]
    for pattern in patterns:
        match = pattern.search(context)
        if match:
            return clean_text(match.group(0))
    return ""


def context_type(context: str) -> str:
    if re.search(r"single[\s-]?molecule|break junction|STM[\s-]?BJ|MCBJ|EC[\s-]?STM", context, re.I):
        return "single-molecule"
    if re.search(r"SAM|self-assembled monolayer|monolayer|molecular wire|unimolecular", context, re.I):
        return "molecular-assembly"
    return "unclear"


def format_number(value: float) -> str:
    if value == 0:
        return "0"
    if abs(value) >= 1e-3 and abs(value) < 1e6:
        return f"{value:.10g}"
    return f"{value:.6e}"


def to_float(text: str) -> float:
    """Parse a number, tolerating unicode minus/en-dash signs and a leading plus."""
    normalized = (
        text.strip()
        .replace("−", "-")
        .replace("–", "-")
        .replace("—", "-")
        .replace("⁻", "-")
    )
    if normalized.startswith("+"):
        normalized = normalized[1:]
    return float(normalized)


def convert_to_g0(value: float, unit: str) -> float | None:
    unit_key = unit.replace("&#8320;", "₀").strip()
    if unit_key in {"G0", "G_0", "G₀"}:
        return value
    if unit_key.lower() == "ps":
        # 1 pS = 1e-6 uS; G0_MICROSIEMENS is G0 expressed in microsiemens.
        return (value / 1_000_000.0) / G0_MICROSIEMENS
    if unit_key.lower() == "ns":
        return (value / 1000.0) / G0_MICROSIEMENS
    if unit_key.lower() in {"µs", "μs", "us"}:
        return value / G0_MICROSIEMENS
    if unit_key.lower() == "ms":
        return (value * 1000.0) / G0_MICROSIEMENS
    if unit_key.lower() == "s":
        return (value * 1_000_000.0) / G0_MICROSIEMENS
    return None


def page_offsets(pages: list[str]) -> tuple[str, list[int]]:
    full_text = "\n".join(pages)
    offsets: list[int] = []
    cursor = 0
    for page in pages:
        offsets.append(cursor)
        cursor += len(page) + 1
    return full_text, offsets


def make_candidate(
    metadata: dict[str, str],
    page_number: int,
    full_text: str,
    absolute_pos: int,
    page_text: str,
    start: int,
    end: int,
    raw_value: str,
    reported_unit: str,
    conductance_g0: float | None,
    match_kind: str,
    review_note: str = "",
) -> Candidate:
    context = page_text[max(0, start - 320) : min(len(page_text), end + 320)]
    context = clean_text(context)
    confidence = 0.45
    if MOLECULAR_CONTEXT_RE.search(context):
        confidence = 0.82
    if match_kind in {"direct_g0", "scientific_g0", "power_g0"} or reported_unit.lower() in {"ns", "µs", "μs", "us", "ms"}:
        confidence += 0.08
    molecule_label = guess_molecule_label(context)
    if molecule_label:
        confidence += 0.04
    confidence = min(confidence, 0.99)
    # A single-molecule conductance cannot exceed the conductance quantum (1 G0).
    # Values above 1 G0 are almost always unit or column-extraction errors, so flag them.
    physically_reasonable = (
        conductance_g0 is not None and 0 < conductance_g0 <= 1.0
    )
    needs_review = (
        1 if confidence < 0.86 or not molecule_label or not physically_reasonable else 0
    )
    if review_note:
        needs_review = 1
    log_value = ""
    if conductance_g0 is not None and conductance_g0 > 0:
        log_value = format_number(math.log10(conductance_g0))
    return Candidate(
        paper_id=metadata["paper_id"],
        file_name=metadata["file_name"],
        doi=metadata["doi"],
        title=metadata["title"],
        journal=metadata["journal"],
        year=metadata["year"],
        page=page_number,
        section=nearest_section(full_text, absolute_pos),
        figure_table=nearest_figure_table(context),
        molecule_label=molecule_label,
        measurement_method=detect_first(context, METHOD_PATTERNS),
        electrode=detect_first(context, ELECTRODE_PATTERNS),
        anchor_group=detect_first(context, ANCHOR_PATTERNS),
        conductance_as_reported=clean_text(raw_value),
        reported_unit=reported_unit,
        conductance_G0=format_number(conductance_g0) if conductance_g0 is not None else "",
        log10_G_G0=log_value,
        error_or_range=detect_error_or_range(context),
        sample_size=detect_sample_size(context),
        temperature=detect_temperature(context),
        solvent=detect_first(context, SOLVENT_PATTERNS),
        context_type=context_type(context),
        match_kind=match_kind,
        evidence_quote=context,
        confidence=round(confidence, 2),
        needs_review=needs_review,
        review_notes=review_note,
    )


def find_candidates(
    pages: list[str],
    metadata: dict[str, str],
) -> list[Candidate]:
    full_text, offsets = page_offsets(pages)
    candidates: list[Candidate] = []

    for page_index, page_text in enumerate(pages):
        offset = offsets[page_index]
        for match in SCI_G0_RE.finditer(page_text):
            mantissa = float(match.group("mantissa"))
            exponent = to_float(match.group("exponent"))
            value = mantissa * (10 ** exponent)
            raw = match.group(0)
            note = ""
            # Some PDFs (e.g. Wiley) drop the exponent's minus glyph from the text
            # layer, leaving "8.17×10 4 G0" for what is really 8.17×10⁻⁴ G0. A
            # single-molecule conductance can never exceed 1 G0, so a lone positive
            # exponent that produces >1 G0 is almost certainly a lost minus sign.
            if value > 1.0 and exponent > 0 and re.search(r"10\s", raw):
                value = mantissa * (10 ** (-exponent))
                note = "PDF 文本层疑似丢失指数负号；已按负指数重算，请核对原文。"
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    raw,
                    match.group("unit"),
                    value,
                    "scientific_g0",
                    note,
                )
            )
        for match in POWER_G0_RE.finditer(page_text):
            exponent = to_float(match.group("exponent"))
            value = 10 ** exponent
            raw = match.group(0)
            note = ""
            if value > 1.0 and exponent > 0 and re.search(r"10\s", raw):
                value = 10 ** (-exponent)
                note = "PDF 文本层疑似丢失指数负号；已按负指数重算，请核对原文。"
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    raw,
                    match.group("unit"),
                    value,
                    "power_g0",
                    note,
                )
            )
        for match in DIRECT_G0_RE.finditer(page_text):
            # Skip a value that is really the exponent of a preceding "10" (e.g. the
            # "4" in a spaced "10 4 G0"); it is handled by the power/scientific rules.
            if re.search(r"10\s*$", page_text[: match.start()]):
                continue
            value = float(match.group("value"))
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    match.group(0),
                    match.group("unit"),
                    value,
                    "direct_g0",
                )
            )
        for match in SIEMENS_RE.finditer(page_text):
            value = float(match.group("value"))
            unit = match.group("unit")
            unit_key = unit.lower()
            # "G0 = 77.48 µS" is the conductance-quantum constant, not a molecule.
            if unit_key in {"µs", "μs", "us"} and abs(value - G0_MICROSIEMENS) < 0.5:
                continue
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    match.group(0),
                    unit,
                    convert_to_g0(value, unit),
                    "siemens",
                )
            )
        for match in LOG_G0_RE.finditer(page_text):
            log_value = to_float(match.group("value"))
            ctx = clean_text(page_text[max(0, match.start() - 320) : match.end() + 320])
            note = ""
            # A real log10(G/G0) for a single molecule is negative. A non-negative
            # value inside a figure caption or axis label (e.g. "log(G/G0) = 7.0"
            # next to "Figure 3 ... counts vs log(G/G0)") is not data: drop it.
            if log_value >= 0:
                if re.search(r"figure|fig\.|table|counts|axis|histogram|distribution", ctx, re.I):
                    continue
                note = "log10(G/G0) 为正，物理上不合理（G > G0），疑似说明文字，请核对原文。"
            value = 10 ** log_value
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    match.group(0),
                    "log10(G/G0)",
                    value,
                    "log_g0",
                    note,
                )
            )
        for match in LOG_G0_REVERSED_RE.finditer(page_text):
            log_value = to_float(match.group("value"))
            ctx = clean_text(page_text[max(0, match.start() - 320) : match.end() + 320])
            note = ""
            if log_value >= 0:
                if re.search(r"figure|fig\.|table|counts|axis|histogram|distribution", ctx, re.I):
                    continue
                note = "log10(G/G0) 为正，物理上不合理（G > G0），疑似说明文字，请核对原文。"
            value = 10 ** log_value
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    match.group(0),
                    "log10(G/G0)",
                    value,
                    "log_g0",
                    note,
                )
            )
        for match in COND_UNIT_RE.finditer(page_text):
            value = float(match.group("value"))
            unit = match.group("unit")
            candidates.append(
                make_candidate(
                    metadata,
                    page_index + 1,
                    full_text,
                    offset + match.start(),
                    page_text,
                    match.start(),
                    match.end(),
                    match.group(0),
                    unit,
                    convert_to_g0(value, unit),
                    "conductance_unit",
                )
            )

    unique: dict[tuple[str, str, str, str, str], Candidate] = {}
    for candidate in candidates:
        unique.setdefault(candidate.key(), candidate)
    return sorted(unique.values(), key=lambda item: (item.paper_id, item.page, -item.confidence))


def extract_pdfs(
    pdf_dir: Path,
    manifest: dict[str, dict[str, str]],
    min_confidence: float = 0.0,
) -> tuple[list[Candidate], list[dict[str, str]], list[PaperRelevance]]:
    candidates: list[Candidate] = []
    coverage: list[dict[str, str]] = []
    relevance_rows: list[PaperRelevance] = []
    pdf_paths = sorted(pdf_dir.rglob("*.pdf"))
    if not pdf_paths:
        raise SystemExit(f"No PDF files found under: {pdf_dir}")
    for pdf_path in pdf_paths:
        try:
            pages = extract_pdf_pages(pdf_path)
        except RuntimeError as exc:
            print(f"[WARN] could not read {pdf_path.name}: {exc} (marked as no_text_layer)", file=sys.stderr)
            pages = []
        if not pages:
            print(f"[WARN] no text layer: {pdf_path}", file=sys.stderr)
            metadata = metadata_for(pdf_path, pages, manifest)
            relevance_rows.append(
                PaperRelevance(
                    paper_id=metadata["paper_id"],
                    file_name=pdf_path.name,
                    doi=metadata["doi"],
                    title=metadata["title"],
                    journal=metadata["journal"],
                    year=metadata["year"],
                    pages=0,
                    relevance="unrelated",
                    relevance_score=0.0,
                    notes="没有文本层，无法判断相关性；OCR 后重跑。",
                )
            )
            coverage.append(
                {
                    "paper_id": metadata["paper_id"],
                    "file_name": pdf_path.name,
                    "pages": "0",
                    "candidate_rows": "0",
                    "status": "no_text_layer",
                    "notes": "OCR required before rule-based extraction",
                }
            )
            candidates.append(
                Candidate(
                    paper_id=metadata["paper_id"],
                    file_name=pdf_path.name,
                    doi=metadata["doi"],
                    title=metadata["title"],
                    journal=metadata["journal"],
                    year=metadata["year"],
                    confidence=0.0,
                    needs_review=1,
                    review_notes="no text layer detected; run OCR, then rerun text and extract",
                )
            )
            continue
        metadata = metadata_for(pdf_path, pages, manifest)

        # 第一步：先判断论文是否与分子电导相关。不相关则跳过数值提取。
        relevance = judge_relevance(pages, metadata)
        relevance_rows.append(relevance)
        if relevance.relevance == "unrelated":
            print(f"[SKIP] {pdf_path.name}: unrelated to molecular conductance", file=sys.stderr)
            coverage.append(
                {
                    "paper_id": metadata["paper_id"],
                    "file_name": pdf_path.name,
                    "pages": str(len(pages)),
                    "candidate_rows": "0",
                    "status": "not_related_molecular_conductance",
                    "notes": relevance.notes,
                }
            )
            continue

        found = find_candidates(pages, metadata)
        found = [item for item in found if item.confidence >= min_confidence]
        candidates.extend(found)
        status = "ok" if found else "no_numeric_candidate_in_text"
        notes = (
            "candidate rows extracted from text"
            if found
            else "no numeric conductance value detected in text; check figures, tables, or Supporting Information"
        )
        if relevance.relevance == "borderline":
            notes = f"{notes}（相关性: {relevance.relevance_score}）"
        coverage.append(
            {
                "paper_id": metadata["paper_id"],
                "file_name": pdf_path.name,
                "pages": str(len(pages)),
                "candidate_rows": str(len(found)),
                "status": status,
                "notes": notes,
            }
        )
        if not found:
            candidates.append(
                Candidate(
                    paper_id=metadata["paper_id"],
                    file_name=pdf_path.name,
                    doi=metadata["doi"],
                    title=metadata["title"],
                    journal=metadata["journal"],
                    year=metadata["year"],
                    confidence=0.0,
                    needs_review=1,
                    review_notes=notes,
                )
            )
        print(f"[OK] {pdf_path.name}: {len(found)} candidate rows", file=sys.stderr)
    return candidates, coverage, relevance_rows


def write_coverage(rows: list[dict[str, str]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COVERAGE_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_csv(candidates: Iterable[Candidate], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES)
        writer.writeheader()
        for candidate in candidates:
            writer.writerow(asdict(candidate))


def write_molecules(rows: Iterable[MoleculeRow], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MOLECULE_FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(asdict(row))


def write_relevance(rows: Iterable[PaperRelevance], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RELEVANCE_FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(asdict(row))


CANDIDATE_WIDTHS = {
    "paper_id": 18,
    "file_name": 34,
    "doi": 26,
    "title": 48,
    "journal": 22,
    "year": 8,
    "page": 7,
    "section": 22,
    "figure_table": 16,
    "molecule_label": 16,
    "conductance_as_reported": 24,
    "reported_unit": 16,
    "conductance_G0": 18,
    "log10_G_G0": 12,
    "match_kind": 16,
    "evidence_quote": 80,
    "confidence": 10,
    "needs_review": 12,
    "review_notes": 40,
}

MOLECULE_WIDTHS = {
    "row_id": 16,
    "paper_id": 18,
    "file_name": 34,
    "doi": 26,
    "title": 46,
    "journal": 22,
    "year": 8,
    "molecule_label": 14,
    "molecule_name": 22,
    "n_measurements": 12,
    "n_distinct_values": 12,
    "conductance_G0": 18,
    "log10_G_G0": 12,
    "conductance_as_reported": 22,
    "reported_unit": 14,
    "all_values_G0": 30,
    "measurement_method": 20,
    "electrode": 12,
    "anchor_group": 14,
    "page": 7,
    "evidence_quote": 80,
    "confidence": 10,
    "needs_review": 12,
    "review_notes": 40,
}

RELEVANCE_WIDTHS = {
    "paper_id": 20,
    "file_name": 34,
    "doi": 26,
    "title": 48,
    "journal": 22,
    "year": 8,
    "pages": 8,
    "relevance": 14,
    "relevance_score": 14,
    "matched_signals": 46,
    "negative_signals": 30,
    "evidence_page": 12,
    "evidence_quote": 80,
    "notes": 40,
}


def write_xlsx(
    candidates: list[Candidate],
    output_path: Path,
    relevance: Iterable[PaperRelevance] | None = None,
    molecules: Iterable[MoleculeRow] | None = None,
    coverage: Iterable[dict[str, str]] | None = None,
) -> None:
    """写出多工作表 Excel。

    工作表顺序：分子电导汇总 → 提取结果 → 论文相关性 → 覆盖情况 → 字段说明。
    传入 molecules 时“分子电导汇总”即用户需要的“每个分子电导是多少”总表。
    """
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except Exception as exc:  # pragma: no cover - depends on local environment
        raise RuntimeError("openpyxl is not installed; rerun with --out only or install openpyxl") from exc

    workbook = Workbook()
    header_fill = PatternFill("solid", fgColor="D9EAF7")
    header_font = Font(bold=True)

    def add_data_sheet(
        title: str,
        fieldnames: list[str],
        rows: Iterable[dict],
        widths: dict[str, int],
    ) -> None:
        sheet = workbook.create_sheet(title=title)
        sheet.append(list(fieldnames))
        for row in rows:
            sheet.append([sanitize_for_excel(row.get(name, "")) for name in fieldnames])
        for cell in sheet[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(vertical="center", wrap_text=True)
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
        for index, name in enumerate(fieldnames, start=1):
            sheet.column_dimensions[get_column_letter(index)].width = widths.get(name, 18)
        for row in sheet.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = Alignment(vertical="top", wrap_text=True)

    def add_notes_sheet(title: str, notes_map: dict[str, str]) -> None:
        sheet = workbook.create_sheet(title=title)
        sheet.append(["字段", "说明"])
        for name, note in notes_map.items():
            sheet.append([name, note])
        sheet.column_dimensions["A"].width = 30
        sheet.column_dimensions["B"].width = 100
        for cell in sheet[1]:
            cell.fill = header_fill
            cell.font = header_font
        for row in sheet.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = Alignment(vertical="top", wrap_text=True)

    molecule_list = list(molecules) if molecules is not None else []
    if molecule_list:
        add_data_sheet(
            "分子电导汇总",
            MOLECULE_FIELDNAMES,
            [asdict(item) for item in molecule_list],
            MOLECULE_WIDTHS,
        )
    add_data_sheet("提取结果", FIELDNAMES, [asdict(item) for item in candidates], CANDIDATE_WIDTHS)
    if relevance is not None:
        add_data_sheet(
            "论文相关性",
            RELEVANCE_FIELDNAMES,
            [asdict(item) for item in relevance],
            RELEVANCE_WIDTHS,
        )
    if coverage is not None:
        add_data_sheet("覆盖情况", COVERAGE_FIELDS, list(coverage), {})
    combined_notes = dict(FIELD_NOTES)
    if molecule_list:
        combined_notes.update(MOLECULE_FIELD_NOTES)
    if relevance is not None:
        combined_notes.update(RELEVANCE_FIELD_NOTES)
    add_notes_sheet("字段说明", combined_notes)

    # 删除 openpyxl 默认创建的空白表，避免出现多余的 “Sheet”。
    if "Sheet" in workbook.sheetnames:
        workbook.remove(workbook["Sheet"])

    output_path.parent.mkdir(parents=True, exist_ok=True)
    workbook.save(output_path)


def command_init(args: argparse.Namespace) -> int:
    base = Path(args.dir)
    for relative in ("papers", "outputs", "work/text", "prompts", "schemas", "tests"):
        (base / relative).mkdir(parents=True, exist_ok=True)
    manifest = base / "papers" / "paper_manifest.csv"
    if not manifest.exists():
        with manifest.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS)
            writer.writeheader()
    print(f"Initialized: {base}")
    print(f"Manifest: {manifest}")
    return 0


def command_doctor(args: argparse.Namespace) -> int:
    pdftotext = find_pdftotext()
    print(f"Python: {sys.version.split()[0]}")
    print(f"pdftotext: {pdftotext or 'NOT FOUND'}")
    try:
        import openpyxl  # type: ignore

        print(f"openpyxl: {openpyxl.__version__}")
    except Exception:
        print("openpyxl: NOT FOUND")
    print(f"Working directory: {Path.cwd()}")
    return 0


def command_text(args: argparse.Namespace) -> int:
    pdf_dir = Path(args.pdf_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_paths = sorted(pdf_dir.rglob("*.pdf"))
    if not pdf_paths:
        raise SystemExit(f"No PDF files found under: {pdf_dir}")
    for pdf_path in pdf_paths:
        try:
            pages = extract_pdf_pages(pdf_path)
        except RuntimeError as exc:
            print(f"[WARN] could not read text from {pdf_path.name}: {exc}", file=sys.stderr)
            print(f"[SKIP] {pdf_path.name}")
            continue
        text_path = out_dir / f"{safe_id(pdf_path.stem)}.txt"
        text_path.write_text("\n\n--- PAGE BREAK ---\n\n".join(pages), encoding="utf-8")
        print(f"[OK] {pdf_path.name} -> {text_path}")
    return 0


def command_extract(args: argparse.Namespace) -> int:
    pdf_dir = Path(args.pdf_dir)
    manifest_path = Path(args.manifest) if args.manifest else None
    candidates, coverage, relevance = extract_pdfs(
        pdf_dir=pdf_dir,
        manifest=load_manifest(manifest_path),
        min_confidence=args.min_confidence,
    )
    write_csv(candidates, Path(args.out))
    print(f"[OK] CSV: {args.out} ({len(candidates)} rows)")
    coverage_path = Path(args.coverage_out)
    write_coverage(coverage, coverage_path)
    print(f"[OK] Coverage: {coverage_path} ({len(coverage)} papers)")
    molecules = summarize_molecules(candidates)
    write_molecules(molecules, Path(args.molecules_out))
    print(f"[OK] Molecules: {args.molecules_out} ({len(molecules)} rows)")
    write_relevance(relevance, Path(args.relevance_out))
    print(f"[OK] Relevance: {args.relevance_out} ({len(relevance)} papers)")
    if args.xlsx:
        write_xlsx(candidates, Path(args.xlsx), relevance=relevance, molecules=molecules, coverage=coverage)
        print(f"[OK] XLSX: {args.xlsx} ({len(candidates)} rows, {len(molecules)} molecules)")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Agent 1.0: extract molecular conductance candidates from chemistry PDFs."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    init_parser = subparsers.add_parser("init", help="Create project folders and manifest template.")
    init_parser.add_argument("--dir", default=".", help="Project directory to initialize.")
    init_parser.set_defaults(func=command_init)

    doctor_parser = subparsers.add_parser("doctor", help="Check local dependencies.")
    doctor_parser.set_defaults(func=command_doctor)

    text_parser = subparsers.add_parser("text", help="Extract PDF text into reviewable text files.")
    text_parser.add_argument("--pdf-dir", default="papers", help="Folder containing PDF files.")
    text_parser.add_argument("--out-dir", default="work/text", help="Folder for extracted text.")
    text_parser.set_defaults(func=command_text)

    extract_parser = subparsers.add_parser("extract", help="Extract conductance candidates.")
    extract_parser.add_argument("--pdf-dir", default="papers", help="Folder containing PDF files.")
    extract_parser.add_argument("--out", default="outputs/conductance_candidates.csv", help="CSV output path.")
    extract_parser.add_argument("--xlsx", default="", help="Optional XLSX output path.")
    extract_parser.add_argument(
        "--molecules-out",
        default="outputs/molecule_conductance.csv",
        help="CSV with one representative conductance per molecule.",
    )
    extract_parser.add_argument(
        "--relevance-out",
        default="outputs/paper_relevance.csv",
        help="CSV with per-paper molecular-conductance relevance judgment.",
    )
    extract_parser.add_argument("--manifest", default="papers/paper_manifest.csv", help="Optional manifest CSV.")
    extract_parser.add_argument(
        "--coverage-out",
        default="outputs/coverage.csv",
        help="CSV showing whether each PDF produced text and candidate rows.",
    )
    extract_parser.add_argument(
        "--min-confidence",
        type=float,
        default=0.0,
        help="Drop rows below this confidence. Keep 0.0 for review-first workflows.",
    )
    extract_parser.set_defaults(func=command_extract)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
