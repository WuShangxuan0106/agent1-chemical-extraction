#!/usr/bin/env python3
"""Agent 1.0: rule-based extraction of molecular conductance data from PDFs.

The first version is deliberately conservative. It extracts candidate numeric
values, keeps the surrounding source text as evidence, normalizes common
conductance units to G0, and marks uncertain rows for manual review.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from typing import Callable, Iterable, Mapping

import structures
from structures import is_valid_png, safe_structure_image


G0_MICROSIEMENS = 77.4809
PROJECT_DIR = Path(__file__).resolve().parent
WORKSPACE_ROOT = PROJECT_DIR
PUBCHEM_CACHE_PATH = PROJECT_DIR / "work" / "pubchem_cache.json"
STRUCTURE_IMAGE_DIR = PROJECT_DIR / "outputs" / "structure_images"


def configure_workspace(root: str | Path) -> Path:
    """Point every mutable/cache path at an isolated analysis workspace."""
    global WORKSPACE_ROOT, PUBCHEM_CACHE_PATH, STRUCTURE_IMAGE_DIR
    WORKSPACE_ROOT = Path(root).expanduser().resolve()
    PUBCHEM_CACHE_PATH = WORKSPACE_ROOT / "work" / "pubchem_cache.json"
    STRUCTURE_IMAGE_DIR = WORKSPACE_ROOT / "outputs" / "structure_images"
    return WORKSPACE_ROOT


FIELDNAMES = [
    "candidate_id",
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
    "standard_name",
    "configuration_or_state",
    "measurement_method",
    "electrode",
    "anchor_group",
    "condition_summary",
    "condition_evidence",
    "condition_binding",
    "condition_id",
    "molecule_row_id",
    "structure_row_id",
    "conductance_as_reported",
    "reported_unit",
    "conductance_G0",
    "log10_G_G0",
    "error_or_range",
    "concentration",
    "bias_voltage",
    "electrode_potential",
    "sample_size",
    "temperature",
    "solvent",
    "environment",
    "light_exposure",
    "series_resistor",
    "pubchem_cid",
    "smiles",
    "inchi_key",
    "structure_source",
    "structure_image",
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
    "standard_name",
    "configuration_or_state",
    "condition_summary",
    "condition_evidence",
    "condition_binding",
    "condition_ids",
    "candidate_ids",
    "structure_row_id",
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
    "concentration",
    "bias_voltage",
    "electrode_potential",
    "sample_size",
    "temperature",
    "solvent",
    "environment",
    "light_exposure",
    "series_resistor",
    "pubchem_cid",
    "smiles",
    "inchi_key",
    "structure_source",
    "structure_image",
    "page",
    "evidence_quote",
    "confidence",
    "needs_review",
    "review_notes",
]

CONDITION_FIELDNAMES = [
    "condition_id",
    "candidate_id",
    "molecule_row_id",
    "structure_row_id",
    "paper_id",
    "file_name",
    "doi",
    "title",
    "journal",
    "year",
    "page",
    "figure_table",
    "molecule_label",
    "standard_name",
    "configuration_or_state",
    "conductance_as_reported",
    "reported_unit",
    "conductance_G0",
    "log10_G_G0",
    "error_or_range",
    "condition_summary",
    "condition_evidence",
    "condition_binding",
    "measurement_method",
    "electrode",
    "solvent",
    "concentration",
    "bias_voltage",
    "electrode_potential",
    "temperature",
    "sample_size",
    "environment",
    "light_exposure",
    "series_resistor",
    "anchor_group",
    "evidence_quote",
    "confidence",
    "needs_review",
    "review_notes",
    "pubchem_cid",
    "smiles",
    "inchi_key",
    "structure_source",
    "structure_image",
]

STRUCTURE_FIELDNAMES = list(structures.STRUCTURE_FIELDS)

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
    "standard_name": "从论文全称、别名或 PubChem 解析得到的标准名称；无法确认时留空。",
    "configuration_or_state": "电导对应的构型/传导状态，如 GH、GL、LC、HC、H / bridge。",
    "condition_summary": "该电导值对应的实验条件摘要；不同条件的数值不会合并。",
    "condition_evidence": "支撑该行实验条件的原文片段。",
    "condition_binding": "条件与数值的绑定来源，如 same_sentence、figure_entry、paper_methods。",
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
    "standard_name": "Standardized chemical name from the paper, a verified alias, or PubChem.",
    "configuration_or_state": "Conductance state/configuration such as GH, GL, LC, HC, or H / bridge.",
    "measurement_method": "Detected method such as STM-BJ, MCBJ, EC-STMBJ, EGaIn, or CP-AFM.",
    "electrode": "Detected electrode material or platform.",
    "anchor_group": "Detected anchoring group such as thiol, amine, pyridine, or phosphonic acid.",
    "condition_summary": "One-to-one experimental-condition summary bound to this conductance value.",
    "condition_evidence": "Source sentences supporting the bound experimental conditions.",
    "condition_binding": "How conditions were bound to this value: same_sentence, figure_entry, molecule_profile, paper_methods, or inferred.",
    "concentration": "Solution concentration if detected, preserving the reported scale.",
    "bias_voltage": "Applied bias voltage if detected and tied to the measurement.",
    "electrode_potential": "Working-electrode potential relative to a stated reference electrode.",
    "environment": "Ambient, inert, electrochemical, or other measurement environment.",
    "light_exposure": "Darkness, irradiation wavelength/time, or dark-recovery condition.",
    "series_resistor": "Series resistor used by the conductance measurement circuit.",
    "pubchem_cid": "PubChem CID after successful structure resolution.",
    "smiles": "SMILES returned by PubChem after successful structure resolution.",
    "inchi_key": "InChIKey returned by PubChem after successful structure resolution.",
    "structure_source": "Source of the digital structure: pubchem, paper_name, or unresolved.",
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

CONDITION_FIELD_NOTES = {
    "configuration_or_state": "电导对应的构型或传导状态，例如 GH、GL、LC、HC、MC、H / bridge。",
    "condition_summary": "与这一条电导数值一一对应的实验条件摘要。",
    "condition_evidence": "支撑该条件绑定的原文片段。",
    "condition_binding": "条件来源优先级：same_sentence、table_row、figure_entry、molecule_profile、paper_methods、inferred。",
    "conductance_as_reported": "论文原文中的数值写法。",
    "reported_unit": "论文原文单位。",
    "conductance_G0": "换算后的 G/G0。",
    "log10_G_G0": "log10(G/G0)。",
    "concentration": "该数值对应的溶液浓度。",
    "bias_voltage": "该数值对应的偏压。",
    "electrode_potential": "该数值对应的电极电位及参比电极。",
    "solvent": "该数值对应的溶剂或气氛环境。",
    "temperature": "实验温度。",
    "sample_size": "测量 traces / junctions / measurements 数量。",
    "environment": "实验环境，如 ambient、room temperature、electrochemical。",
    "light_exposure": "黑暗、光照波长/时长或暗恢复条件。",
    "series_resistor": "测量回路中的串联电阻。",
}

STRUCTURE_FIELD_NOTES = {
    "standard_name": "由论文全称、已验证别名、PubChem 或人工覆盖得到的标准名称。",
    "configuration_or_state": "电导构型或状态。",
    "pubchem_cid": "PubChem CID。",
    "smiles": "PubChem 返回的 SMILES。",
    "inchi_key": "PubChem 返回的 InChIKey。",
    "structure_source": "结构来源：pubchem、paper_name 或 unresolved。",
    "structure_image": "本地缓存的结构 PNG 相对路径（如存在）。",
}


@dataclass
class Candidate:
    paper_id: str
    file_name: str
    candidate_id: str = ""
    doi: str = ""
    title: str = ""
    journal: str = ""
    year: str = ""
    page: int = 0
    section: str = ""
    figure_table: str = ""
    molecule_label: str = ""
    molecule_name: str = ""
    standard_name: str = ""
    configuration_or_state: str = ""
    measurement_method: str = ""
    electrode: str = ""
    anchor_group: str = ""
    condition_summary: str = ""
    condition_evidence: str = ""
    condition_binding: str = ""
    condition_id: str = ""
    molecule_row_id: str = ""
    structure_row_id: str = ""
    conductance_as_reported: str = ""
    reported_unit: str = ""
    conductance_G0: str = ""
    log10_G_G0: str = ""
    error_or_range: str = ""
    concentration: str = ""
    bias_voltage: str = ""
    electrode_potential: str = ""
    sample_size: str = ""
    temperature: str = ""
    solvent: str = ""
    environment: str = ""
    light_exposure: str = ""
    series_resistor: str = ""
    pubchem_cid: str = ""
    smiles: str = ""
    inchi_key: str = ""
    structure_source: str = ""
    structure_image: str = ""
    context_type: str = ""
    match_kind: str = ""
    evidence_quote: str = ""
    confidence: float = 0.0
    needs_review: int = 1
    reviewer: str = ""
    review_notes: str = ""

    def key(self) -> tuple[str, ...]:
        """Identity anchored to one source value, independent of bound conditions."""
        page_start = getattr(self, "_page_start", None)
        page_end = getattr(self, "_page_end", None)
        if page_start is None or page_end is None:
            location = self.evidence_quote
        else:
            location = f"{page_start}:{page_end}"
        return (
            self.paper_id,
            str(self.page),
            location,
            structures.canonical_label(self.molecule_label),
            self.conductance_as_reported,
            self.reported_unit,
            self.conductance_G0,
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
class SentenceSpan:
    """A sentence with enough source coordinates to audit its evidence."""

    text: str
    start: int
    end: int
    page: int
    pages: list[int] = field(default_factory=list)
    section: str = ""
    figure_table: str = ""


@dataclass
class FigureCaption:
    """A figure/table caption used for per-molecule condition binding."""

    figure_table: str
    text: str
    start: int
    end: int
    page: int
    pages: list[int] = field(default_factory=list)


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
    standard_name: str = ""
    configuration_or_state: str = ""
    condition_summary: str = ""
    condition_evidence: str = ""
    condition_binding: str = ""
    condition_ids: str = ""
    candidate_ids: str = ""
    structure_row_id: str = ""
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
    concentration: str = ""
    bias_voltage: str = ""
    electrode_potential: str = ""
    sample_size: str = ""
    temperature: str = ""
    solvent: str = ""
    environment: str = ""
    light_exposure: str = ""
    series_resistor: str = ""
    pubchem_cid: str = ""
    smiles: str = ""
    inchi_key: str = ""
    structure_source: str = ""
    structure_image: str = ""
    page: int = 0
    evidence_quote: str = ""
    confidence: float = 0.0
    needs_review: int = 1
    review_notes: str = ""


@dataclass
class ConditionRow:
    """One conductance value with its independently auditable experiment condition."""

    condition_id: str
    candidate_id: str
    molecule_row_id: str
    structure_row_id: str
    paper_id: str
    file_name: str
    doi: str = ""
    title: str = ""
    journal: str = ""
    year: str = ""
    page: int = 0
    figure_table: str = ""
    molecule_label: str = ""
    standard_name: str = ""
    configuration_or_state: str = ""
    conductance_as_reported: str = ""
    reported_unit: str = ""
    conductance_G0: str = ""
    log10_G_G0: str = ""
    error_or_range: str = ""
    condition_summary: str = ""
    condition_evidence: str = ""
    condition_binding: str = ""
    measurement_method: str = ""
    electrode: str = ""
    solvent: str = ""
    concentration: str = ""
    bias_voltage: str = ""
    electrode_potential: str = ""
    temperature: str = ""
    sample_size: str = ""
    environment: str = ""
    light_exposure: str = ""
    series_resistor: str = ""
    anchor_group: str = ""
    evidence_quote: str = ""
    confidence: float = 0.0
    needs_review: int = 1
    review_notes: str = ""
    pubchem_cid: str = ""
    smiles: str = ""
    inchi_key: str = ""
    structure_source: str = ""
    structure_image: str = ""


@dataclass
class CorpusExtraction:
    """Document-level outputs kept in memory for structure/name enrichment."""

    candidates: list[Candidate]
    coverage: list[dict[str, str]]
    relevance: list[PaperRelevance]
    pages_by_paper: dict[str, list[str]] = field(default_factory=dict)
    metadata_by_paper: dict[str, dict[str, str]] = field(default_factory=dict)
    name_maps: dict[str, dict[str, str]] = field(default_factory=dict)
    si_name_maps: dict[str, dict[str, str]] = field(default_factory=dict)
    si_pages_by_paper: dict[str, list[str]] = field(default_factory=dict)


@dataclass
class ExtractionResult:
    """All linked tables produced by one extraction run."""

    candidates: list[dict[str, str]]
    molecules: list[dict[str, str]]
    conditions: list[dict[str, str]]
    structures: list[dict[str, str]]
    coverage: list[dict[str, str]]
    relevance: list[dict[str, str]]


# Characters used for a leading minus sign in exponent notation: - (U+002D),
# U+2212 minus, U+2012 figure dash, U+2013 en-dash, U+2014 em-dash.
SIGN = r"[+\-−‒–—⁻]"
# Superscript characters that PDF text layers sometimes emit instead of a caret.
# They almost always sit inside an exponent such as 10⁻⁴, so we fold them down to
# their ASCII equivalents before running the number patterns. Only the sign glyphs
# are folded: turning superscript digits into plain digits would wrongly merge them
# with the base (10² would become 102).
SUPERSCRIPT_TRANSLATION = str.maketrans({"⁻": "-", "⁺": "+"})
# Optional "± error" tail that sometimes sits between a value and its unit.
ERR = r"(?:\s*(?:±|\+/-)\s*\d+(?:\.\d+)?\s*)?"
UNIT_G0 = r"(?P<unit>G0|G_0|G&#8320;|G₀)"
UNIT_CONDUCTANCE = r"(?:G0|G_0|G&#8320;|G₀|pS|nS|µS|μS|uS|mS|S)"

# A single numeric expression used by the shared-unit list parser. It matches
# scientific notation, powers of ten (including lost exponent minus such as
# "10 4"), and ordinary decimal values.
NUMBER_EXPR_RE = re.compile(
    r"(?<![A-Za-z0-9-])(?P<approx>[~≈])?\s*(?:"
    r"(?P<mantissa>\d+(?:\.\d+)?)\s*(?:[xX*×]|\\times)\s*10"
    r"(?:\s*(?:\^|\*\*)\s*|\s*)"
    r"(?P<exp1>[+\-−‒–—⁻]?\d+(?:\.\d+)?)"
    r"|10(?:"
    r"(?:\s*(?:\^|\*\*)\s*|\s*)(?P<exp2>[+\-−‒–—⁻]\d+(?:\.\d+)?)"
    r"|(?:\s+(?P<exp3>\d+(?:\.\d+)?))"
    r"|(?:\s*(?:\^|\*\*)\s*(?P<exp4>[+]?\d+(?:\.\d+)?))"
    r")"
    r"|(?P<number>\d+(?:\.\d+)?)"
    r")(?![A-Za-z0-9-])"
)
UNIT_TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9])(?P<unit>G0|G_0|G&#8320;|G₀|pS|nS|µS|μS|uS|mS|S)"
    r"(?![A-Za-z0-9])"
)
SHARED_LIST_SEPARATOR_RE = re.compile(
    r"^\s*(?:,\s*(?:and\s+)?|\s+and\s+|\s+to\s+|\s*[‒–—-]\s*)$",
    re.IGNORECASE,
)
RANGE_SEPARATOR_RE = re.compile(r"^\s*(?:to|‒|–|—|-)\s*$", re.IGNORECASE)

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
    r"(?:(?:±|\+/-)[ \t]*\d+(?:\.\d+)?[ \t]*)?"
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
    ("thiol", re.compile(r"thiol|sulfur|sulfanyl|\bSH\b", re.I)),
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
    ("ethanol", re.compile(r"\bethanol\b|\bEtOH\b", re.I)),
    ("chloroform", re.compile(r"\bchloroform\b|\bCHCl3\b", re.I)),
    ("dichloromethane", re.compile(r"\bdichloromethane\b|\bCH2Cl2\b|\bDCM\b", re.I)),
    (
        "1,2,4-trichlorobenzene",
        re.compile(r"1[,\s-]*2[,\s-]*4[-\s]*trichlorobenzene|trichlorobenzene|\bTCB\b", re.I),
    ),
    ("chlorobenzene", re.compile(r"\bchlorobenzene\b|\bPhCl\b", re.I)),
    ("mesitylene", re.compile(r"\bmesitylene\b", re.I)),
    ("hexane", re.compile(r"\bhexane\b|\bhexadecane\b", re.I)),
    ("octane", re.compile(r"\boctane\b", re.I)),
    ("propylene carbonate", re.compile(r"\bpropylene\s+carbonate\b|\bPC\b", re.I)),
    (
        "HMIPF6 ionic liquid",
        re.compile(r"\bHMI(?:PF6|PF₆)\b|HMIPF6|ionic\s+liquid", re.I),
    ),
]

CONCENTRATION_RE = re.compile(
    r"(?<![A-Za-z0-9.])"
    r"(?P<value>[+\-−]?\d+(?:\.\d+)?(?:\s*(?:[–—-]|to)\s*[+\-−]?\d+(?:\.\d+)?)?)"
    # Wiley captions sometimes split the comma between the number and unit:
    # ``C6: 1, mM, 345 mV``. Case-sensitive matching keeps ``nm`` from being
    # misread as nanomolar ``nM``.
    r"\s*,?\s*(?P<unit>mM|µM|μM|uM|nM|M)(?![A-Za-zΩΩ])",
)
VOLTAGE_RE = re.compile(
    r"(?<![A-Za-z0-9.])"
    r"(?P<first>[+\-−]?\d+(?:\.\d+)?"
    r"(?:\s*(?:to|and|[–—-])\s*[+\-−]?\d+(?:\.\d+)?)?)"
    r"\s*(?P<unit>mV|V)\b"
    r"(?P<reference>\s*(?:vs\.?|versus|relative\s+to)\s+"
    r"(?:the\s+)?(?:Ag/AgClO4|Ag/AgCl|SCE|(?:quasi[- ]?)?reference\s+electrode))?",
    re.I,
)
SERIES_RESISTOR_RE = re.compile(
    r"(?<![A-Za-z0-9.])(?P<value>\d+(?:\.\d+)?)\s*"
    r"(?P<unit>GΩ|MΩ|kΩ|Ω|gigaohm|megaohm|kiloohm|ohms?)\b",
    re.I,
)
STATE_PATTERNS = [
    re.compile(
        r"\b(?:high|medium|low)(?:-conductance)?\s+(?:state|configuration|profile|plateau)?"
        r"\s*(?:\(|\[|labelled|labeled|assigned|is|:)?\s*['\"“”‘’]?"
        r"(?P<state>GH|GL|HC|LC|MC|H|M|L)\b",
        re.I,
    ),
    re.compile(
        r"\b(?P<state>GH|GL|HC|LC|MC)\b",
        re.I,
    ),
    re.compile(
        r"\b(?:state|configuration|profile|plateau)\s*"
        r"(?:labelled|labeled|assigned|is|of|at|:)?\s*['\"“”‘’]?"
        r"(?P<state>[A-Za-z]{1,3}\d?|[1-9])['\"“”‘’]?\b"
    ),
]
ELECTROCHEMICAL_RE = re.compile(
    r"electrochem|electrode\s+potential|gated|gating|versus\s+(?:Ag/AgCl|SCE)|"
    r"relative\s+to\s+(?:Ag/AgCl|SCE)|reference\s+electrode|quasi[-\s]?reference|"
    r"working\s+electrode|bipotentiostat|\bEC[\s-]?STM|EC[\s-]?TB",
    re.I,
)
BIAS_CUE_RE = re.compile(
    r"\b(?:bias(?:\s+voltage)?|"
    r"(?:applied|sample|source|drain|gate)\s+(?:voltage\s+)?bias|"
    r"applied\s+voltage(?:\s+bias)?|voltage\s+bias|"
    r"V\s*_?\s*BIAS|VBIAS)\b|"
    r"\bbetween\s+(?:the\s+)?(?:two\s+)?(?:working\s+)?electrodes?\b",
    re.I,
)
POTENTIAL_CUE_RE = re.compile(
    r"(?:electrode|sample|gate|gating|working)\s+potential|"
    r"\bV\s*_?\s*(?:g|gate|sample)\b|\bgating\s+voltage\b|"
    r"\bgate\s+voltage\b|\bpotential\s+of\s+the\s+(?:sample|working\s+electrode)\b",
    re.I,
)
ELECTRODE_POTENTIAL_CUE_RE = re.compile(
    r"(?:electrode\s+potentials?|gating\s+potential|potential\s+(?:of\s+[^,.;]+?\s+)?"
    r"(?:relative\s+to|versus|vs\.?)\s*(?:the\s+)?(?:\w+\s+)?(?:quasi[-\s]?)?reference|"
    r"relative\s+to\s+(?:Ag/AgCl|SCE)|versus\s+(?:Ag/AgCl|SCE))",
    re.I,
)
LIGHT_PATTERNS = [
    (
        "dark recovery, 24 h",
        re.compile(
            r"(?:dark\s+recovery|recovery\s+in\s+the\s+dark)[^.;,]{0,45}?"
            r"(?:24\s*(?:h|hours?))?|after\s+(?:24\s*h(?:ours?)?\s+)?recovery\s+in\s+the\s+dark",
            re.I,
        ),
    ),
    (
        None,
        re.compile(
            r"\b(?P<wavelength>\d{3}\s*nm)\s+(?:light\s+)?irradiation"
            r"(?:[^.;]{0,30}?\bfor\s+(?P<duration>\d+(?:\.\d+)?\s*"
            r"(?:s|sec(?:onds?)?|min|minutes?)))?",
            re.I,
        ),
    ),
    (
        None,
        re.compile(
            r"(?:\bafter\s+)?(?P<duration>\d+(?:\.\d+)?\s*"
            r"(?:s|sec(?:onds?)?|min|minutes?))\s+of\s+"
            r"(?P<wavelength>\d{3}\s*nm\s+)?(?:UV\s+)?irradiation",
            re.I,
        ),
    ),
    (
        None,
        re.compile(
            r"\bUV(?:\s+light)?(?:[^.;]{0,35}?)(?P<wavelength>\d{3}\s*nm)"
            r"[^.;]{0,35}?(?P<duration>\d+(?:\.\d+)?\s*(?:s|sec(?:onds?)?|min|minutes?))?",
            re.I,
        ),
    ),
    (
        None,
        re.compile(
            r"(?:light\s+)?irradiation[^.;]{0,35}?(?P<wavelength>\d{3}\s*nm)?"
            r"[^.;]{0,35}?(?P<duration>\d+(?:\.\d+)?\s*(?:s|sec(?:onds?)?|min|minutes?))?",
            re.I,
        ),
    ),
    ("dark", re.compile(r"\bin\s+the\s+dark\b|\bdark\b|\b0\s*s\b", re.I)),
]
ENVIRONMENT_PATTERNS = [
    ("ambient", re.compile(r"\bambient(?:\s+conditions?)?\b|\bin\s+air\b", re.I)),
    ("inert atmosphere", re.compile(r"\binert\s+(?:atmosphere|conditions?)\b|\bglovebox\b", re.I)),
    ("N2 atmosphere", re.compile(r"\b(?:under\s+)?(?:N2|nitrogen)\s+(?:atmosphere|flow|environment)\b", re.I)),
    ("Ar atmosphere", re.compile(r"\b(?:under\s+)?(?:Ar|argon)\s+(?:atmosphere|flow|environment)\b", re.I)),
    ("vacuum", re.compile(r"\b(?:in\s+)?(?:high\s+)?vacuum\b", re.I)),
    ("electrochemical", re.compile(r"\belectrochemical(?:\s+(?:environment|cell|measurements?))?\b", re.I)),
    ("solution", re.compile(r"\bin\s+(?:solution|electrolyte)\b", re.I)),
]
TEMPERATURE_RE = re.compile(
    r"\b(?:\d+(?:\.\d+)?\s*(?:°\s*C|degrees?\s+C|Celsius|K)\b|"
    r"room\s+temperature\b|cryogenic\s+temperature\b)",
    re.I,
)
SAMPLE_SIZE_RE = re.compile(
    r"\b(?:\d[\d,]*\s+(?:junctions|traces|curves|devices|measurements|samples)|"
    r"(?:n|N)\s*=\s*\d[\d,]*)\b",
    re.I,
)
STATE_MENTION_RE = re.compile(
    r"(?<![A-Za-z0-9])(?P<state>GH|GL|HC|LC|MC|H|L|M)(?![A-Za-z0-9ΩΩ])"
)
NAMED_STATE_RE = re.compile(
    r"\b(?:high|medium|low)(?:-conductance)?\s+(?:state|configuration|profile|plateau)"
    r"\s*(?:\(|\[|labelled|labeled|assigned|is|:)?\s*['\"“”‘’]?"
    r"(?P<state>GH|GL|HC|LC|MC|H|M|L)\b",
    re.I,
)
CONDUCTANCE_TOKEN_RE = re.compile(
    r"(?:G0|G_0|G&#8320;|G₀|pS|nS|µS|μS|uS|mS|S)\b",
    re.I,
)
CONDITION_VALUE_FIELDS = (
    "concentration",
    "solvent",
    "bias_voltage",
    "electrode_potential",
    "temperature",
    "environment",
    "light_exposure",
    "measurement_method",
    "electrode",
    "sample_size",
    "series_resistor",
    "anchor_group",
)
CONDITION_SIGNATURE_FIELDS = (
    "concentration",
    "solvent",
    "bias_voltage",
    "electrode_potential",
    "temperature",
    "environment",
    "light_exposure",
    "measurement_method",
    "electrode",
    "sample_size",
    "series_resistor",
    "anchor_group",
)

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
    "tcb",
    "dcm",
    "thf",
    "dmso",
    "dmf",
    "mecn",
    "hmipf6",
    "dqi",
    "peia",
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
    # PDF text layers occasionally contain C0 control bytes (STX/ETX/etc.).
    # They are illegal in XML/XLSX and also create invisible token boundaries.
    value = "".join(
        ch if ch in "\t\n\r" or ord(ch) >= 0x20 else " "
        for ch in value
    )
    value = value.replace("\u200b", "").replace("\ufeff", "").replace("\u00ad", "")
    # Wiley/JACS PDFs use several dash glyphs for negative exponents and the
    # private-use multiplication glyph U+F0B4 for the multiplication sign.
    for dash in ("\u2212", "\u2012", "\u2013", "\u2014"):
        value = value.replace(dash, "-")
    value = value.replace("\uf0b4", "×")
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


def _strip_manuscript_line_numbers(page_text: str) -> str:
    """Remove independent line numbers from accepted-manuscript PDFs.

    Some arXiv/accepted versions place the line number in a narrow column, so
    pdftotext emits a standalone number and blank lines between every text
    line. We detect a consecutive increasing sequence of line numbers rather
    than trusting a fixed "numbered / non-empty" ratio: on JACS accepted
    manuscripts nearly half of the lines are numbers (the other half are the
    text lines themselves), so the old 0.55 threshold silently kept them.

    Ordinary footer page numbers and compound tables do not form a long,
    monotonically increasing sequence, so they remain untouched.
    """
    lines = page_text.splitlines()
    nonempty = [line for line in lines if line.strip()]
    if len(nonempty) < 8:
        return page_text

    def has_consecutive_run(numbers: list[int]) -> bool:
        if len(numbers) < 6:
            return False
        runs = 1
        best = 1
        for previous, current in zip(numbers, numbers[1:]):
            # A missing line number occasionally occurs at an equation or
            # page artifact; allow a small jump so the run is not broken.
            if 0 < current - previous <= 3:
                runs += 1
                best = max(best, runs)
            elif current <= previous:
                runs = 1
        return best >= 6

    standalone_numbers: list[int] = []
    prefixed_numbers: list[int] = []
    standalone_count = 0
    prefixed_count = 0
    for line in nonempty:
        stripped = line.strip()
        if re.fullmatch(r"\d{1,4}", stripped):
            standalone_count += 1
            standalone_numbers.append(int(stripped))
            continue
        prefixed = re.match(r"^\s*(\d{1,4})\s+\S", line)
        if prefixed and not re.match(r"^\s*\d{1,4}[A-Za-z]\s", line):
            prefixed_count += 1
            prefixed_numbers.append(int(prefixed.group(1)))

    standalone_mode = (
        standalone_count >= 6
        and standalone_count / len(nonempty) >= 0.35
        and has_consecutive_run(standalone_numbers)
    )
    prefixed_mode = (
        prefixed_count >= 6
        and prefixed_count / len(nonempty) >= 0.35
        and has_consecutive_run(prefixed_numbers)
    )
    if not standalone_mode and not prefixed_mode:
        return page_text

    content: list[str] = []
    for line in lines:
        stripped = line.strip()
        if not stripped:
            # Keep paragraph breaks so captions and experimental sections stay
            # separable after line numbers are removed.
            if content and content[-1] != "":
                content.append("")
            continue
        if standalone_mode and re.fullmatch(r"\d{1,4}", stripped):
            continue
        if prefixed_mode:
            stripped = re.sub(r"^\d{1,4}\s+", "", stripped)
        content.append(stripped)
    while content and content[-1] == "":
        content.pop()
    return "\n".join(content)


def extract_pdf_pages(pdf_path: Path) -> list[str]:
    pdftotext = find_pdftotext()
    if pdftotext:
        result = subprocess.run(
            [pdftotext, "-enc", "UTF-8", str(pdf_path), "-"],
            check=False,
            capture_output=True,
            text=True,
        )
        if result.returncode == 0 and result.stdout.strip():
            raw_pages = result.stdout.split("\f")
            pages: list[str] = []
            for raw_page in raw_pages:
                page = clean_text(raw_page)
                if not page:
                    continue
                page = _strip_manuscript_line_numbers(page)
                cleaned = clean_text(page)
                if cleaned:
                    pages.append(cleaned)
            return pages

    try:
        from pypdf import PdfReader  # type: ignore
    except Exception as exc:  # pragma: no cover - depends on local environment
        raise RuntimeError(
            "No usable PDF text extractor. Install Poppler or pypdf, then rerun. "
            "On macOS: brew install poppler"
        ) from exc

    reader = PdfReader(str(pdf_path))  # type: ignore
    pages = [
        clean_text(_strip_manuscript_line_numbers(clean_text(page.extract_text() or "")))
        for page in reader.pages
    ]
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
    if _is_false_molecule_label(value):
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


_FALSE_LABEL_KEYS = {
    "1b", "1d", "2d", "3d", "4d", "5d", "5c",
    "i-v", "iv", "h/l", "hc/lc", "h/c", "l/h",
    "stm-bj", "mcbj", "dft-optimized", "si", "s1", "s2", "s3", "s4",
    "b3lyp-d3", "m06-2x", "pbe0", "dft-d3",
    "autip", "aubead", "ag/agcl", "au-au", "hc", "lc",
    "n-au", "au-n", "s-au", "au-s", "g0", "g_0", "g₀",
    "ch2", "sers", "2sbf6", "c-au", "dna43,44,48", "10^-3g0",
    "dqi", "peia",
}
_FALSE_LABEL_RE = re.compile(
    r"^(?:dna\d+(?:[,−-]\d+)*$|s\d{1,2}$|"
    r"(?:[+\-−]?\d+(?:\.\d+)?\s*)?(?:[xX*×]\s*10\s*)?10(?:\^)?[+\-−]?\d+(?:\.\d+)?"
    r"(?:g0|g_0|g₀|ps|ns|µs|μs|us|ms|s)?$|"
    r"\d+\s*(?:g0|g_0|g₀|pS|nS|µS|μS|uS|mS|S|mV|V|MΩ|kΩ|Ω|mM|µM|μM|nM|M|nm)$)",
    re.IGNORECASE,
)
_FALSE_LABEL_RE_PATTERNS = (
    re.compile(r"^(?:au\s*[-‑]?\s*(?:tip|bead)|ag\s*/\s*agcl)$", re.IGNORECASE),
    re.compile(r"^(?:n|s)\s*[-‑]\s*au$", re.IGNORECASE),
    re.compile(r"^(?:figure|fig\.?|table|scheme)\s*S?\d+[a-z]?$", re.IGNORECASE),
    re.compile(r"^(?:b3lyp[- ]?d3|m06[- ]?2x|pbe0|dft[- ]?d3)$", re.IGNORECASE),
)


def _is_false_molecule_label(value: str) -> bool:
    key = re.sub(r"\s+", "", clean_text(value))
    for dash in ("‐", "‑", "‒", "–", "—", "−"):
        key = key.replace(dash, "-")
    key = key.casefold()
    if key in _FALSE_LABEL_KEYS:
        return True
    if _FALSE_LABEL_RE.fullmatch(key):
        return True
    if any(pattern.fullmatch(str(value).strip()) for pattern in _FALSE_LABEL_RE_PATTERNS):
        return True
    if "/" in key and all(part in {"h", "l", "hc", "lc", "gh", "gl", "m"} for part in key.split("/")):
        return True
    if key.startswith("figure") or key.startswith("fig"):
        return True
    return False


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


def summarize_molecules(
    candidates: Iterable[Candidate],
    name_maps: dict[str, dict[str, str]] | None = None,
) -> list[MoleculeRow]:
    """把候选行按“论文 + 标准化分子标号”聚合成每个分子一条代表电导值。"""
    maps = name_maps or {}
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
        if not candidate.candidate_id:
            candidate.candidate_id = stable_candidate_id(candidate)
        key = (candidate.paper_id, structures.canonical_label(candidate.molecule_label))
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
        candidate_ids = _unique_ids(
            item.candidate_id or stable_candidate_id(item) for item in items
        )
        condition_ids = _unique_ids(
            item.condition_id for item in items if item.condition_id
        )
        label = structures.display_label(best.molecule_label) if best.molecule_label else ""
        paper_name_map = maps.get(best.paper_id, {})
        standard_name = best.standard_name or structures.resolve_standard_name(
            label,
            paper_name_map,
            best.molecule_name,
        )
        molecule_name = best.molecule_name or standard_name
        molecule_row_id = f"{best.paper_id}#{seq}"
        for item in items:
            item.molecule_row_id = molecule_row_id
        rows.append(
            MoleculeRow(
                paper_id=best.paper_id,
                file_name=best.file_name,
                row_id=molecule_row_id,
                doi=best.doi,
                title=best.title,
                journal=best.journal,
                year=best.year,
                molecule_label=label,
                molecule_name=molecule_name,
                standard_name=standard_name,
                configuration_or_state=best.configuration_or_state,
                condition_summary=best.condition_summary,
                condition_evidence=best.condition_evidence,
                condition_binding=best.condition_binding,
                condition_ids="; ".join(condition_ids),
                candidate_ids="; ".join(candidate_ids),
                structure_row_id=best.structure_row_id,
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
                concentration=best.concentration,
                bias_voltage=best.bias_voltage,
                electrode_potential=best.electrode_potential,
                sample_size=best.sample_size,
                temperature=best.temperature,
                solvent=best.solvent,
                environment=best.environment,
                light_exposure=best.light_exposure,
                series_resistor=best.series_resistor,
                pubchem_cid=best.pubchem_cid,
                smiles=best.smiles,
                inchi_key=best.inchi_key,
                structure_source=best.structure_source,
                structure_image=best.structure_image,
                page=best.page,
                evidence_quote=best.evidence_quote,
                confidence=best.confidence,
                needs_review=needs_review,
                review_notes="；".join(notes),
            )
        )
    return rows


def _unique_ids(values: Iterable[object]) -> list[str]:
    result: list[str] = []
    for value in values:
        text = str(value or "").strip()
        if text and text not in result:
            result.append(text)
    return result


def build_condition_id(candidate: Candidate) -> str:
    """Return a stable condition ID tied to exactly one candidate value."""
    candidate_id = str(candidate.candidate_id or "").strip()
    if not candidate_id:
        candidate_id = stable_candidate_id(candidate)
        candidate.candidate_id = candidate_id
    return f"cond-{candidate_id}"


def _has_valid_conductance(candidate: Candidate) -> bool:
    if not candidate.conductance_G0:
        return False
    try:
        return float(candidate.conductance_G0) > 0
    except (TypeError, ValueError):
        return False


def build_condition_rows(
    candidates: Iterable[Candidate],
    molecules: Iterable[MoleculeRow] | None = None,
) -> list[ConditionRow]:
    """Build one independently linked condition row for every valid value.

    The function also backfills ``molecule_row_id`` and ``condition_id`` on
    candidates and refreshes ``condition_ids`` on the supplied molecule rows.
    """
    molecule_list = list(molecules or [])
    by_candidate_id: dict[str, str] = {}
    by_molecule_key: dict[tuple[str, str], str] = {}
    for molecule in molecule_list:
        if molecule.row_id:
            by_molecule_key[
                (molecule.paper_id, structures.canonical_label(molecule.molecule_label))
            ] = molecule.row_id
        for candidate_id in str(molecule.candidate_ids or "").split(";"):
            candidate_id = candidate_id.strip()
            if candidate_id and molecule.row_id:
                by_candidate_id[candidate_id] = molecule.row_id

    rows: list[ConditionRow] = []
    seen_condition_ids: set[str] = set()
    condition_ids_by_molecule: dict[str, list[str]] = {}
    for candidate in candidates:
        if not _has_valid_conductance(candidate):
            continue
        if not candidate.candidate_id:
            candidate.candidate_id = stable_candidate_id(candidate)
        candidate.molecule_row_id = (
            candidate.molecule_row_id
            or by_candidate_id.get(candidate.candidate_id, "")
            or by_molecule_key.get(
                (
                    candidate.paper_id,
                    structures.canonical_label(candidate.molecule_label),
                ),
                "",
            )
        )
        candidate.condition_id = build_condition_id(candidate)
        if candidate.condition_id in seen_condition_ids:
            continue
        seen_condition_ids.add(candidate.condition_id)
        if candidate.molecule_row_id:
            condition_ids_by_molecule.setdefault(
                candidate.molecule_row_id, []
            ).append(candidate.condition_id)
        rows.append(
            ConditionRow(
                condition_id=candidate.condition_id,
                candidate_id=candidate.candidate_id,
                molecule_row_id=candidate.molecule_row_id,
                structure_row_id=candidate.structure_row_id,
                paper_id=candidate.paper_id,
                file_name=candidate.file_name,
                doi=candidate.doi,
                title=candidate.title,
                journal=candidate.journal,
                year=candidate.year,
                page=candidate.page,
                figure_table=candidate.figure_table,
                molecule_label=candidate.molecule_label,
                standard_name=candidate.standard_name,
                configuration_or_state=candidate.configuration_or_state,
                conductance_as_reported=candidate.conductance_as_reported,
                reported_unit=candidate.reported_unit,
                conductance_G0=candidate.conductance_G0,
                log10_G_G0=candidate.log10_G_G0,
                error_or_range=candidate.error_or_range,
                condition_summary=candidate.condition_summary,
                condition_evidence=candidate.condition_evidence,
                condition_binding=candidate.condition_binding,
                measurement_method=candidate.measurement_method,
                electrode=candidate.electrode,
                solvent=candidate.solvent,
                concentration=candidate.concentration,
                bias_voltage=candidate.bias_voltage,
                electrode_potential=candidate.electrode_potential,
                temperature=candidate.temperature,
                sample_size=candidate.sample_size,
                environment=candidate.environment,
                light_exposure=candidate.light_exposure,
                series_resistor=candidate.series_resistor,
                anchor_group=candidate.anchor_group,
                evidence_quote=candidate.evidence_quote,
                confidence=candidate.confidence,
                needs_review=candidate.needs_review,
                review_notes=candidate.review_notes,
                pubchem_cid=candidate.pubchem_cid,
                smiles=candidate.smiles,
                inchi_key=candidate.inchi_key,
                structure_source=candidate.structure_source,
                structure_image=candidate.structure_image,
            )
        )

    for molecule in molecule_list:
        molecule.condition_ids = "; ".join(
            _unique_ids(condition_ids_by_molecule.get(molecule.row_id, []))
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


def prepare_extraction_pages(pages: Iterable[str]) -> list[str]:
    """Clean manuscript artifacts that interfere with sentence/value binding.

    The returned pages keep the original page count so page numbers remain
    auditable. Only decorative text-layer artifacts are removed.
    """
    prepared: list[str] = []
    for raw in pages:
        text = clean_text(str(raw or ""))
        text = re.sub(r"(?im)^\s*ARTICLE\s+IN\s+PRESS\s*$", "", text)
        text = re.sub(r"(?im)^\s*>\s*SI\s*<\s*$", "", text)
        # Remove vertical margin glyphs. They are short single-letter lines and
        # only removed when a page contains enough of them to be a real column.
        lines = text.splitlines()
        short_upper = [line for line in lines if re.fullmatch(r"[A-Z]{1,2}", line.strip())]
        if len(short_upper) >= 5:
            lines = [line for line in lines if not re.fullmatch(r"[A-Z]{1,2}", line.strip())]
            text = "\n".join(lines)
        # Hyphenated compounds split by PDF line wrapping: HTB-\n\n2Py.
        text = re.sub(r"-\s*\n+\s*(?=[A-Za-z0-9])", "-", text)
        # Figure-axis fragments that occasionally leak as their own line.
        text = re.sub(
            r"(?m)^\s*(?:10\s*)?[-+]?\d+(?:\s*/\s*[-+]?\d+){2,}\s*$",
            "",
            text,
        )
        text = re.sub(r"(?m)^\s*HTB\s*-\s*\n\s*2Py\s*$", "HTB-2Py", text)
        text = re.sub(r"\bHTB-\s+2Py\b", "HTB-2Py", text)
        text = re.sub(r"\b(2,[45])-?\s*TP-\s*(SAc|SMe)\b", r"\1-TP-\2", text)
        text = re.sub(r"\b2,([45])TP-", r"2,\1-TP-", text)
        text = re.sub(r"[ \t]+", " ", text)
        prepared.append(text.strip())
    return prepared


_SENTENCE_END_RE = re.compile(r"(?<=[.!?])\s+|\n{2,}")
_CAPTION_MARKER_END_RE = re.compile(
    r"(?:\bFigure|\bFig\.?|\bTable|\bScheme)\s+S?\d+[A-Za-z]?\.?$",
    re.IGNORECASE,
)
_SENTENCE_ABBREVIATION_END_RE = re.compile(
    r"\b(?:Fig|Eq|Ref|No|vs|al|e\.g|i\.e)\.$",
    re.IGNORECASE,
)


def split_sentences(text: str) -> list[tuple[str, int, int]]:
    """Split text into (sentence, start, end) spans with absolute offsets."""
    result: list[tuple[str, int, int]] = []
    segment_start = 0

    def append_segment(start: int, end: int) -> None:
        piece = text[start:end]
        stripped = piece.strip()
        if not stripped:
            return
        lead = len(piece) - len(piece.lstrip())
        result.append((stripped, start + lead, start + lead + len(stripped)))

    for boundary in _SENTENCE_END_RE.finditer(text):
        prefix = text[segment_start:boundary.start()].rstrip()
        # Keep "Figure 2. ..." and common abbreviations in the same sentence.
        if _CAPTION_MARKER_END_RE.search(prefix) or _SENTENCE_ABBREVIATION_END_RE.search(prefix):
            continue
        append_segment(segment_start, boundary.start())
        segment_start = boundary.end()
    append_segment(segment_start, len(text))
    return result


def build_sentence_index(pages: list[str]) -> tuple[str, list[int], list[dict[str, object]]]:
    full_text, offsets = page_offsets(pages)
    sentences: list[dict[str, object]] = []
    for page_index, page_text in enumerate(pages):
        base = offsets[page_index]
        page_sentences = split_sentences(page_text)
        for index, (text, start, end) in enumerate(page_sentences):
            sentences.append(
                {
                    "text": text,
                    "page": page_index + 1,
                    "page_index": page_index,
                    "page_start": start,
                    "page_end": end,
                    "abs_start": base + start,
                    "abs_end": base + end,
                    "index": len(sentences),
                }
            )
    return full_text, offsets, sentences


def _sentence_at(
    sentences: list[dict[str, object]],
    absolute_pos: int,
) -> dict[str, object] | None:
    if not sentences:
        return None
    lo, hi = 0, len(sentences) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        item = sentences[mid]
        if int(item["abs_start"]) <= absolute_pos <= int(item["abs_end"]):
            return item
        if absolute_pos < int(item["abs_start"]):
            hi = mid - 1
        else:
            lo = mid + 1
    # Position may fall in a separator between sentences; use the nearest span.
    return min(
        sentences,
        key=lambda item: min(
            abs(absolute_pos - int(item["abs_start"])),
            abs(absolute_pos - int(item["abs_end"])),
        ),
    )


def _sentence_window(
    sentences: list[dict[str, object]],
    index: int,
    before: int = 1,
    after: int = 1,
) -> str:
    start = max(0, index - before)
    stop = min(len(sentences), index + after + 1)
    return " ".join(str(sentences[i]["text"]) for i in range(start, stop))


def _expression_value(match: re.Match[str]) -> float | None:
    if match.group("mantissa") is not None and match.group("exp1") is not None:
        mantissa = float(match.group("mantissa"))
        exponent = to_float(match.group("exp1"))
        value = mantissa * (10 ** exponent)
        literal = match.group(0)
        if value > 1.0 and exponent > 0 and re.search(r"10\s", literal):
            value = mantissa * (10 ** (-exponent))
        return value
    for group in ("exp2", "exp3", "exp4"):
        exponent_text = match.group(group)
        if exponent_text is not None:
            exponent = to_float(exponent_text)
            value = 10 ** exponent
            literal = match.group(0)
            if value > 1.0 and exponent > 0 and re.search(r"10\s", literal):
                value = 10 ** (-exponent)
            return value
    if match.group("number") is not None:
        return float(match.group("number"))
    return None


def find_shared_unit_lists(page_text: str) -> list[dict[str, object]]:
    """Find ``a, b, and c G0`` style lists and split them value-by-value."""
    found: list[dict[str, object]] = []
    for unit_match in UNIT_TOKEN_RE.finditer(page_text):
        unit = unit_match.group("unit")
        unit_start = unit_match.start()
        tail_start = max(0, unit_start - 280)
        prefix = page_text[tail_start:unit_start]
        expressions = list(NUMBER_EXPR_RE.finditer(prefix))
        if len(expressions) < 2:
            continue
        # The final number must be directly adjacent to the shared unit.
        last = expressions[-1]
        gap_to_unit = prefix[last.end() :].strip()
        if gap_to_unit and not re.fullmatch(r"[,;:]?", gap_to_unit):
            continue
        selected = [last]
        cursor_start = last.start()
        for previous in reversed(expressions[:-1]):
            gap = prefix[previous.end() : cursor_start]
            if not SHARED_LIST_SEPARATOR_RE.match(gap):
                break
            selected.append(previous)
            cursor_start = previous.start()
        selected.reverse()
        if len(selected) < 2:
            continue
        # Require a clause boundary or a connector before the first item; this
        # prevents picking up unrelated numbers such as Figure 1, 2, and 3 G0.
        before_first = prefix[max(0, selected[0].start() - 40) : selected[0].start()]
        if not before_first.strip() or re.search(r"\b(?:Figure|Fig\.|Table|Scheme)\s*$", before_first):
            continue
        for expression in selected:
            value = _expression_value(expression)
            if value is None or value <= 0:
                continue
            start = tail_start + expression.start()
            end = tail_start + expression.end()
            error = ""
            error_match = re.match(
                r"\s*(?:±|\+/-)\s*\d+(?:\.\d+)?",
                page_text[end:end + 24],
            )
            if error_match:
                error = clean_text(error_match.group(0))
                end += error_match.end()
            found.append(
                {
                    "start": start,
                    "end": end,
                    "raw": clean_text(page_text[start:end]),
                    "unit": unit,
                    "value": value,
                    "error": error,
                    "list_start": tail_start + selected[0].start(),
                    "list_end": unit_match.end(),
                }
            )
    return found


_INEQUALITY_BEFORE_RE = re.compile(
    r"(?:<|>|≤|≥|\b(?:less|smaller|lower|greater|larger|higher)\s+than|"
    r"\b(?:at\s+most|at\s+least|below|above|no\s+more\s+than|"
    r"exceeding|up\s+to)\b)\s*$",
    re.IGNORECASE,
)
_RANGE_LEAD_RE = re.compile(
    r"\b(?:between|from|ranging\s+from|ranges?\s+from|range\s+of|within\s+range\s+of|"
    r"spanning|over\s+the\s+range)\s*$",
    re.IGNORECASE,
)
_RANGE_CONNECT_RE = re.compile(
    r"^\s*(?:and|to|~|≈|–|—|-)\s*(?:~|≈)?\s*(?:\d|10)",
    re.IGNORECASE,
)
_APPROX_PREFIX_RE = re.compile(
    r"(?:~|≈|approximately|about|around|circa|roughly|nearly)\s*$",
    re.IGNORECASE,
)
_AXIS_CONTEXT_RE = re.compile(
    r"Vb\s*/\s*Vg|Vg\s*/\s*Vb|versus\s+V[bg]\b|"
    r"(?:axis|axes|ordinate|abscissa)\b|"
    r"conductance\s*\(\s*G0\s*\)\s*$",
    re.IGNORECASE,
)
_THEORY_RE = re.compile(
    r"calculated|computed|simulated|simulation|theoretical|DFT|"
    r"transmission\s+(?:coefficient|function|spectrum)|T\s*\(\s*E",
    re.IGNORECASE,
)
_EXPERIMENT_RE = re.compile(
    r"measured|measurement|experimental|experimentally|observed|"
    r"conductance\s+(?:peak|histogram|plateau)|histogram|extracted\s+from",
    re.IGNORECASE,
)


def _is_generic_or_range_match(
    page_text: str,
    start: int,
    end: int,
    raw: str,
    value: float | None,
    permissive: bool = False,
) -> bool:
    before = page_text[max(0, start - 55) : start]
    after = page_text[end : end + 55]
    if _INEQUALITY_BEFORE_RE.search(before[-30:]):
        return True
    if _RANGE_LEAD_RE.search(before[-35:]):
        # "from 10-4 G0 to ..." is a range when the connector follows.
        if _RANGE_CONNECT_RE.match(after) or permissive:
            return True
    if re.search(r"\b(?:between|ranging|range|from)\b[^.;]{0,35}$", before, re.I):
        if _RANGE_CONNECT_RE.match(after):
            return True
        if re.search(r"(?:and|to|~|≈)\s*$", before, re.I):
            return True
    # The second value in "between A and B G0": look back for the connector.
    if re.search(r"\b(?:between|range|ranging)\b[^.;]{0,45}(?:and|to|~|≈)\s*$", before, re.I):
        return True
    local_sentence = _local_sentence_text(page_text, start, end)
    if _AXIS_CONTEXT_RE.search(local_sentence) and not re.search(
        r"molecule|compound|junction|state|peak|plateau", local_sentence, re.I
    ):
        return True
    if _AXIS_CONTEXT_RE.search(before[-40:] + after[:40]):
        return True
    # A power of ten with an integer exponent introduced by "approximately" is
    # a qualitative order-of-magnitude statement, not a measured value.
    if value and value > 0 and _APPROX_PREFIX_RE.search(before[-20:]):
        log_value = math.log10(value)
        if abs(log_value - round(log_value)) < 0.02 and re.search(r"10", raw):
            return True
    # Ranges written as "0.0001 ~ 0.1 G0" or "10-4 and 10-5 G0".
    if re.search(r"\b(?:range|ranging|between)\b[^.;]{0,55}$", before, re.I) and re.search(
        r"[~≈]|and\s+\d|to\s+\d", before + after
    ):
        return True
    if re.search(r"\d(?:\.\d+)?\s*[~≈]\s*$", before[-20:]):
        return True
    if re.search(r"^\s*[~≈]\s*\d", after) and re.search(r"\b(?:range|ranging|between)\b", before, re.I):
        return True
    if _THEORY_RE.search(local_sentence) and not _EXPERIMENT_RE.search(local_sentence):
        return True
    return False


def _local_sentence_text(page_text: str, start: int, end: int) -> str:
    left_candidates = [page_text.rfind(mark, 0, start) for mark in (". ", ".\n", "? ", "!\n", "\n\n")]
    left = max(left_candidates)
    left = left + 1 if left >= 0 else 0
    right_candidates = [
        pos
        for pos in (
            page_text.find(". ", end),
            page_text.find(".\n", end),
            page_text.find("? ", end),
            page_text.find("!\n", end),
            page_text.find("\n\n", end),
        )
        if pos >= 0
    ]
    right = min(right_candidates) + 1 if right_candidates else len(page_text)
    return clean_text(page_text[left:right])


_LOCAL_LABEL_PATTERNS = [
    re.compile(
        r"\b(?:compound|molecule|derivative|complex|dye|oligomer|monomer|SAM|staffane)\s+"
        r"(\[?\d+\]?[A-Za-z0-9]*(?:-[A-Za-z0-9]+)*|[A-Za-z][A-Za-z0-9,+\-]{1,24})",
        re.IGNORECASE,
    ),
    re.compile(
        r"(?<![A-Za-z0-9-])(\[?\d+\]?[A-Za-z0-9]*(?:-[A-Za-z0-9]+)+|"
        r"[A-Za-z0-9]+(?:[,-][A-Za-z0-9]+)+)(?![A-Za-z0-9-])"
    ),
    re.compile(
        r"(?<![A-Za-z0-9-])(?:[A-Za-z0-9]*[A-Z][A-Za-z0-9]*\d[A-Za-z0-9]*|"
        r"[A-Za-z0-9]*\d[A-Za-z0-9]*[A-Z][A-Za-z0-9]*)(?![A-Za-z0-9-])"
    ),
    re.compile(r"(?<![A-Za-z0-9-])([A-Z][A-Z0-9+•]{2,})(?![A-Za-z0-9-])"),
    re.compile(r"(\[\d+\]staffane)\b", re.IGNORECASE),
    # Caption enumerations such as "1: 1 mM, ...; C6: 1 mM, ...".
    re.compile(
        r"(?:^|[;.]\s+)([A-Za-z]{0,4}-?\d{1,2}[A-Za-z]?)\s*:",
    ),
]


def _valid_local_label(value: str, explicit_cue: bool = False) -> bool:
    text = clean_text(value).strip(" ,;:()[]")
    key = re.sub(r"\s+", "", text).casefold()
    if not text or len(text) > 32:
        return False
    if _is_false_molecule_label(text):
        return False
    if key in MOLECULE_STOPWORDS or key in TECH_STOPWORDS:
        return False
    if re.search(r"±|\+/-", text):
        return False
    if re.fullmatch(
        r"[+\-]?\d+(?:\.\d+)?\s*(?:mM|µM|μM|uM|nM|M|mV|V|GΩ|MΩ|kΩ|Ω|nm|pS|nS|µS|μS|uS|mS|S)",
        text,
        re.IGNORECASE,
    ):
        return False
    if key in {
        "g0", "g_0", "g₀", "hc", "lc", "mc", "gh", "gl", "h", "l", "m",
        "mm", "um", "nm", "mv", "kv", "stm", "mcbj", "ec", "si",
    }:
        return False
    if key.endswith("staffane"):
        return True
    if key.isdigit():
        return explicit_cue and len(key) <= 2
    if not re.search(r"[A-Za-z]", text):
        return False
    # A hyphenated expression without an uppercase letter/digit is ordinary
    # prose (well-defined, single-molecule); do not turn it into a label.
    if "-" in text and not re.search(r"[A-Z]", text) and not any(ch.isdigit() for ch in text):
        return False
    if any(ch.isdigit() for ch in text):
        return explicit_cue or bool(re.search(r"[A-Z]", text))
    return text.isupper() or bool(re.search(r"[A-Z].*[A-Z]", text) and len(text) >= 3)


def _label_mentions_in_text(text: str) -> list[dict[str, object]]:
    """Find paper-local molecule labels with positions, preferring full labels."""
    raw: list[dict[str, object]] = []
    for index, pattern in enumerate(_LOCAL_LABEL_PATTERNS):
        explicit_cue = index in {0, len(_LOCAL_LABEL_PATTERNS) - 1}
        for match in pattern.finditer(text):
            group = 1 if match.lastindex else 0
            value = clean_text(match.group(group)).rstrip(".,;:")
            prefix_before_group = text[max(0, match.start(group) - 24) : match.start(group)]
            if re.search(
                r"\b(?:Figure|Fig\.?|Table|Scheme|Supplementary\s+Fig\.?)\s*$",
                prefix_before_group,
                re.IGNORECASE,
            ):
                continue
            if re.search(r"\bstaffane\s*$", prefix_before_group, re.IGNORECASE):
                value = f"staffane {value}".strip()
            if not _valid_local_label(value, explicit_cue=explicit_cue):
                continue
            start = match.start(group)
            end = start + len(match.group(group).rstrip(".,;:"))
            # A short label nested inside a longer hyphenated label (S-T1 inside
            # S-T1-Cl) is never the right identity.
            if start > 0 and text[start - 1] in "-_":
                continue
            if end < len(text) and text[end] in "-_":
                continue
            raw.append({"value": structures.display_label(value), "start": start, "end": end})
    if not raw:
        return []
    raw.sort(key=lambda item: (int(item["start"]), -(int(item["end"]) - int(item["start"]))))
    result: list[dict[str, object]] = []
    for item in raw:
        duplicate = any(
            int(item["start"]) == int(existing["start"])
            and int(item["end"]) == int(existing["end"])
            for existing in result
        )
        if not duplicate:
            result.append(item)
    return result


_FOLLOWING_LABEL_BREAK_RE = re.compile(
    r"\b(?:indicating|suggesting|showing|revealing|demonstrating|implying|"
    r"compared\s+(?:with|to)|in\s+contrast|whereas|while|unlike|however|"
    r"versus|vs\.?|than\s+that\s+of)\b",
    re.IGNORECASE,
)
_GROUP_INTRO_CUE_RE = re.compile(
    r"\b(?:conductance|measurements?|values?|studied|investigated|measured|"
    r"molecule|compound|derivative)\s+(?:of|for|on|from)?\s*(?:the\s+)?$",
    re.IGNORECASE,
)
_TRAILING_GROUP_LABEL_CUE_RE = re.compile(
    r"\b(?:for|of)\s+(?:the\s+)?$",
    re.IGNORECASE,
)


def _trailing_group_label(
    sentence: str,
    value_start: int,
    value_end: int,
    mentions: list[dict[str, object]],
) -> str:
    """Resolve ``A, B, and C ... for molecule X`` back to the whole list."""
    clause_left, clause_right = _clause_bounds(sentence, value_start, value_end)
    values = [
        span for span in _conductance_value_spans(sentence)
        if span[0] >= clause_left and span[1] <= clause_right
    ]
    if len(values) < 2:
        return ""
    last_start, last_end = values[-1]
    trailing = [item for item in mentions if int(item["start"]) >= last_end]
    if not trailing:
        return ""
    candidate = trailing[0]
    candidate_start = int(candidate["start"])
    if candidate_start >= clause_right or candidate_start - last_end > 140:
        return ""
    cue = sentence[max(clause_left, candidate_start - 45) : candidate_start]
    if not _TRAILING_GROUP_LABEL_CUE_RE.search(cue):
        return ""
    bridge = sentence[last_end:candidate_start]
    if _FOLLOWING_LABEL_BREAK_RE.search(bridge):
        return ""
    # A new label inserted between this value and the trailing label means the
    # suffix describes only the later value, not the earlier one.
    intervening = [
        item for item in mentions
        if value_end <= int(item["start"]) < candidate_start
        and item is not candidate
    ]
    if intervening:
        return ""
    return str(candidate["value"])


def _guess_label_for_value(
    page_text: str,
    sentence_text: str,
    value_start: int,
    value_end: int,
    sentences: list[dict[str, object]] | None = None,
    sentence_index: int | None = None,
) -> str:
    """Resolve the molecule label closest to one numeric value.

    A label in the parenthetical immediately following the value wins over a
    label attached to an earlier value. This is essential for comparisons such
    as ``"from 10^-4 G0 (3.8 nS, S-T1-S) to 10^-3 G0 (9.9 nS, S-T2-S)"``.
    """
    mentions = _label_mentions_in_text(sentence_text)
    if mentions:
        parenthetical = _local_parenthetical(sentence_text, value_start, value_end)
        if parenthetical is not None:
            inside = [
                item
                for item in mentions
                if parenthetical[0] <= int(item["start"]) < parenthetical[1]
            ]
            if inside:
                nearest = min(
                    inside,
                    key=lambda item: max(
                        0,
                        int(item["start"]) - value_end,
                        value_start - int(item["end"]),
                    ),
                )
                return str(nearest["value"])

        trailing_group = _trailing_group_label(
            sentence_text,
            value_start,
            value_end,
            mentions,
        )
        if trailing_group:
            return trailing_group

        value_spans = _conductance_value_spans(sentence_text)
        previous_value_end = max(
            (end for start, end in value_spans if end <= value_start),
            default=-1,
        )
        next_value_start = min(
            (start for start, end in value_spans if start >= value_end),
            default=len(sentence_text) + 1,
        )
        clause_left, clause_right = _clause_bounds(
            sentence_text,
            value_start,
            value_end,
        )
        local_mentions = [
            item
            for item in mentions
            if clause_left <= int(item["start"]) < clause_right
            and clause_left < int(item["end"]) <= clause_right
        ]
        if local_mentions:
            scoped_mentions = local_mentions
        else:
            # PDF line wrapping can place a label on the previous line. Keep
            # such a label only when it was introduced after the preceding
            # conductance value; this avoids assigning an unlabeled table row
            # to the molecule in the row above.
            preceding_scope = [
                item
                for item in mentions
                if previous_value_end < int(item["end"]) <= value_start
                and value_start - int(item["end"]) <= 260
            ]
            same_line_start = sentence_text.rfind("\n", 0, value_start) + 1
            same_line_end = sentence_text.find("\n", value_end)
            if same_line_end < 0:
                same_line_end = len(sentence_text)
            following_scope = [
                item
                for item in mentions
                if same_line_start <= int(item["start"]) < same_line_end
                and value_end <= int(item["start"]) < next_value_start
            ]
            scoped_mentions = preceding_scope + following_scope

        preceding = [
            item
            for item in scoped_mentions
            if int(item["end"]) <= value_start
            and value_start - int(item["end"]) <= 260
        ]
        following = [
            item
            for item in scoped_mentions
            if value_end <= int(item["start"]) < next_value_start
        ]
        following = [
            item
            for item in following
            if not _FOLLOWING_LABEL_BREAK_RE.search(
                sentence_text[value_end : int(item["start"])]
            )
        ]

        def following_introduces_later_value(item: dict[str, object]) -> bool:
            start = int(item["end"])
            later_value = next(
                (
                    value_begin
                    for value_begin, _ in value_spans
                    if value_begin >= start
                ),
                None,
            )
            if later_value is None or later_value - start > 100:
                return False
            bridge = sentence_text[start:later_value]
            return not bool(re.search(r"[.;\n]", bridge))

        if following:
            nearest = min(following, key=lambda item: int(item["start"]) - value_end)
            gap = int(nearest["start"]) - value_end
            before_label = sentence_text[
                max(clause_left, int(nearest["start"]) - 45) : int(nearest["start"])
            ]
            explicit_following_cue = bool(re.search(
                r"\b(?:for|of|from|compound|molecule|derivative|sample|species)\s*$",
                before_label,
                re.I,
            ))
            bridge = sentence_text[value_end : int(nearest["start"])]
            uncontested_gap = (
                gap <= 2
                and not re.search(r"[;,]|\n|\b(?:and|while|whereas|versus|vs\.?)\b", bridge, re.I)
            )
            if explicit_following_cue:
                return str(nearest["value"])
            if (
                not preceding
                and uncontested_gap
                and not following_introduces_later_value(nearest)
            ):
                return str(nearest["value"])
        if preceding:
            return str(max(
                preceding,
                key=lambda item: (int(item["end"]), int(item["end"]) - int(item["start"])),
            )["value"])
        if following:
            nearest = min(following, key=lambda item: int(item["start"]) - value_end)
            if not following_introduces_later_value(nearest):
                return str(nearest["value"])

        # A molecule introduced before a range/list ("the conductance of X
        # from A to B") owns every value in that coordinated group even when a
        # later comparative clause mentions a different molecule.
        first_group_value = value_spans[0][0] if value_spans else value_start
        intro_labels = [
            item for item in local_mentions
            if int(item["end"]) <= first_group_value
            and _GROUP_INTRO_CUE_RE.search(
                sentence_text[
                    max(clause_left, int(item["start"]) - 70) : int(item["start"])
                ]
            )
        ]
        if intro_labels:
            return str(intro_labels[-1]["value"])

    # A paragraph often introduces one molecule and then gives its values in
    # the following sentence. Only inherit from the immediately preceding
    # sentence when it names a single unambiguous label.
    if sentences and sentence_index is not None and sentence_index > 0:
        previous = sentences[sentence_index - 1]
        current = sentences[sentence_index]
        if int(previous.get("page", 0)) == int(current.get("page", 0)):
            previous_mentions = _label_mentions_in_text(str(previous.get("text") or ""))
            unique: list[str] = []
            for item in previous_mentions:
                if item["value"] not in unique:
                    unique.append(str(item["value"]))
            if len(unique) == 1:
                return unique[0]

    # Keep compatibility with the original heuristic for prose that mentions
    # a compound without a digit/uppercase shorthand.
    local_guess = guess_molecule_label(sentence_text)
    if local_guess:
        return local_guess
    return guess_molecule_label(page_text[max(0, value_start - 160) : value_end + 160])


def _nearest_mention(
    mentions: list[dict[str, object]],
    anchor_start: int,
    anchor_end: int,
) -> dict[str, object] | None:
    if not mentions:
        return None
    return min(
        mentions,
        key=lambda item: (
            max(0, int(item["start"]) - anchor_end, anchor_start - int(item["end"])),
            0 if int(item["start"]) >= anchor_end else 1,
            int(item["start"]),
        ),
    )


def _span_mentions(
    text: str,
    pattern: re.Pattern[str],
    *,
    value_getter: Callable[[re.Match[str]], str] | None = None,
) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    for match in pattern.finditer(text):
        value = clean_text(value_getter(match) if value_getter else match.group(0))
        if value:
            result.append({"value": value, "start": match.start(), "end": match.end()})
    return result


def _voltage_mentions(text: str) -> dict[str, list[dict[str, object]]]:
    bias: list[dict[str, object]] = []
    potential: list[dict[str, object]] = []
    for match in VOLTAGE_RE.finditer(text):
        prefix = text[max(0, match.start() - 70) : match.start()]
        suffix = text[match.end() : min(len(text), match.end() + 70)]
        reference = clean_text(match.group("reference") or "")
        immediate_after = suffix[:28]
        explicit_bias = bool(
            BIAS_CUE_RE.search(prefix[-70:])
            or re.match(
                r"\s*(?:bias(?:\s+voltage)?|voltage\s+bias)\b",
                suffix,
                re.I,
            )
            or re.search(r"\bV\s*_?\s*(?:bias|appl)\b", prefix[-70:], re.I)
        )
        potential_near = bool(
            reference
            or re.match(r"\s*(?:vs\.?|versus|relative\s+to)\b", immediate_after, re.I)
            or POTENTIAL_CUE_RE.search(prefix[-55:])
            or ELECTRODE_POTENTIAL_CUE_RE.search(prefix[-70:] + suffix[:35])
        )
        numeral = clean_text(match.group("first"))
        unit = match.group("unit")
        # An explicit bias cue always wins. Electrochemical wording alone does
        # not turn every voltage into an electrode potential; there must be a
        # reference electrode or an explicit potential cue.
        if potential_near and not explicit_bias:
            display = f"{numeral} {unit}"
            if reference:
                display = f"{display} {reference.strip()}"
            potential.append(
                {"value": display, "start": match.start(), "end": match.end()}
            )
            continue
        bias.append(
            {"value": f"{numeral} {unit}", "start": match.start(), "end": match.end()}
        )
    return {"bias_voltage": bias, "electrode_potential": potential}


def _light_mentions(text: str) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    seen: set[tuple[str, int, int]] = set()
    for label, pattern in LIGHT_PATTERNS:
        for match in pattern.finditer(text):
            groups = match.groupdict()
            if label:
                value = label
            else:
                parts: list[str] = []
                if "wavelength" in groups and groups.get("wavelength"):
                    parts.append(clean_text(groups["wavelength"]))
                if "duration" in groups and groups.get("duration"):
                    parts.append(clean_text(groups["duration"]))
                if "UV" in match.group(0).upper() or "irradiation" in match.group(0).lower():
                    value = "UV/irradiation"
                else:
                    value = "irradiation"
                if parts:
                    value = f"{value}, {', '.join(parts)}"
            key = (value, match.start(), match.end())
            if key not in seen:
                seen.add(key)
                result.append({"value": value, "start": match.start(), "end": match.end()})
    return result


def _state_mentions(text: str) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    for pattern in (NAMED_STATE_RE, STATE_MENTION_RE):
        for match in pattern.finditer(text):
            value = clean_text(match.group("state")).upper()
            if value not in {"GH", "GL", "HC", "LC", "MC", "H", "L", "M"}:
                continue
            if value in {"H", "L", "M"}:
                around = text[max(0, match.start() - 2) : min(len(text), match.end() + 8)]
                if re.search(r"[-‑]bond|H2O|HOMO|LUMO", around, re.I):
                    continue
            result.append({"value": value, "start": match.start(), "end": match.end()})
    result.sort(key=lambda item: (int(item["start"]), int(item["end"])))
    deduped: list[dict[str, object]] = []
    for item in result:
        if not any(
            int(item["start"]) < int(existing["end"])
            and int(item["end"]) > int(existing["start"])
            for existing in deduped
        ):
            deduped.append(item)
    return deduped


def _condition_mentions_in_sentence(sentence: str) -> dict[str, list[dict[str, object]]]:
    mentions: dict[str, list[dict[str, object]]] = {
        "concentration": _span_mentions(sentence, CONCENTRATION_RE),
        "temperature": _span_mentions(sentence, TEMPERATURE_RE),
        "environment": [],
        "light_exposure": _light_mentions(sentence),
        "measurement_method": [],
        "electrode": [],
        "sample_size": _span_mentions(sentence, SAMPLE_SIZE_RE),
        "series_resistor": _span_mentions(sentence, SERIES_RESISTOR_RE),
        "solvent": [],
        "anchor_group": [],
        "configuration_or_state": _state_mentions(sentence),
    }
    mentions.update(_voltage_mentions(sentence))
    pattern_groups = {
        "environment": ENVIRONMENT_PATTERNS,
        "measurement_method": METHOD_PATTERNS,
        "electrode": ELECTRODE_PATTERNS,
        "solvent": SOLVENT_PATTERNS,
        "anchor_group": ANCHOR_PATTERNS,
    }
    for field_name, patterns in pattern_groups.items():
        values: list[dict[str, object]] = []
        for label, pattern in patterns:
            for match in pattern.finditer(sentence):
                if field_name == "anchor_group" and label == "thiol" and match.group(0) == "S":
                    # A lone "S" in S-T1 / S-T1-S is part of the compound label,
                    # not evidence for a thiol anchor.
                    before = sentence[max(0, match.start() - 2) : match.start()]
                    after = sentence[match.end() : match.end() + 2]
                    if (
                        before.endswith("-")
                        or before[-1:].isalnum()
                        or after.startswith("-")
                        or after[:1].isalnum()
                    ):
                        continue
                values.append(
                    {
                        "value": label or clean_text(match.group(0)),
                        "start": match.start(),
                        "end": match.end(),
                    }
                )
        values.sort(key=lambda item: int(item["start"]))
        mentions[field_name] = values
    return mentions


_CONDUCTANCE_BOUNDARY_PATTERNS = (
    SCI_G0_RE,
    POWER_G0_RE,
    DIRECT_G0_RE,
    SIEMENS_RE,
    LOG_G0_RE,
    LOG_G0_REVERSED_RE,
)
_STRONG_CLAUSE_SPLIT_RE = re.compile(
    r";|\||\n{2,}|\b(?:whereas|while|versus|vs\.?)\b",
    re.IGNORECASE,
)


def _merge_spans(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(spans):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def _conductance_value_spans(sentence: str) -> list[tuple[int, int]]:
    """Return merged spans for conductance expressions in one sentence."""
    spans: list[tuple[int, int]] = []
    for pattern in _CONDUCTANCE_BOUNDARY_PATTERNS:
        spans.extend((match.start(), match.end()) for match in pattern.finditer(sentence))
    # A shared-unit range or list (``between 10^-4 and 10^-5 G0``) emits
    # only the final unit through the expression regexes. Add a span for
    # every coordinated number so conditions cannot leak from one value to
    # another through an untreated gap.
    spans.extend(
        (int(item["start"]), int(item["end"]))
        for item in find_shared_unit_lists(sentence)
    )
    return _merge_spans(spans)


def _local_parenthetical(
    sentence: str,
    anchor_start: int,
    anchor_end: int,
) -> tuple[int, int] | None:
    """Return the parenthetical attached to, or enclosing, one conductance value."""
    tail = sentence[anchor_end:]
    opening = re.match(r"\s*\(", tail)
    if opening:
        start = anchor_end + opening.end() - 1
        depth = 0
        for index in range(start, min(len(sentence), anchor_end + 220)):
            char = sentence[index]
            if char == "(":
                depth += 1
            elif char == ")":
                depth -= 1
                if depth == 0:
                    return (start, index + 1)
        return None

    # The anchor may itself sit inside a parenthetical, e.g. the nS value in
    # ``10^-4 G0 (3.8 nS, 0.001 mM)``. Find the matching open bracket.
    depth = 0
    start = -1
    for index in range(anchor_start - 1, max(-1, anchor_start - 220), -1):
        char = sentence[index]
        if char == ")":
            depth += 1
        elif char == "(":
            if depth == 0:
                start = index
                break
            depth -= 1
    if start < 0:
        return None
    depth = 0
    for index in range(start, min(len(sentence), anchor_end + 220)):
        char = sentence[index]
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0:
                if index + 1 > anchor_end:
                    return (start, index + 1)
                return None
    return None


def _clause_bounds(sentence: str, anchor_start: int, anchor_end: int) -> tuple[int, int]:
    left = 0
    right = len(sentence)
    for match in _STRONG_CLAUSE_SPLIT_RE.finditer(sentence):
        if match.end() <= anchor_start:
            left = max(left, match.end())
        elif match.start() >= anchor_end:
            right = min(right, match.start())
    return left, right


def _shared_range_suffix_start(
    sentence: str,
    value_spans: list[tuple[int, int]],
) -> int | None:
    """Return where trailing shared conditions begin in a ``from ... to ...`` range."""
    if len(value_spans) < 2:
        return None
    first_start = value_spans[0][0]
    if not re.search(r"\bfrom\b[^.;\n]{0,80}$", sentence[:first_start], re.I):
        return None
    has_range_to = any(
        re.search(r"\bto\b", sentence[left_end:right_start], re.I)
        for (_, left_end), (right_start, _) in zip(value_spans, value_spans[1:])
    )
    if not has_range_to:
        return None
    last_start, last_end = value_spans[-1]
    last_parenthetical = _local_parenthetical(sentence, last_start, last_end)
    if last_parenthetical is not None and last_parenthetical[0] <= last_start:
        last_end = max(last_end, last_parenthetical[1])
    return last_end


def _compact_evidence(text: str, limit: int = 360) -> str:
    cleaned = clean_text(text).strip(" ,;:")
    if len(cleaned) <= limit:
        return cleaned
    return cleaned[:limit].rstrip() + "…"


_POST_VALUE_NARRATIVE_RE = re.compile(
    r";\s*|\|\s*|"
    r",\s*(?=(?:we|once|when|after|before|then|which|it|they|this|these|"
    r"indicating|suggesting|showing|revealing|demonstrating|implying|"
    r"compared|in\s+contrast|however)\b)|"
    r"\b(?:where|as|while|versus|vs\.?)\b",
    re.IGNORECASE,
)


def _narrative_boundary_after(sentence: str, start: int, end: int) -> int:
    """Stop a post-value condition search before a later narrative clause."""
    match = _POST_VALUE_NARRATIVE_RE.search(sentence, max(0, start), min(len(sentence), end))
    return match.start() if match else min(len(sentence), end)


def _choose_condition_values(
    sentence: str,
    anchor_start: int,
    anchor_end: int,
) -> tuple[dict[str, str], str]:
    """Bind experimental conditions to one specific conductance value.

    A conductance value owns the parenthetical immediately attached to it (or
    enclosing it), then the local clause up to the next conductance value or
    strong punctuation boundary. Conditions in another value's parenthetical
    are never inherited. Shared conditions stated before a coordinated list
    (for example ``at 0.1 V, A is ... and B is ...``) remain visible.
    """
    mentions = _condition_mentions_in_sentence(sentence)
    selected: dict[str, str] = {}

    distance_limits = {
        "configuration_or_state": 110,
        "bias_voltage": 150,
        "electrode_potential": 180,
        "concentration": 190,
        "temperature": 190,
        "light_exposure": 230,
        "environment": 240,
        "solvent": 240,
        "measurement_method": 300,
        "electrode": 300,
        "anchor_group": 260,
        "sample_size": 220,
        "series_resistor": 230,
    }

    value_spans = _conductance_value_spans(sentence)
    anchor_is_value = any(
        start < anchor_end and end > anchor_start for start, end in value_spans
    )
    broad_mode = (anchor_end - anchor_start) > 220 or (
        anchor_start <= 0 and anchor_end >= len(sentence) - 1
    )
    clause_left, clause_right = _clause_bounds(sentence, anchor_start, anchor_end)

    if not anchor_is_value or broad_mode:
        for field_name, values in mentions.items():
            if not values:
                continue
            candidates = [
                item for item in values
                if clause_left <= int(item["start"]) < clause_right
            ]
            if not candidates:
                continue
            chosen = _nearest_mention(candidates, anchor_start, anchor_end)
            if not chosen:
                continue
            distance = max(
                0,
                int(chosen["start"]) - anchor_end,
                anchor_start - int(chosen["end"]),
            )
            if distance <= distance_limits.get(field_name, 180):
                selected[field_name] = str(chosen["value"])
        if not selected:
            return {}, ""
        evidence = sentence[clause_left:clause_right].strip()
        return selected, _compact_evidence(evidence)

    # Determine the local parenthetical for every conductance value so that
    # conditions in one value's bracket are blocked for all other values.
    paren_by_value: list[tuple[tuple[int, int], tuple[int, int] | None]] = []
    for start, end in value_spans:
        paren_by_value.append(((start, end), _local_parenthetical(sentence, start, end)))
    active_paren = next(
        (
            paren
            for (start, end), paren in paren_by_value
            if start < anchor_end and end > anchor_start
        ),
        None,
    )
    if active_paren is None:
        active_paren = _local_parenthetical(sentence, anchor_start, anchor_end)

    other_parens: list[tuple[int, int]] = []
    for (start, end), paren in paren_by_value:
        if start < anchor_end and end > anchor_start:
            continue
        if paren is not None and paren != active_paren:
            other_parens.append(paren)

    def in_span(position: int, span: tuple[int, int] | None) -> bool:
        return span is not None and span[0] <= position < span[1]

    def inside_local_paren(item: dict[str, object]) -> bool:
        return in_span(int(item["start"]), active_paren)

    def blocked_by_other_paren(item: dict[str, object]) -> bool:
        position = int(item["start"])
        return any(in_span(position, span) for span in other_parens)

    # Local ownership: between the previous and next conductance value that
    # are outside the active parenthetical.
    left = clause_left
    right = clause_right
    previous_span: tuple[int, int] | None = None
    next_span: tuple[int, int] | None = None
    for start, end in value_spans:
        if active_paren is not None and active_paren[0] <= start < active_paren[1]:
            continue
        if end <= anchor_start and (
            previous_span is None or end > previous_span[1]
        ):
            previous_span = (start, end)
        elif start >= anchor_end and (
            next_span is None or start < next_span[0]
        ):
            next_span = (start, end)
    if previous_span is not None:
        left = max(left, previous_span[1])
    if next_span is not None:
        right = min(right, next_span[0])

    clause_values = [
        span
        for span in value_spans
        if clause_left <= span[0] and span[1] <= clause_right
    ]
    first_value = min((start for start, _ in clause_values), default=anchor_start)
    post_right = _narrative_boundary_after(sentence, anchor_end, right)
    previous_post_start = previous_span[1] if previous_span is not None else anchor_start
    previous_post_right = (
        _narrative_boundary_after(sentence, previous_post_start, anchor_start)
        if previous_span is not None
        else anchor_start
    )
    shared_suffix_start = _shared_range_suffix_start(sentence, clause_values)
    shared_suffix_right = (
        _narrative_boundary_after(sentence, shared_suffix_start, clause_right)
        if shared_suffix_start is not None
        else clause_right
    )

    chosen_items: list[dict[str, object]] = []
    for field_name, values in mentions.items():
        if not values:
            continue
        limit = distance_limits.get(field_name, 180)

        def usable(item: dict[str, object]) -> bool:
            if blocked_by_other_paren(item):
                return False
            distance = max(
                0,
                int(item["start"]) - anchor_end,
                anchor_start - int(item["end"]),
            )
            return distance <= limit

        # Priority 1: conditions in the parenthetical directly attached to the
        # value (or enclosing it).
        local_paren = [item for item in values if inside_local_paren(item) and usable(item)]
        if local_paren:
            chosen = _nearest_mention(local_paren, anchor_start, anchor_end)
            if chosen:
                selected[field_name] = str(chosen["value"])
                chosen_items.append(chosen)
                continue

        # Priority 2: conditions immediately after this value, stopping before
        # the next value or a narrative clause.
        postposed = [
            item for item in values
            if anchor_end <= int(item["start"]) < post_right and usable(item)
        ]
        if postposed:
            chosen = _nearest_mention(postposed, anchor_start, anchor_end)
            if chosen:
                selected[field_name] = str(chosen["value"])
                chosen_items.append(chosen)
                continue

        # Priority 3: conditions before this value, excluding conditions
        # already owned by the previous value's postposed clause.
        prepositioned = [
            item for item in values
            if left <= int(item["start"]) < anchor_start
            and not (
                previous_post_start <= int(item["start"]) < previous_post_right
            )
            and usable(item)
        ]
        if prepositioned:
            chosen = _nearest_mention(prepositioned, anchor_start, anchor_end)
            if chosen:
                selected[field_name] = str(chosen["value"])
                chosen_items.append(chosen)
                continue

        # Priority 4: a shared adverbial stated before the coordinated list
        # (e.g. "at 0.1 V, A gives ... and B gives ...").
        shared = [
            item for item in values
            if clause_left <= int(item["start"]) < first_value and usable(item)
        ]
        if shared:
            chosen = _nearest_mention(shared, anchor_start, anchor_end)
            if chosen:
                selected[field_name] = str(chosen["value"])
                chosen_items.append(chosen)
                continue

        # Priority 5: in an explicit "from X to Y at ..." range, a trailing
        # adverbial after the final value (and outside its parenthetical)
        # describes the shared measurement conditions for both endpoints.
        if shared_suffix_start is not None:
            trailing = [
                item
                for item in values
                if shared_suffix_start <= int(item["start"]) < shared_suffix_right
                and usable(item)
            ]
            if trailing:
                chosen = _nearest_mention(trailing, anchor_start, anchor_end)
                if chosen:
                    selected[field_name] = str(chosen["value"])
                    chosen_items.append(chosen)

    if not selected:
        return {}, ""

    if active_paren is not None:
        paren_selected = [
            item
            for item in chosen_items
            if active_paren[0] <= int(item["start"]) < active_paren[1]
        ]
        if paren_selected:
            evidence = sentence[active_paren[0] : active_paren[1]]
            return selected, _compact_evidence(evidence)

    evidence_left = min(
        [anchor_start, *(int(item["start"]) for item in chosen_items)]
    )
    evidence_right = max(
        [anchor_end, *(int(item["end"]) for item in chosen_items)]
    )
    # Keep a little surrounding context but never collapse back to the full
    # multi-value sentence.
    evidence_left = max(clause_left, evidence_left - 50)
    evidence_right = min(clause_right, evidence_right + 50)
    return selected, _compact_evidence(sentence[evidence_left:evidence_right])


def _summary_from_conditions(values: dict[str, str]) -> str:
    order = (
        "configuration_or_state",
        "concentration",
        "solvent",
        "bias_voltage",
        "electrode_potential",
        "temperature",
        "environment",
        "light_exposure",
        "measurement_method",
        "electrode",
        "anchor_group",
        "sample_size",
        "series_resistor",
    )
    return "; ".join(f"{name}={values[name]}" for name in order if values.get(name))


def _label_position(text: str, label: str) -> list[int]:
    key = re.escape(label)
    return [
        match.start()
        for match in re.finditer(
            rf"(?<![A-Za-z0-9-]){key}(?![A-Za-z0-9-])",
            text,
            re.IGNORECASE,
        )
    ]


_CAPTION_ENTRY_RE = re.compile(
    r"(?:^|[;:.\n]\s*)"
    r"(?P<label>"
    r"\[?\d+\]?[A-Za-z0-9]*(?:-[A-Za-z0-9]+)+|"
    r"[A-Za-z0-9]+(?:[,-][A-Za-z0-9]+)+|"
    r"[A-Za-z]{1,8}-?\d{1,2}[A-Za-z]?|"
    r"[A-Za-z]{2,12}(?:-[A-Za-z0-9]+)*|"
    r"\d{1,2}[A-Za-z]?"
    r")\s*:"
)


def _caption_entries(text: str) -> list[dict[str, object]]:
    matches = list(_CAPTION_ENTRY_RE.finditer(text))
    raw_entries: list[dict[str, object]] = []
    for index, match in enumerate(matches):
        start = match.start("label")
        end = (
            matches[index + 1].start("label")
            if index + 1 < len(matches)
            else len(text)
        )
        label = clean_text(match.group("label"))
        if not _valid_local_label(label, explicit_cue=True):
            continue
        raw_entries.append(
            {
                "label": label,
                "key": structures.canonical_label(label),
                "start": start,
                "end": end,
            }
        )
    # An introductory phrase such as "in TCB: S-T1: ..." also ends in a
    # colon. Keep only label-colon entries whose own block contains a
    # conductance value.
    entries: list[dict[str, object]] = []
    for entry in raw_entries:
        block = text[int(entry["start"]) : int(entry["end"])]
        if _conductance_value_spans(block) or CONDUCTANCE_TOKEN_RE.search(block):
            entries.append(entry)
    for index, entry in enumerate(entries):
        entry["end"] = (
            int(entries[index + 1]["start"])
            if index + 1 < len(entries)
            else len(text)
        )
    return entries


def _caption_conditions_for_label(
    text: str,
    molecule_label: str,
) -> tuple[dict[str, str], str]:
    """Bind caption conditions per ``label: ...`` entry, then add shared defaults."""
    mentions = _condition_mentions_in_sentence(text)
    entries = _caption_entries(text)
    target_key = structures.canonical_label(molecule_label)
    selected: dict[str, str] = {}

    entry = next((item for item in entries if item["key"] == target_key), None)
    shared_values: list[str] = []
    if entry is not None:
        block_start = int(entry["start"])
        block_end = int(entry["end"])
        for field_name, values in mentions.items():
            inside = [
                item
                for item in values
                if block_start <= int(item["start"]) < block_end
            ]
            if inside:
                selected[field_name] = str(inside[0]["value"])

    # Conditions outside the per-molecule entries are shared caption defaults
    # (for example "in TCB" or a trailing "at 0.1 mM").
    def in_entry(position: int) -> bool:
        return any(
            int(item["start"]) <= position < int(item["end"])
            for item in entries
        )

    for field_name, values in mentions.items():
        if selected.get(field_name):
            continue
        outside = [item for item in values if not in_entry(int(item["start"]))]
        unique: list[str] = []
        for item in outside:
            value = str(item["value"])
            if value not in unique:
                unique.append(value)
        if len(unique) > 3:
            continue
        if unique:
            selected[field_name] = " / ".join(unique)
            shared_values.extend(unique)

    evidence_parts: list[str] = []
    if shared_values:
        if entries:
            intro_end = min(int(item["start"]) for item in entries)
            intro = clean_text(text[:intro_end]).strip(" ;:")
            if intro:
                evidence_parts.append(intro)
        else:
            evidence_parts.append(clean_text(text))
    if entry is not None:
        evidence_parts.append(
            clean_text(text[int(entry["start"]) : int(entry["end"])]).strip(" ;:")
        )
    evidence = " | ".join(part for part in evidence_parts if part)
    return selected, evidence


def _molecule_profile_conditions(
    sentences: list[dict[str, object]],
    sentence_index: int,
    molecule_label: str,
) -> tuple[dict[str, str], str]:
    if not molecule_label or not sentences:
        return {}, ""
    current_page = int(sentences[sentence_index].get("page", 0))
    candidates: list[tuple[int, int, dict[str, str], str]] = []
    for index, sentence in enumerate(sentences):
        if index == sentence_index:
            continue
        # Molecular profiles are strongest inside one page/paragraph; allow
        # the rest of the paper only when no same-page sentence is available.
        text = str(sentence.get("text") or "")
        positions = _label_position(text, molecule_label)
        if not positions:
            continue
        page_penalty = 0 if int(sentence.get("page", 0)) == current_page else 1000
        position = positions[0]
        if _sentence_is_caption(text):
            values, evidence = _caption_conditions_for_label(text, molecule_label)
        else:
            values, evidence = _choose_condition_values(
                text,
                position,
                position + len(molecule_label),
            )
        # Do not transfer a conductance-state token from another value in a
        # profile sentence; the value's own sentence must establish its state.
        if not _sentence_is_caption(text):
            values.pop("configuration_or_state", None)
        if values:
            candidates.append(
                (
                    page_penalty + abs(index - sentence_index),
                    index,
                    values,
                    evidence,
                )
            )
    if not candidates:
        return {}, ""
    _, _, values, evidence = min(candidates, key=lambda item: (item[0], item[1]))
    return values, evidence


_PAPER_METHODS_CUE_RE = re.compile(
    r"\b(?:all\s+)?(?:conductance\s+)?(?:measurements?|experiments?|junctions?)\s+"
    r"(?:were|was|are)\s+|typical\s+(?:conductance\s+)?measurement|"
    r"measured\s+(?:in|using|with|under)\b",
    re.I,
)
_FALLBACK_METHOD_FIELDS = (
    "measurement_method",
    "electrode",
    "environment",
    "temperature",
    "solvent",
    "series_resistor",
)


def _paper_method_conditions(
    sentences: list[dict[str, object]],
    current_index: int,
) -> tuple[dict[str, str], str]:
    if not sentences:
        return {}, ""
    collected: dict[str, dict[str, int]] = {name: {} for name in _FALLBACK_METHOD_FIELDS}
    evidence_by_field: dict[str, str] = {}
    for index, sentence in enumerate(sentences):
        text = str(sentence.get("text") or "")
        if not _PAPER_METHODS_CUE_RE.search(text):
            continue
        values, _ = _choose_condition_values(text, 0, len(text))
        for field_name in _FALLBACK_METHOD_FIELDS:
            value = values.get(field_name, "")
            if value:
                bucket = collected[field_name]
                bucket[value] = bucket.get(value, 0) + 1
                evidence_by_field.setdefault(field_name, text)
    selected: dict[str, str] = {}
    evidence = ""
    for field_name in _FALLBACK_METHOD_FIELDS:
        bucket = collected[field_name]
        if not bucket:
            continue
        # Only use a method-wide fallback when it is unambiguous across the
        # explicit methods sentences.
        if len(bucket) > 1:
            continue
        value = next(iter(bucket))
        selected[field_name] = value
        evidence = evidence or evidence_by_field.get(field_name, "")
    return selected, evidence


def _sentence_is_caption(text: str) -> bool:
    return bool(re.match(r"^\s*(?:Figure|Fig\.|Table|Scheme)\s+S?\d+", text, re.I))


def _line_at(page_text: str, start: int, end: int) -> str:
    left = page_text.rfind("\n", 0, start) + 1
    right = page_text.find("\n", end)
    if right < 0:
        right = len(page_text)
    return page_text[left:right]


def _looks_like_table_row(line: str) -> bool:
    if not line.strip():
        return False
    if "|" in line or "\t" in line:
        return True
    # A plain paragraph can mention several conductance values. Only treat a
    # line as a table row when it has clear multi-column alignment: at least
    # three whitespace-separated columns and numeric/conductance content in
    # two or more of them.
    columns = [part for part in re.split(r"\s{2,}", line.strip()) if part]
    if len(columns) >= 3:
        data_columns = sum(
            1
            for part in columns
            if CONDUCTANCE_TOKEN_RE.search(part)
            or re.search(r"\d+(?:\.\d+)?", part)
        )
        if data_columns >= 2 and len(line) < 700:
            return True
    # prepare_extraction_pages() normalizes PDF whitespace, which removes the
    # multi-space column gaps needed above. Recover compact tabular rows when
    # they contain several independent numeric/unit cells and no prose verbs.
    stripped = line.strip()
    tokens = stripped.split()
    if (
        len(tokens) < 4
        or len(stripped) >= 400
        or re.search(
            r"\b(?:is|are|was|were|be|been|gives?|shows?|measured?|reported?|"
            r"observed?|found|indicates?|using|with|from|under|at|in|for|of)\b",
            stripped,
            re.I,
        )
    ):
        return False
    value_cells = sum(
        1
        for token in tokens
        if re.search(
            r"\d+(?:\.\d+)?|G0|G_0|G₀|pS|nS|µS|μS|uS|mS|(?:^|\d)[VS]\b|"
            r"\bmM\b|\bµM\b|\bμM\b|\buM\b|\bnM\b|\bM\b|"
            r"\b[+-]?\d+(?:\.\d+)?\s*(?:K|°C|°)\b",
            token,
            re.I,
        )
    )
    return value_cells >= 3 and not re.search(r"[.!?;:]$", stripped)


def stable_candidate_id(candidate: Candidate) -> str:
    """Return a stable identifier anchored to the source value location."""
    page_start = getattr(candidate, "_page_start", None)
    page_end = getattr(candidate, "_page_end", None)
    if page_start is None or page_end is None:
        location = candidate.evidence_quote
    else:
        location = f"{page_start}:{page_end}"
    raw = "||".join(
        [
            candidate.paper_id,
            str(candidate.page),
            location,
            structures.canonical_label(candidate.molecule_label),
            candidate.conductance_as_reported,
            candidate.reported_unit,
            candidate.conductance_G0,
        ]
    )
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


def _local_evidence_for_value(
    sentence: str,
    anchor_start: int,
    anchor_end: int,
) -> str:
    """Return a compact local snippet for one value, preferring its bracket."""
    paren = _local_parenthetical(sentence, anchor_start, anchor_end)
    if paren is not None:
        return _compact_evidence(sentence[paren[0] : paren[1]])
    clause_left, clause_right = _clause_bounds(sentence, anchor_start, anchor_end)
    values = _conductance_value_spans(sentence)
    left = clause_left
    right = clause_right
    for start, end in values:
        if end <= anchor_start:
            left = max(left, end)
        elif start >= anchor_end:
            right = min(right, start)
    left = max(clause_left, min(left, anchor_start))
    right = max(right, anchor_end)
    window = sentence[left:right]
    if len(window) > 280:
        local_start = max(0, anchor_start - left - 80)
        local_end = min(len(window), anchor_end - left + 120)
        window = window[local_start:local_end]
    return _compact_evidence(window, limit=280)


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
    sentences: list[dict[str, object]] | None = None,
    sentence_index: int | None = None,
) -> Candidate:
    sentence_record = (
        sentences[sentence_index]
        if sentences and sentence_index is not None and 0 <= sentence_index < len(sentences)
        else None
    )
    if sentence_record is not None:
        sentence_text = str(sentence_record.get("text") or "")
        sentence_page_start = int(sentence_record.get("page_start") or 0)
        local_start = max(0, start - sentence_page_start)
        local_end = min(len(sentence_text), max(local_start, end - sentence_page_start))
    else:
        sentence_text = _local_sentence_text(page_text, start, end)
        nearest_pos = page_text.find(sentence_text, max(0, start - 400))
        sentence_page_start = nearest_pos if nearest_pos >= 0 else start
        local_start = max(0, start - sentence_page_start)
        local_end = min(len(sentence_text), max(local_start, end - sentence_page_start))

    condition_values, condition_evidence = _choose_condition_values(
        sentence_text,
        local_start,
        local_end,
    )
    is_caption = _sentence_is_caption(sentence_text)
    if is_caption and sentence_record is not None:
        condition_binding = "figure_entry" if condition_values else ""
    else:
        condition_binding = "same_sentence" if condition_values else ""
    line_text = _line_at(page_text, start, end)
    if condition_values and not is_caption and _looks_like_table_row(line_text):
        condition_binding = "table_row"
        condition_evidence = clean_text(line_text)

    molecule_label = _guess_label_for_value(
        page_text,
        sentence_text,
        local_start,
        local_end,
        sentences=sentences,
        sentence_index=sentence_index,
    )
    if is_caption and molecule_label:
        caption_values, caption_evidence = _caption_conditions_for_label(
            sentence_text,
            molecule_label,
        )
        if caption_values:
            merged = dict(caption_values)
            merged.update(condition_values)
            condition_values = merged
            condition_binding = "figure_entry"
            if caption_evidence:
                condition_evidence = caption_evidence
    if not condition_values and molecule_label and sentences and sentence_index is not None:
        profile_values, profile_evidence = _molecule_profile_conditions(
            sentences,
            sentence_index,
            molecule_label,
        )
        if profile_values:
            condition_values = profile_values
            condition_evidence = profile_evidence
            condition_binding = "molecule_profile"
    local_condition_summary = _summary_from_conditions(condition_values)
    if sentences and sentence_index is not None:
        fallback_values, fallback_evidence = _paper_method_conditions(
            sentences,
            sentence_index,
        )
        added_fallback = False
        for field_name, value in fallback_values.items():
            if not condition_values.get(field_name):
                condition_values[field_name] = value
                added_fallback = True
        if added_fallback:
            if not condition_binding:
                condition_binding = "paper_methods"
            elif "paper_methods" not in condition_binding.split("+"):
                condition_binding = f"{condition_binding}+paper_methods"
            if not condition_evidence:
                condition_evidence = fallback_evidence

    # Paper-wide methods fill their dedicated fields, but do not retroactively
    # rewrite the summary bound to one conductance value.
    condition_summary = local_condition_summary
    if not condition_evidence:
        condition_evidence = _local_evidence_for_value(
            sentence_text,
            local_start,
            local_end,
        )
        if not condition_evidence:
            condition_evidence = sentence_text
    context = sentence_text
    confidence = 0.45
    if MOLECULAR_CONTEXT_RE.search(context):
        confidence = 0.82
    if match_kind in {"direct_g0", "scientific_g0", "power_g0"} or reported_unit.lower() in {"ns", "µs", "μs", "us", "ms"}:
        confidence += 0.08
    if molecule_label:
        confidence += 0.04
    if condition_summary:
        confidence += 0.03
    confidence = min(confidence, 0.99)
    # A single-molecule conductance cannot exceed the conductance quantum (1 G0).
    # Values above 1 G0 are almost always unit or column-extraction errors, so flag them.
    physically_reasonable = (
        conductance_g0 is not None and 0 < conductance_g0 <= 1.0
    )
    needs_review = (
        1 if confidence < 0.86 or not molecule_label or not physically_reasonable else 0
    )
    if not condition_summary:
        needs_review = 1
    if review_note:
        needs_review = 1
    log_value = ""
    if conductance_g0 is not None and conductance_g0 > 0:
        log_value = format_number(math.log10(conductance_g0))
    candidate = Candidate(
        paper_id=metadata["paper_id"],
        file_name=metadata["file_name"],
        doi=metadata["doi"],
        title=metadata["title"],
        journal=metadata["journal"],
        year=metadata["year"],
        page=page_number,
        section=nearest_section(full_text, absolute_pos),
        figure_table=nearest_figure_table(page_text[max(0, start - 500) : end + 80]),
        molecule_label=molecule_label,
        configuration_or_state=condition_values.get("configuration_or_state", ""),
        measurement_method=condition_values.get("measurement_method", ""),
        electrode=condition_values.get("electrode", ""),
        anchor_group=condition_values.get("anchor_group", ""),
        condition_summary=condition_summary,
        condition_evidence=clean_text(condition_evidence)[:1200],
        condition_binding=condition_binding,
        conductance_as_reported=clean_text(raw_value),
        reported_unit=reported_unit,
        conductance_G0=format_number(conductance_g0) if conductance_g0 is not None else "",
        log10_G_G0=log_value,
        error_or_range=detect_error_or_range(page_text[max(0, start - 60) : end + 60]),
        concentration=condition_values.get("concentration", ""),
        bias_voltage=condition_values.get("bias_voltage", ""),
        electrode_potential=condition_values.get("electrode_potential", ""),
        sample_size=condition_values.get("sample_size", ""),
        temperature=condition_values.get("temperature", ""),
        solvent=condition_values.get("solvent", ""),
        environment=condition_values.get("environment", ""),
        light_exposure=condition_values.get("light_exposure", ""),
        series_resistor=condition_values.get("series_resistor", ""),
        context_type=context_type(context),
        match_kind=match_kind,
        evidence_quote=context,
        confidence=round(confidence, 2),
        needs_review=needs_review,
        review_notes=review_note,
    )
    candidate._page_index = page_number - 1
    candidate._page_start = start
    candidate._page_end = end
    candidate._abs_start = absolute_pos
    candidate._abs_end = absolute_pos + (end - start)
    candidate.candidate_id = stable_candidate_id(candidate)
    return candidate


def find_candidates(
    pages: list[str],
    metadata: dict[str, str],
) -> list[Candidate]:
    prepared_pages = prepare_extraction_pages(pages)
    full_text, offsets, sentences = build_sentence_index(prepared_pages)
    candidates: list[Candidate] = []

    for page_index, page_text in enumerate(prepared_pages):
        offset = offsets[page_index]

        def add_span(
            start: int,
            end: int,
            raw_value: str,
            reported_unit: str,
            conductance_g0: float | None,
            match_kind: str,
            review_note: str = "",
        ) -> Candidate:
            absolute = offset + start
            sentence = _sentence_at(sentences, absolute)
            sentence_index = int(sentence["index"]) if sentence is not None else None
            return make_candidate(
                metadata,
                page_index + 1,
                full_text,
                absolute,
                page_text,
                start,
                end,
                raw_value,
                reported_unit,
                conductance_g0,
                match_kind,
                review_note,
                sentences=sentences,
                sentence_index=sentence_index,
            )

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
                add_span(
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
            prefix = page_text[max(0, match.start() - 16) : match.start()]
            if re.search(r"\d+(?:\.\d+)?\s*(?:[xX*×]|\\times)\s*$", prefix):
                # The exponent belongs to an already matched scientific value
                # such as ``1.2 x 10^-4 G0``. Re-emitting it as 10^-4 G0 would
                # create a second, false conductance measurement.
                continue
            exponent = to_float(match.group("exponent"))
            value = 10 ** exponent
            raw = match.group(0)
            note = ""
            if value > 1.0 and exponent > 0 and re.search(r"10\s", raw):
                value = 10 ** (-exponent)
                note = "PDF 文本层疑似丢失指数负号；已按负指数重算，请核对原文。"
            candidates.append(
                add_span(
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
                add_span(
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
                add_span(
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
                add_span(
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
                add_span(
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
                add_span(
                    match.start(),
                    match.end(),
                    match.group(0),
                    unit,
                    convert_to_g0(value, unit),
                    "conductance_unit",
                )
            )
        page_candidates = [
            item for item in candidates if item.page == page_index + 1
        ]
        for item in find_shared_unit_lists(page_text):
            start = int(item["start"])
            end = int(item["end"])
            if any(
                start < int(candidate._page_end) + 12
                and end > int(candidate._page_start)
                for candidate in page_candidates
            ):
                continue
            value = float(item["value"])
            raw = str(item["raw"])
            if _is_generic_or_range_match(
                page_text,
                start,
                end,
                raw,
                value,
            ):
                continue
            candidate = add_span(
                start,
                end,
                raw,
                str(item["unit"]),
                value,
                "shared_unit_list",
            )
            candidates.append(candidate)
            page_candidates.append(candidate)

    unique: dict[tuple[str, ...], Candidate] = {}
    for candidate in candidates:
        unique.setdefault(candidate.key(), candidate)
    deduped = _deduplicate_equivalent_candidates(list(unique.values()), prepared_pages)
    return sorted(deduped, key=lambda item: (item.paper_id, item.page, -item.confidence))


_EQUIVALENT_GAP_RE = re.compile(r"^[\s,;:()\[\]{}~≈]*$")
_G0_UNIT_KEYS = {"g0", "g_0", "g&#8320;", "g₀"}


def _value_priority(candidate: Candidate) -> tuple[int, float, int]:
    if candidate.match_kind in {"scientific_g0", "power_g0", "direct_g0"}:
        kind = 6
    elif candidate.reported_unit.lower() in _G0_UNIT_KEYS:
        kind = 5
    elif candidate.match_kind == "log_g0":
        kind = 4
    elif candidate.match_kind == "siemens":
        kind = 3
    elif candidate.match_kind == "conductance_unit":
        kind = 2
    else:
        kind = 1
    return (kind, float(candidate.confidence or 0.0), -int(candidate.page or 0))


def _values_equivalent(left: Candidate, right: Candidate) -> bool:
    try:
        a = float(left.conductance_G0)
        b = float(right.conductance_G0)
    except (TypeError, ValueError):
        return False
    if a <= 0 or b <= 0:
        return False
    return abs(a - b) <= max(a, b) * 0.06


def _deduplicate_equivalent_candidates(
    candidates: list[Candidate],
    pages: list[str],
) -> list[Candidate]:
    """Merge a G0 value and its equivalent nS/µS representation.

    Only values within the same paper/page/label, close in the source text,
    and separated by punctuation or a bracket are merged. The G0 record wins
    so the original reported G0 evidence and unit are preserved.
    """
    ordered = sorted(
        candidates,
        key=lambda item: (
            item.paper_id,
            item.page,
            int(getattr(item, "_page_start", 0) or 0),
            int(getattr(item, "_page_end", 0) or 0),
        ),
    )
    kept: list[Candidate] = []
    removed: set[int] = set()
    for index, candidate in enumerate(ordered):
        if index in removed:
            continue
        page_index = int(getattr(candidate, "_page_index", candidate.page - 1))
        page_text = pages[page_index] if 0 <= page_index < len(pages) else ""
        c_start = int(getattr(candidate, "_page_start", 0) or 0)
        c_end = int(getattr(candidate, "_page_end", c_start) or c_start)
        c_label = structures.canonical_label(candidate.molecule_label)
        for other_index in range(index + 1, len(ordered)):
            if other_index in removed:
                continue
            other = ordered[other_index]
            if (other.paper_id, other.page) != (candidate.paper_id, candidate.page):
                continue
            o_label = structures.canonical_label(other.molecule_label)
            if o_label != c_label:
                continue
            o_start = int(getattr(other, "_page_start", 0) or 0)
            o_end = int(getattr(other, "_page_end", o_start) or o_start)
            if o_start - c_end > 80 or c_start - o_end > 80:
                continue
            if not _values_equivalent(candidate, other):
                continue
            gap_start = min(c_end, o_end)
            gap_end = max(c_start, o_start)
            gap = page_text[gap_start:gap_end] if gap_end > gap_start else ""
            if gap and not _EQUIVALENT_GAP_RE.fullmatch(gap):
                continue
            different_unit_family = (
                (candidate.reported_unit.lower() in _G0_UNIT_KEYS)
                != (other.reported_unit.lower() in _G0_UNIT_KEYS)
            )
            overlapping = c_start < o_end and c_end > o_start
            # Independent repeated measurements of the same G0 value are kept.
            # Only overlapping spans or equivalent G0/Siemens representations
            # describe the same reported measurement.
            if not (different_unit_family or overlapping):
                continue
            if _value_priority(other) > _value_priority(candidate):
                # Replace the earlier record in place with the preferred one.
                removed.add(index)
                break
            removed.add(other_index)
    kept = [item for index, item in enumerate(ordered) if index not in removed]
    return kept


_SI_FILENAME_RE = re.compile(
    r"(?:^|[_\-\s])(?:si|s\.i\.|supporting(?:[_\-\s]+info(?:rmation)?)?|"
    r"supp(?:lement(?:ary)?|orting)?(?:[_\-\s]+info(?:rmation)?)?)(?:$|[_\-\s])",
    re.IGNORECASE,
)
_SI_SUFFIX_RE = re.compile(
    r"(?:[_\-\s]+(?:si|s\.i\.|supporting(?:[_\-\s]+info(?:rmation)?)?|"
    r"supp(?:lement(?:ary)?|orting)?(?:[_\-\s]+info(?:rmation)?)?)"
    r"(?:[_\-\s]*\d+)?)+$",
    re.IGNORECASE,
)


def _looks_like_si_document(pdf_path: Path, pages: list[str]) -> bool:
    if _SI_FILENAME_RE.search(pdf_path.stem):
        return True
    return bool(pages) and structures.is_supporting_information(pages)


def _normalized_document_stem(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.casefold())


def _supporting_parent_record(
    si_record: dict[str, object],
    main_records: list[dict[str, object]],
) -> dict[str, object] | None:
    if not main_records:
        return None
    metadata = si_record["metadata"]
    assert isinstance(metadata, dict)
    si_doi = str(metadata.get("doi") or "").strip().casefold()
    if si_doi:
        for record in main_records:
            main_meta = record["metadata"]
            assert isinstance(main_meta, dict)
            if str(main_meta.get("doi") or "").strip().casefold() == si_doi:
                return record

    si_path = si_record["path"]
    assert isinstance(si_path, Path)
    base_stem = _SI_SUFFIX_RE.sub("", si_path.stem).strip(" _-")
    si_norm = _normalized_document_stem(base_stem)
    if si_norm:
        for record in main_records:
            main_path = record["path"]
            assert isinstance(main_path, Path)
            main_norm = _normalized_document_stem(main_path.stem)
            if main_norm and (
                main_norm == si_norm
                or (len(si_norm) >= 5 and si_norm.startswith(main_norm))
                or (len(main_norm) >= 5 and main_norm.startswith(si_norm))
            ):
                return record
    if len(main_records) == 1:
        return main_records[0]
    return None


def _emit_progress(
    progress: Callable[[str, dict[str, object]], None] | None,
    event: str,
    payload: dict[str, object],
) -> None:
    if progress is not None:
        progress(event, payload)


def _apply_name_map_to_candidates(
    candidates: Iterable[Candidate],
    name_maps: dict[str, dict[str, str]],
) -> None:
    for candidate in candidates:
        label = (
            structures.display_label(candidate.molecule_label)
            if candidate.molecule_label
            else ""
        )
        if label:
            candidate.molecule_label = label
        mapping = name_maps.get(candidate.paper_id, {})
        standard = structures.resolve_standard_name(
            candidate.molecule_label,
            mapping,
            candidate.molecule_name,
        )
        if standard:
            candidate.standard_name = standard
            if not candidate.molecule_name:
                candidate.molecule_name = standard


def _extract_documents(
    pdf_dir: Path,
    manifest: dict[str, dict[str, str]],
    min_confidence: float = 0.0,
    progress: Callable[[str, dict[str, object]], None] | None = None,
) -> CorpusExtraction:
    candidates: list[Candidate] = []
    coverage: list[dict[str, str]] = []
    relevance_rows: list[PaperRelevance] = []
    pages_by_paper: dict[str, list[str]] = {}
    metadata_by_paper: dict[str, dict[str, str]] = {}
    name_maps: dict[str, dict[str, str]] = {}
    si_name_maps: dict[str, dict[str, str]] = {}
    si_pages_by_paper: dict[str, list[str]] = {}

    pdf_paths = sorted(pdf_dir.rglob("*.pdf"))
    if not pdf_paths:
        raise SystemExit(f"No PDF files found under: {pdf_dir}")

    records: list[dict[str, object]] = []
    for pdf_path in pdf_paths:
        try:
            pages = extract_pdf_pages(pdf_path)
        except RuntimeError as exc:
            print(f"[WARN] could not read {pdf_path.name}: {exc} (marked as no_text_layer)", file=sys.stderr)
            pages = []
        records.append(
            {
                "path": pdf_path,
                "pages": pages,
                "metadata": metadata_for(pdf_path, pages, manifest),
                "is_si": _looks_like_si_document(pdf_path, pages),
            }
        )

    main_records = [record for record in records if not record["is_si"]]
    si_records = [record for record in records if record["is_si"]]
    paired_si: dict[str, list[dict[str, object]]] = {}
    unpaired_si: list[dict[str, object]] = []
    for record in si_records:
        parent = _supporting_parent_record(record, main_records)
        if parent is None:
            unpaired_si.append(record)
            continue
        parent_meta = parent["metadata"]
        assert isinstance(parent_meta, dict)
        paired_si.setdefault(str(parent_meta["paper_id"]), []).append(record)

    process_records = sorted(
        [*main_records, *unpaired_si],
        key=lambda item: str(item["path"]),
    )
    _emit_progress(progress, "start", {"papers": len(process_records)})

    for record in process_records:
        pdf_path = record["path"]
        assert isinstance(pdf_path, Path)
        pages = record["pages"]
        assert isinstance(pages, list)
        metadata = record["metadata"]
        assert isinstance(metadata, dict)
        is_unpaired_si = bool(record["is_si"])
        _emit_progress(
            progress,
            "paper_start",
            {
                "paper_id": metadata["paper_id"],
                "file_name": pdf_path.name,
                "title": metadata["title"],
                "journal": metadata["journal"],
                "year": metadata["year"],
                "pages": len(pages),
            },
        )

        if is_unpaired_si:
            coverage.append(
                {
                    "paper_id": metadata["paper_id"],
                    "file_name": pdf_path.name,
                    "pages": str(len(pages)),
                    "candidate_rows": "0",
                    "status": "unpaired_supporting_information",
                    "notes": "Supporting Information could not be matched to a main article.",
                }
            )
            _emit_progress(
                progress,
                "paper_done",
                {
                    "paper_id": metadata["paper_id"],
                    "pages": len(pages),
                    "candidates": 0,
                    "status": "unpaired_supporting_information",
                    "relevance": "supporting_information",
                },
            )
            continue

        if not pages:
            print(f"[WARN] no text layer: {pdf_path}", file=sys.stderr)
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
            _emit_progress(
                progress,
                "paper_done",
                {
                    "paper_id": metadata["paper_id"],
                    "pages": 0,
                    "candidates": 0,
                    "status": "no_text_layer",
                    "relevance": "unrelated",
                },
            )
            continue

        pages_by_paper[metadata["paper_id"]] = pages
        metadata_by_paper[metadata["paper_id"]] = metadata
        name_maps[metadata["paper_id"]] = structures.extract_name_map(pages)

        # 第一步：先判断论文是否与分子电导相关。不相关则跳过数值提取。
        relevance = judge_relevance(pages, metadata)
        relevance_rows.append(relevance)
        _emit_progress(
            progress,
            "relevance",
            {
                "paper_id": metadata["paper_id"],
                "relevance": relevance.relevance,
                "score": relevance.relevance_score,
                "matched_signals": relevance.matched_signals,
                "negative_signals": relevance.negative_signals,
                "evidence_page": relevance.evidence_page,
            },
        )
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
            _emit_progress(
                progress,
                "paper_done",
                {
                    "paper_id": metadata["paper_id"],
                    "pages": len(pages),
                    "candidates": 0,
                    "status": "skipped_unrelated",
                    "relevance": "unrelated",
                },
            )
            continue

        for page_index, page_text in enumerate(pages, start=1):
            _emit_progress(
                progress,
                "page",
                {
                    "paper_id": metadata["paper_id"],
                    "page": page_index,
                    "total_pages": len(pages),
                    "chars": len(page_text),
                    "preview": clean_text(page_text)[:240],
                },
            )

        found = find_candidates(pages, metadata)
        found = [item for item in found if item.confidence >= min_confidence]
        _apply_name_map_to_candidates(found, name_maps)
        candidates.extend(found)

        hits_by_page: dict[int, list[Candidate]] = {}
        for item in found:
            hits_by_page.setdefault(item.page, []).append(item)
        for page_index in range(1, len(pages) + 1):
            hits = hits_by_page.get(page_index, [])
            if not hits:
                continue
            _emit_progress(
                progress,
                "hits",
                {
                    "paper_id": metadata["paper_id"],
                    "page": page_index,
                    "count": len(hits),
                    "samples": [
                        {
                            "molecule_label": item.molecule_label,
                            "conductance_as_reported": item.conductance_as_reported,
                            "conductance_G0": item.conductance_G0,
                            "reported_unit": item.reported_unit,
                            "match_kind": item.match_kind,
                            "confidence": item.confidence,
                            "evidence_quote": item.evidence_quote[:200],
                        }
                        for item in hits[:4]
                    ],
                },
            )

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
        _emit_progress(
            progress,
            "paper_done",
            {
                "paper_id": metadata["paper_id"],
                "pages": len(pages),
                "candidates": len(found),
                "status": status,
                "relevance": relevance.relevance,
            },
        )

    for parent_id, si_record_list in paired_si.items():
        for index, record in enumerate(si_record_list, start=1):
            pdf_path = record["path"]
            assert isinstance(pdf_path, Path)
            pages = record["pages"]
            assert isinstance(pages, list)
            if pages:
                si_pages_by_paper.setdefault(parent_id, []).extend(pages)
                si_map = structures.extract_si_name_map(pages)
                if si_map:
                    existing = si_name_maps.setdefault(parent_id, {})
                    for label, name in si_map.items():
                        existing.setdefault(structures.canonical_label(label), name)
            coverage.append(
                {
                    "paper_id": f"{parent_id}#SI-{index}",
                    "file_name": pdf_path.name,
                    "pages": str(len(pages)),
                    "candidate_rows": "0",
                    "status": "supporting_information",
                    "notes": f"Paired with main article {parent_id}; used only to enrich existing molecule labels.",
                }
            )
            _emit_progress(
                progress,
                "si",
                {
                    "paper_id": parent_id,
                    "file_name": pdf_path.name,
                    "pages": len(pages),
                },
            )

    return CorpusExtraction(
        candidates=candidates,
        coverage=coverage,
        relevance=relevance_rows,
        pages_by_paper=pages_by_paper,
        metadata_by_paper=metadata_by_paper,
        name_maps=name_maps,
        si_name_maps=si_name_maps,
        si_pages_by_paper=si_pages_by_paper,
    )


def extract_pdfs(
    pdf_dir: Path,
    manifest: dict[str, dict[str, str]],
    min_confidence: float = 0.0,
) -> tuple[list[Candidate], list[dict[str, str]], list[PaperRelevance]]:
    """Backward-compatible wrapper around the shared document extraction."""
    corpus = _extract_documents(
        pdf_dir=pdf_dir,
        manifest=manifest,
        min_confidence=min_confidence,
    )
    return corpus.candidates, corpus.coverage, corpus.relevance


def run_extraction_workflow(
    pdf_dir: Path,
    manifest: dict[str, dict[str, str]],
    min_confidence: float = 0.0,
    *,
    resolver: structures.PubChemResolver | None = None,
    download_images: bool = False,
    progress: Callable[[str, dict[str, object]], None] | None = None,
    structure_overrides_path: Path | None = None,
) -> ExtractionResult:
    """Run one extraction workflow and return all six linked output tables."""
    corpus = _extract_documents(
        pdf_dir=pdf_dir,
        manifest=manifest,
        min_confidence=min_confidence,
        progress=progress,
    )
    candidates = corpus.candidates
    molecules = summarize_molecules(candidates, corpus.name_maps)
    conditions = build_condition_rows(candidates, molecules)

    molecule_dicts = [asdict(item) for item in molecules]
    candidate_dicts = [asdict(item) for item in candidates]
    condition_dicts = [asdict(item) for item in conditions]
    structure_rows = structures.resolve_structure_rows(
        molecules,
        pages_by_paper=corpus.pages_by_paper,
        metadata_by_paper=corpus.metadata_by_paper,
        name_maps=corpus.name_maps,
        resolver=resolver,
        download_images=download_images,
        si_name_maps=corpus.si_name_maps,
        si_pages_by_paper=corpus.si_pages_by_paper,
    )
    if structure_overrides_path is not None:
        structure_rows = structures.apply_structure_overrides(
            structure_rows,
            structure_overrides_path,
            resolver=resolver,
            download_images=download_images,
        )
    molecules_out, candidates_out, conditions_out, structures_out = (
        structures.sync_structure_to_tables(
            structure_rows,
            molecule_dicts,
            candidate_dicts,
            condition_dicts,
        )
    )
    relevance_dicts = [asdict(item) for item in corpus.relevance]
    _emit_progress(
        progress,
        "linked",
        {
            "candidates": len(candidates_out),
            "molecules": len(molecules_out),
            "conditions": len(conditions_out),
            "structures": len(structures_out),
        },
    )
    return ExtractionResult(
        candidates=candidates_out,
        molecules=molecules_out,
        conditions=conditions_out,
        structures=structures_out,
        coverage=corpus.coverage,
        relevance=relevance_dicts,
    )


def _output_row(row: object) -> dict[str, object]:
    """Convert a dataclass or mapping row into a CSV/Excel-friendly mapping."""
    if isinstance(row, dict):
        return dict(row)
    if hasattr(row, "__dataclass_fields__"):
        return asdict(row)
    return dict(vars(row))


def write_coverage(rows: Iterable[object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=COVERAGE_FIELDS,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            values = _output_row(row)
            writer.writerow({name: values.get(name, "") for name in COVERAGE_FIELDS})


def write_csv(candidates: Iterable[object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FIELDNAMES,
            lineterminator="\n",
        )
        writer.writeheader()
        for candidate in candidates:
            values = _output_row(candidate)
            writer.writerow({name: values.get(name, "") for name in FIELDNAMES})


def write_molecules(rows: Iterable[object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MOLECULE_FIELDNAMES,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            values = _output_row(row)
            writer.writerow({name: values.get(name, "") for name in MOLECULE_FIELDNAMES})


def write_conditions(rows: Iterable[object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=CONDITION_FIELDNAMES,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            values = _output_row(row)
            writer.writerow({name: values.get(name, "") for name in CONDITION_FIELDNAMES})


def write_relevance(rows: Iterable[object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=RELEVANCE_FIELDNAMES,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            values = _output_row(row)
            writer.writerow({name: values.get(name, "") for name in RELEVANCE_FIELDNAMES})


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
    candidates: Iterable[object],
    output_path: Path,
    relevance: Iterable[object] | None = None,
    molecules: Iterable[object] | None = None,
    coverage: Iterable[object] | None = None,
    conditions: Iterable[object] | None = None,
    structures: Iterable[object] | None = None,
) -> None:
    """写出多工作表 Excel。

    工作表顺序：分子电导汇总 → 提取结果 → 逐值实验条件 → 分子结构 →
    论文相关性 → 覆盖情况 → 字段说明。未传入新表时保持旧五页布局。
    """
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except Exception as exc:  # pragma: no cover - depends on local environment
        raise RuntimeError("openpyxl is not installed; rerun with --out only or install openpyxl") from exc

    try:
        from openpyxl.drawing.image import Image as XLImage
    except Exception:  # pragma: no cover - Pillow is optional for image embedding
        XLImage = None  # type: ignore[assignment,misc]

    workbook = Workbook()
    header_fill = PatternFill("solid", fgColor="D9EAF7")
    header_font = Font(bold=True)

    def add_data_sheet(
        title: str,
        fieldnames: list[str],
        rows: Iterable[object],
        widths: dict[str, int],
        image_field: str = "",
    ) -> None:
        sheet = workbook.create_sheet(title=title)
        sheet.append(list(fieldnames))
        row_list = [_output_row(row) for row in rows]
        for row in row_list:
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
        if image_field and image_field in fieldnames:
            image_column = get_column_letter(fieldnames.index(image_field) + 1)
            sheet.column_dimensions[image_column].width = max(
                sheet.column_dimensions[image_column].width or 0, 16
            )
            if XLImage is None:
                return
            for row_index, row in enumerate(row_list, start=2):
                public_path = safe_structure_image(
                    str(row.get(image_field) or "")
                )
                if not public_path:
                    continue
                image_path = (WORKSPACE_ROOT / public_path).resolve()
                try:
                    if not is_valid_png(image_path):
                        continue
                    image = XLImage(str(image_path))
                    image.width = 84
                    image.height = 84
                    sheet.add_image(image, f"{image_column}{row_index}")
                    sheet.row_dimensions[row_index].height = 72
                except Exception:  # noqa: BLE001 - one bad image must not block Excel
                    continue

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
    condition_list = list(conditions) if conditions is not None else []
    structure_list = list(structures) if structures is not None else []
    if molecule_list:
        add_data_sheet(
            "分子电导汇总",
            MOLECULE_FIELDNAMES,
            molecule_list,
            MOLECULE_WIDTHS,
        )
    add_data_sheet("提取结果", FIELDNAMES, candidates, CANDIDATE_WIDTHS)
    if conditions is not None:
        add_data_sheet(
            "逐值实验条件",
            CONDITION_FIELDNAMES,
            condition_list,
            {},
        )
    if structures is not None:
        add_data_sheet(
            "分子结构",
            STRUCTURE_FIELDNAMES,
            structure_list,
            {},
            image_field="structure_image",
        )
    if relevance is not None:
        add_data_sheet(
            "论文相关性",
            RELEVANCE_FIELDNAMES,
            relevance,
            RELEVANCE_WIDTHS,
        )
    if coverage is not None:
        add_data_sheet("覆盖情况", COVERAGE_FIELDS, coverage, {})
    combined_notes = dict(FIELD_NOTES)
    if molecule_list:
        combined_notes.update(MOLECULE_FIELD_NOTES)
    if conditions is not None:
        combined_notes.update(CONDITION_FIELD_NOTES)
    if structures is not None:
        combined_notes.update(STRUCTURE_FIELD_NOTES)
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
    resolver = None
    if not getattr(args, "no_pubchem", False):
        resolver = structures.PubChemResolver(
            PUBCHEM_CACHE_PATH,
            STRUCTURE_IMAGE_DIR,
        )
    result = run_extraction_workflow(
        pdf_dir=pdf_dir,
        manifest=load_manifest(manifest_path),
        min_confidence=args.min_confidence,
        resolver=resolver,
        download_images=not getattr(args, "no_structure_images", False),
        structure_overrides_path=Path(
            getattr(args, "structure_overrides", "outputs/structure_overrides.json")
        ),
    )
    write_csv(result.candidates, Path(args.out))
    print(f"[OK] CSV: {args.out} ({len(result.candidates)} rows)")
    coverage_path = Path(args.coverage_out)
    write_coverage(result.coverage, coverage_path)
    print(f"[OK] Coverage: {coverage_path} ({len(result.coverage)} papers)")
    write_molecules(result.molecules, Path(args.molecules_out))
    print(f"[OK] Molecules: {args.molecules_out} ({len(result.molecules)} rows)")
    conditions_path = Path(
        getattr(args, "conditions_out", "outputs/value_conditions.csv")
    )
    write_conditions(result.conditions, conditions_path)
    print(f"[OK] Conditions: {conditions_path} ({len(result.conditions)} rows)")
    structures_path = Path(
        getattr(args, "structures_out", "outputs/molecule_structures.csv")
    )
    structures.write_structures(result.structures, structures_path)
    print(f"[OK] Structures: {structures_path} ({len(result.structures)} rows)")
    write_relevance(result.relevance, Path(args.relevance_out))
    print(f"[OK] Relevance: {args.relevance_out} ({len(result.relevance)} papers)")
    if args.xlsx:
        write_xlsx(
            result.candidates,
            Path(args.xlsx),
            relevance=result.relevance,
            molecules=result.molecules,
            coverage=result.coverage,
            conditions=result.conditions,
            structures=result.structures,
        )
        print(
            f"[OK] XLSX: {args.xlsx} ({len(result.candidates)} rows, "
            f"{len(result.molecules)} molecules, {len(result.conditions)} conditions)"
        )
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
    extract_parser.add_argument(
        "--conditions-out",
        default="outputs/value_conditions.csv",
        help="CSV with one experiment-condition row per valid conductance value.",
    )
    extract_parser.add_argument(
        "--structures-out",
        default="outputs/molecule_structures.csv",
        help="CSV with digitized names, identifiers, and cached structure images.",
    )
    extract_parser.add_argument(
        "--structure-overrides",
        default="outputs/structure_overrides.json",
        help="Optional JSON file with manual structure/name corrections.",
    )
    extract_parser.add_argument(
        "--no-pubchem",
        action="store_true",
        help="Disable PubChem network lookups; keep SI and verified aliases.",
    )
    extract_parser.add_argument(
        "--no-structure-images",
        action="store_true",
        help="Resolve PubChem identifiers but do not download structure PNGs.",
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
