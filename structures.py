#!/usr/bin/env python3
"""Chemical name extraction and optional PubChem structure enrichment.

The extractor works fully offline for names found in the PDF. PubChem is only
queried when a complete chemical name is available, and every successful or
definitive negative lookup is cached locally.
"""

from __future__ import annotations

import json
import hashlib
import re
import struct
import urllib.error
import urllib.parse
import urllib.request
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable


PUBCHEM_PROPERTY_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/"
    "Title,IUPACName,MolecularFormula,MolecularWeight,IsomericSMILES,SMILES,"
    "CanonicalSMILES,ConnectivitySMILES,InChIKey/JSON"
)
PUBCHEM_CID_PROPERTY_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
    "Title,IUPACName,MolecularFormula,MolecularWeight,IsomericSMILES,SMILES,"
    "CanonicalSMILES,ConnectivitySMILES,InChIKey/JSON"
)
PUBCHEM_IMAGE_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/PNG"
    "?record_type=2d&image_size=300x300"
)
USER_AGENT = "Agent1ChemicalExtraction/1.0 (local academic research tool)"

# Verified aliases used when a PDF gives only a shorthand in the main text and
# the full name is in an SI file that is not present in the local corpus.
KNOWN_NAMES = {
    "bdt": "1,4-benzenedithiol",
    "c6dt": "1,6-hexanedithiol",
    "bipy": "4,4'-bipyridine",
    "bipyridine-au": "4,4'-bipyridine",
    "bipyridine-gold": "4,4'-bipyridine",
    "aq-1": "2,6-Bis(pyridin-4-ylethynyl)anthracene-9,10-dione",
    "aq1": "2,6-Bis(pyridin-4-ylethynyl)anthracene-9,10-dione",
    "aq-2": "2,6-Bis[4-(acetylsulfanyl)phenylethynyl]anthracene-9,10-dione",
    "aq2": "2,6-Bis[4-(acetylsulfanyl)phenylethynyl]anthracene-9,10-dione",
    "bipy-me2+": "1,1'-dimethyl-4,4'-bipyridinium",
    "bipyme2+": "1,1'-dimethyl-4,4'-bipyridinium",
    "bipy-me•+": "1,1'-dimethyl-4,4'-bipyridin-1-ium",
    "bipyme•+": "1,1'-dimethyl-4,4'-bipyridin-1-ium",
    "bipy-me2pf6": "1,1'-dimethyl-4,4'-bipyridinium bis(hexafluorophosphate)",
    "bipy-me•2pf6": "1,1'-dimethyl-4,4'-bipyridinium bis(hexafluorophosphate)",
    "bipy-bn2+": "1,1'-dibenzyl-4,4'-bipyridinium",
    "bipy-bn•2pf6": "1,1'-dibenzyl-4,4'-bipyridinium bis(hexafluorophosphate)",
    "bipy-smebn•2pf6": (
        "1,1'-bis[4-(methylsulfanyl)benzyl]-4,4'-bipyridinium "
        "bis(hexafluorophosphate)"
    ),
    "bipy-smebn2+": "1,1'-bis[4-(methylsulfanyl)benzyl]-4,4'-bipyridinium",
    "bipy-sphbn•2pf6": (
        "1,1'-bis[4-(phenylsulfanyl)benzyl]-4,4'-bipyridinium "
        "bis(hexafluorophosphate)"
    ),
    "bipy-sphbn2+": "1,1'-bis[4-(phenylsulfanyl)benzyl]-4,4'-bipyridinium",
    "bipy-et2+": "1,1'-diethyl-4,4'-bipyridinium",
    "bipy-npr2+": "1,1'-di-n-propyl-4,4'-bipyridinium",
    "bipy-ipr2+": "1,1'-diisopropyl-4,4'-bipyridinium",
    "bipy-ada2+": "1,1'-diadamantyl-4,4'-bipyridinium",
    "ptp": "4-(phenylthio)pyridine",
    "4f2py": "tetrafluorodipyridyl-di(thioaryl)benzene",
    "htb": "hexa(thioaryl)benzene",
    "htb-nh2": "1-(amino)hexa(thioaryl)benzene",
    "htbnh2": "1-(amino)hexa(thioaryl)benzene",
    "htb-2py": "dipyridinyl-hexa(thioaryl)benzene derivative",
    "[1]staffane": "thiomethyl-terminated [1]staffane",
    "1staffane": "thiomethyl-terminated [1]staffane",
    "[2]staffane": "thiomethyl-terminated [2]staffane",
    "2staffane": "thiomethyl-terminated [2]staffane",
    "[3]staffane": "thiomethyl-terminated [3]staffane",
    "3staffane": "thiomethyl-terminated [3]staffane",
    "[4]staffane": "thiomethyl-terminated [4]staffane",
    "4staffane": "thiomethyl-terminated [4]staffane",
    "[5]staffane": "thiomethyl-terminated [5]staffane",
    "5staffane": "thiomethyl-terminated [5]staffane",
}

# Display spellings used in the UI and Excel. Dictionary lookup still uses
# canonical_label(), but readers should see the paper-style label rather than a
# case-folded lookup key.
KNOWN_LABEL_DISPLAY = {
    "bdt": "BDT",
    "c6dt": "C6DT",
    "bipy": "BIPY",
    "bipy-me2+": "BIPY-Me2+",
    "bipyme2+": "BIPY-Me2+",
    "bipy-me•+": "BIPY-Me•+",
    "bipyme•+": "BIPY-Me•+",
    "bipy-me•2pf6": "BIPY-Me•2PF6",
    "bipy-bn2+": "BIPY-Bn2+",
    "bipy-bn•2pf6": "BIPY-Bn•2PF6",
    "bipy-smebn2+": "BIPY-SMeBn2+",
    "bipy-smebn•2pf6": "BIPY-SMeBn•2PF6",
    "bipy-sphbn2+": "BIPY-SPhBn2+",
    "bipy-sphbn•2pf6": "BIPY-SPhBn•2PF6",
    "bipy-et2+": "BIPY-Et2+",
    "bipy-npr2+": "BIPY-nPr2+",
    "bipy-ipr2+": "BIPY-iPr2+",
    "bipy-ada2+": "BIPY-Ada2+",
    "aq-1": "AQ-1",
    "aq1": "AQ-1",
    "aq-2": "AQ-2",
    "aq2": "AQ-2",
    "htb-2py": "HTB-2Py",
    "htb-nh2": "HTB-NH2",
    "htbnh2": "HTB-NH2",
    "4f2py": "4F2Py",
    "ptp": "PTP",
    "2,4-tp-sac": "2,4-TP-SAc",
    "2,5-tp-sac": "2,5-TP-SAc",
    "2,4-tp-sme": "2,4-TP-SMe",
    "2,5-tp-sme": "2,5-TP-SMe",
}

# Explicit identity aliases only. Do not turn bare numbers into staffanes:
# "compound 1" remains compound 1, while "staffane 1" is its own family.
LABEL_CANONICAL_ALIASES = {
    "auc6dt-au": "c6dt",
    "au-c6dt-au": "c6dt",
    "au1,6-c6dt-au": "c6dt",
    "bipyridine-au": "bipy",
    "bipyridine-gold": "bipy",
    **{
        alias: f"{number}staffane"
        for number in range(1, 10)
        for alias in (f"staffane{number}", f"[{number}]staffane")
    },
}

CHEMICAL_WORDS_RE = re.compile(
    r"benzene|bipyrid|pyrid|anthrac|anthraquin|dione|thiol|sulfanyl|amine|"
    r"amino|acid|carboxyl|phenyl|phenylene|ethynyl|alkane|staffane|viologen|"
    r"biphenyl|terphenyl|fluorene|porphyrin|fullerene|thiophene|pyrazine|"
    r"quinone|pyridinium|sulfide|sulfone|oxazole|thiazole",
    re.IGNORECASE,
)
# A few paper-local labels are also words used in ordinary chemical prose.
# Keep this list deliberately explicit so arbitrary chemical names do not
# become molecule labels just because they appear in parentheses.
BARE_LABEL_ALLOWLIST = {"staffane"}
NON_NAME_RE = re.compile(
    r"supporting\s+information|experimental\s+details|synthetic\s+procedures|"
    r"general\s+experimental|materials?\s+and\s+methods?|^\s*(?:abstract|introduction|"
    r"results|discussion|conclusions?|methods|references|acknowledg|author\s+contribution)\b|"
    r"\b(?:monolayer|film|spectrum|spectra|table|figure|caption|counts|histogram|"
    r"calculation|simulation|theoretical|predicted|experimental\s+section)\b",
    re.IGNORECASE,
)
LABEL_RE = re.compile(
    r"\(\s*("
    r"[A-Z][A-Za-z0-9+•.',-]{0,31}|"
    r"\d[0-9A-Za-z+•.',-]*[A-Za-z][A-Za-z0-9+•.',-]{0,30}|"
    r"\d+[A-Za-z]?"
    r")\s*\)"
)
LABEL_STOPWORDS = {
    "co",
    "cps",
    "dft",
    "i-v",
    "iv",
    "nmr",
    "sers",
    "si",
    "stm",
    "xps",
    "dqi",
    "peia",
}
INTERNAL_LABEL_TOKENS = {
    "bf4",
    "br",
    "ch3",
    "cl",
    "cn",
    "cooh",
    "f",
    "i",
    "nh2",
    "oh",
    "pf6",
    "scn",
}


def _literal_label_key(value: str) -> str:
    """Normalize typography and whitespace without merging aliases."""
    text = str(value or "").strip()
    text = text.replace("’", "'").replace("‘", "'")
    text = text.replace("‐", "-").replace("‑", "-").replace("‒", "-")
    text = text.replace("–", "-").replace("—", "-").replace("−", "-")
    text = text.replace("\u00ad", "").replace("•", "•")
    text = re.sub(r"\s+", "", text)
    return text.casefold()


def canonical_label(value: str) -> str:
    """Return the shared molecular identity for a paper-local label."""
    literal = _literal_label_key(value)
    return LABEL_CANONICAL_ALIASES.get(literal, literal)


def known_standard_name(label: str) -> str:
    literal = _literal_label_key(label)
    if literal in KNOWN_NAMES:
        return KNOWN_NAMES[literal]
    key = canonical_label(label)
    if key in KNOWN_NAMES:
        return KNOWN_NAMES[key]
    # PDF text layers often lose a hyphen in shorthand names (BIPYSMeBn2+).
    # Prefer the longest known alias so BIPY never shadows a substituted label.
    for alias in sorted(KNOWN_NAMES, key=len, reverse=True):
        if not _is_label_key(alias):
            continue
        if _label_match_pattern(alias).fullmatch(str(label or "").strip()):
            return KNOWN_NAMES[alias]
    return ""


def normalize_structure_source(value: str) -> str:
    """Return the public structure-source vocabulary used by every output."""
    source = str(value or "").strip().lower()
    if source == "pubchem":
        return "pubchem"
    if source in {"si_name", "supporting_information", "si"}:
        return "si_name"
    if source in {"manual_override", "manual", "override"}:
        return "manual_override"
    if source in {"paper_name", "paper"}:
        return "paper_name"
    return "unresolved"


SI_TEXT_RE = re.compile(
    r"supporting\s+information|supplementary\s+(?:information|materials?|data)|"
    r"(?:^|\n)\s*>\s*SI\s*<\s*(?:\n|$)|\bsupporting\b",
    re.IGNORECASE,
)


def is_supporting_information(pages: str | Iterable[str]) -> bool:
    """Return whether the given text looks like Supporting Information."""
    if isinstance(pages, str):
        text = pages
    else:
        text = "\n".join(str(page or "") for page in pages)
    head = text[:1500]
    if re.search(r">\s*SI\s*<", text[:15000], re.IGNORECASE):
        return True
    # A main article often cites "Supporting Information" deep in its body, so
    # require the indicator near the beginning of the document.
    return bool(SI_TEXT_RE.search(head))


def extract_si_name_map(pages: str | Iterable[str]) -> dict[str, str]:
    """Extract names from SI pages for enrichment of already-known molecules."""
    page_list = [pages] if isinstance(pages, str) else list(pages)
    return extract_name_map(page_list)


def merge_name_maps(
    main_map: dict[str, str],
    si_map: dict[str, str],
    allowed_labels: Iterable[str] | None = None,
) -> dict[str, str]:
    """Merge SI names without allowing SI-only molecules into the main paper."""
    merged = dict(main_map or {})
    if si_map:
        allowed = (
            {canonical_label(label) for label in allowed_labels if canonical_label(label)}
            if allowed_labels is not None
            else None
        )
        for label, name in si_map.items():
            key = canonical_label(label)
            if allowed is not None and key not in allowed:
                continue
            merged.setdefault(key, name)
    return merged


def safe_structure_image(value: str) -> str:
    """Only expose cached PubChem PNGs beneath outputs/structure_images."""
    text = str(value or "").strip().replace("\\", "/")
    match = re.fullmatch(
        r"(?:\./)?outputs/structure_images/pubchem_([0-9]+)\.png",
        text,
    )
    if not match:
        return ""
    return f"outputs/structure_images/pubchem_{match.group(1)}.png"


def _clean_name(value: str) -> str:
    text = str(value or "").replace("\u00ad", "")
    text = text.replace("’", "'").replace("‘", "'")
    text = text.replace("‐", "-").replace("‑", "-").replace("‒", "-")
    text = text.replace("–", "-").replace("—", "-").replace("−", "-")
    # Citation superscripts frequently get glued to a locant in Wiley text
    # layers, for example "4,4'-66bipyridine".
    # In "4,4'- 65 Bipyridine" the line-wrap citation number sits between the
    # locant hyphen and the next chemical-name syllable.
    text = re.sub(r"(?<='-)\s*\d{1,3}\s*(?=[A-Za-z])", "", text)
    text = re.sub(r"-\s+(?=[A-Za-z])", "-", text)
    text = re.sub(r"\s+", " ", text).strip(" ,;:")
    # Remove prose that commonly precedes an inline chemical name.
    text = re.sub(
        r"^(?:here,?\s+)?(?:we\s+)?(?:report|use|used|study|studied|synthesi[sz]e[sd]?|"
        r"investigate[sd]?|measured|prepare[sd]?)\b.*?\bof\s+(?:a|an|the)\s+",
        "",
        text,
        flags=re.IGNORECASE,
    )
    text = re.sub(r"^(?:a|an|the)\s+", "", text, flags=re.IGNORECASE)
    return text.strip(" ,;:")


def _looks_like_chemical_name(value: str) -> bool:
    text = _clean_name(value)
    if len(text) < 6 or len(text) > 220:
        return False
    if NON_NAME_RE.search(text):
        return False
    if text.endswith(".") or re.search(
        r"\b(?:has|have|had|was|were|are|is|than|per|lower|higher|observed|"
        r"between|because|therefore|however|whereas)\b",
        text,
        re.IGNORECASE,
    ):
        return False
    if not CHEMICAL_WORDS_RE.search(text):
        return False
    if not re.search(r"[A-Za-z]", text):
        return False
    if re.search(r"\b(?:the|this|these|those|which|where|while|with|from|into|"
                 r"show|shows|using|measured|reported|adopted|prepared|dissolved|"
                 r"determined|observed|assigned|employed|formed)\b", text, re.I):
        return False
    if text.count("(") != text.count(")") or text.count("[") != text.count("]"):
        return False
    if re.search(r"\)\d+[A-Za-z0-9]", text) or "monolayerof" in text.casefold():
        return False
    structural = 0
    if re.match(r"^\d", text) or re.search(r"\d+[,']\d", text):
        structural += 1
    if CHEMICAL_WORDS_RE.search(text):
        structural += 2
    if re.search(r"[\[\]()]", text):
        structural += 1
    if re.search(r"[A-Za-z]-\d|\d-[A-Za-z]", text):
        structural += 1
    return structural >= 2


def _looks_like_manual_chemical_name(value: str) -> bool:
    """Accept common and IUPAC names explicitly entered by a reviewer.

    Paper-local shorthand still needs a known alias before it is queried.
    Reviewer-entered names may be common names (for example ``benzene`` or
    ``aspirin``) that do not match the conservative automatic-extraction
    vocabulary, so the manual path uses a separate, still prose-safe check.
    """
    text = _clean_name(value)
    if _looks_like_chemical_name(text):
        return True
    if len(text) < 4 or len(text) > 220 or NON_NAME_RE.search(text):
        return False
    if not re.search(r"[A-Za-z]{4,}", text):
        return False
    if re.search(
        r"\b(?:this|that|these|those|which|where|while|with|from|into|show|"
        r"shows|using|measured|reported|prepared|dissolved|determined|observed|"
        r"assigned|employed|formed|because|therefore|however|whereas)\b",
        text,
        re.I,
    ):
        return False
    if text.count("(") != text.count(")") or text.count("[") != text.count("]"):
        return False
    # Short alphanumeric laboratory codes such as S-T1 or HTB-2Py are not
    # complete chemical names. Locanted IUPAC names have already passed the
    # automatic chemical-name check above.
    if re.search(r"\d", text) and not re.search(
        r"\b(?:acid|amine|amide|anhydride|chloride|ester|ether|oxide|"
        r"phosphate|sulfate|sulfide|sulfone|nitrate)\b|"
        r"(?:ol|one|al|oic)\b",
        text,
        re.I,
    ):
        return False
    if (
        " " not in text
        and re.search(r"[A-Z]", text)
        and not re.search(r"[a-z]{3,}", text)
    ):
        return False
    return True


def _is_valid_png_bytes(data: bytes) -> bool:
    """Validate PNG framing and CRCs without requiring Pillow."""
    if len(data) < 33 or data[:8] != b"\x89PNG\r\n\x1a\n":
        return False
    offset = 8
    saw_ihdr = False
    saw_iend = False
    while offset + 12 <= len(data):
        length = struct.unpack(">I", data[offset : offset + 4])[0]
        chunk_type = data[offset + 4 : offset + 8]
        chunk_end = offset + 12 + length
        if chunk_end > len(data):
            return False
        chunk_data = data[offset + 8 : offset + 8 + length]
        stored_crc = struct.unpack(
            ">I", data[offset + 8 + length : chunk_end]
        )[0]
        actual_crc = zlib.crc32(chunk_type + chunk_data) & 0xFFFFFFFF
        if stored_crc != actual_crc:
            return False
        if not saw_ihdr:
            if chunk_type != b"IHDR" or length != 13:
                return False
            saw_ihdr = True
        if chunk_type == b"IEND":
            if length != 0:
                return False
            saw_iend = True
            offset = chunk_end
            break
        offset = chunk_end
    return saw_ihdr and saw_iend and offset == len(data)


def is_valid_png(path: Path) -> bool:
    """Validate PNG framing and CRCs without requiring Pillow."""
    try:
        data = Path(path).read_bytes()
    except OSError:
        return False
    return _is_valid_png_bytes(data)


def _label_from_parenthesis(raw: str) -> str:
    return str(raw or "").strip(" ()")


def _is_label_boundary(raw: str) -> bool:
    """Return whether ``(raw)`` is likely a molecule label, not a counterion."""
    token = _label_from_parenthesis(raw)
    key = canonical_label(token)
    if not token or key in LABEL_STOPWORDS or key in INTERNAL_LABEL_TOKENS:
        return False
    if (
        key not in KNOWN_NAMES
        and re.fullmatch(r"(?:[A-Z][a-z]?\d*){2,}", token)
    ):
        # Formula-like groups such as PF6, BF4, C6H5 are parts of a name.
        return False
    if token.isdigit():
        return len(token) <= 2
    if not _is_label_key(token):
        return False
    # Molecule labels are typically short labels or abbreviated series names;
    # a long capitalized English phrase in parentheses is prose.
    if " " in token and not re.fullmatch(r"[A-Za-z0-9+•.'-]+", token):
        return False
    return True


def _chemical_name_before_label(text: str, end: int) -> str:
    """Recover a possibly line-wrapped chemical name immediately before ``(LABEL)``."""
    # A caption can enumerate compounds as
    # "first chemical name (1), second name (2) and third name (3)".
    # Keep the clause since the previous label / sentence, then remove list
    # connectives. This is deliberately tighter than a fixed character window.
    window = text[max(0, end - 300) : end]
    # Join a word hyphenated across a PDF line break, then fold remaining wraps.
    window = window.replace("\u00ad", "")
    window = re.sub(r"-\s*\n\s*(?=[A-Za-z0-9])", "-", window)
    window = re.sub(r"[ \t]*\n[ \t]*", " ", window)
    window = re.sub(r"[ \t]+", " ", window).strip()

    # Ignore the nearest procedural heading; the chemical name follows it.
    heading = re.search(
        r"(?:Experimental\s+Details\s+and\s+Synthetic\s+Procedures|"
        r"General\s+Experimental\s+Details(?:\s+and\s+Materials)?|"
        r"Supporting\s+Information|Synthetic\s+Procedures|Materials?)\s*[:.]?\s*",
        window,
        re.IGNORECASE,
    )
    if heading:
        window = window[heading.end() :]

    # Keep the last sentence and, when other labels are present, the text after
    # the last closing label parenthesis.
    parts = re.split(r"(?<=[.!?;])\s+", window)
    window = parts[-1] if parts else window
    label_boundary = [
        match for match in LABEL_RE.finditer(window) if _is_label_boundary(match.group(1))
    ]
    if label_boundary:
        window = window[label_boundary[-1].end() :]
    window = re.sub(
        r"^\s*(?:,|;|and|or|plus|[-–—])\s*",
        "",
        window,
        flags=re.IGNORECASE,
    )
    window = re.sub(
        r"^.*?\b(?:of|is|as|for|from|shows?|showed|called|named|"
        r"molecule|compound|derivative|product)\s+(?:a|an|the)?\s*",
        "",
        window,
        flags=re.IGNORECASE,
    )
    window = re.sub(
        r"^(?:we\s+)?(?:report|use|used|study|studied|synthesi[sz]e[sd]?|"
        r"investigate[sd]?|measured|prepare[sd]?)\b.*?\b(?:a|an|the)\s+",
        "",
        window,
        flags=re.IGNORECASE,
    )
    window = re.sub(r"(?<!\d)(\d+,\d+)(?=[A-Za-z])", r"\1-", window)
    return _clean_name(window)


def extract_name_map(pages: list[str]) -> dict[str, str]:
    """Extract ``full chemical name -> (LABEL)`` mappings from paper text."""
    full_text = "\n".join(pages)
    result: dict[str, str] = {}
    searchable = full_text.replace("’", "'").replace("‘", "'")
    for dash in ("‐", "‑", "‒", "–", "—", "−"):
        searchable = searchable.replace(dash, "-")
    searchable = re.sub(r"-\s*\n\s*(?=[A-Za-z0-9])", "-", searchable)
    searchable = re.sub(r"[ \t]+", " ", searchable)
    searchable_lower = searchable.casefold()

    def alias_present(alias: str) -> bool:
        needle = canonical_label(alias).replace("•", "•")
        if len(needle) < 3:
            return False
        if re.fullmatch(r"[a-z0-9]+", needle):
            return re.search(rf"(?<![a-z0-9]){re.escape(needle)}(?![a-z0-9])", searchable_lower) is not None
        compact = re.sub(r"\s+", "", searchable_lower)
        return needle in compact

    # Inline and multi-line forms such as
    # "2,6-Bis[4-(acetylsulfanyl)phenylethynyl]anthracene-9,10-dione (AQ-2)".
    for match in LABEL_RE.finditer(full_text):
        label = _label_from_parenthesis(match.group(1))
        if (
            not label
            or canonical_label(label) in LABEL_STOPWORDS
            or (label.isdigit() and len(label) > 2)
            or not _is_label_key(label)
            or not _is_label_boundary(label)
        ):
            continue
        if label.isdigit():
            after = full_text[match.end() : match.end() + 80]
            # Journal reference entries look like "(14) Mayor, M.; Weber, H. B."
            if re.match(r"\s*[A-Z][A-Za-z'’-]+,\s*[A-Z]\.", after):
                continue
            # Numeric labels are only meaningful with molecular context. They
            # occur either as "compound 1", "molecule 1", "staffane 1" or as
            # the caption form "chemical name (1)".
            before = full_text[max(0, match.start() - 90) : match.start()]
            has_context_cue = re.search(
                r"\b(?:compound|molecule|derivative|staffane|complex|monomer|"
                r"oligomer|dye|product|isomer)\s*$",
                before,
                re.IGNORECASE,
            ) or re.search(
                r"\b(?:compound|molecule|derivative|staffane)\s+" + re.escape(label) + r"\b",
                full_text[max(0, match.start() - 120) : match.end() + 40],
                re.IGNORECASE,
            )
            caption_cue = re.search(
                r"\b(?:Figure|Fig\.|Table|Scheme)\s+S?\d+",
                full_text[max(0, match.start() - 400) : match.start()],
                re.IGNORECASE,
            )
            if not has_context_cue and not caption_cue:
                continue
        name = _chemical_name_before_label(full_text, match.start())
        if _looks_like_chemical_name(name):
            result.setdefault(canonical_label(label), name)

    # Verified aliases are applied only when that alias actually occurs in this
    # paper. This avoids leaking AQ-1/BIPY into unrelated papers.
    for alias, name in KNOWN_NAMES.items():
        if not _is_label_key(alias):
            continue
        if alias_present(alias):
            result[canonical_label(alias)] = name

    # Serial nomenclature in the staffane paper gives a family name rather than
    # repeated IUPAC names. Keep the paper's systematic family description.
    for match in re.finditer(
        r"thiomethyl-terminated\s+\[n\]staffanes\s+(\d+)\s*[–—-]\s*(\d+)",
        full_text,
        re.IGNORECASE,
    ):
        start, end = int(match.group(1)), int(match.group(2))
        if 0 < start <= end <= 99:
            for number in range(start, end + 1):
                result[canonical_label(f"[{number}]staffane")] = (
                    f"thiomethyl-terminated [{number}]staffane"
                )
    return result


def resolve_standard_name(
    label: str,
    name_map: dict[str, str] | None = None,
    molecule_name: str = "",
) -> str:
    mapping = name_map or {}
    for candidate in (label, molecule_name):
        key = canonical_label(candidate)
        if key and mapping.get(key):
            return mapping[key]
        known = known_standard_name(candidate)
        if known:
            return known
    cleaned = _clean_name(molecule_name)
    return cleaned if _looks_like_chemical_name(cleaned) else ""


def _request_json(url: str, timeout: float = 8.0) -> dict:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def _request_bytes(url: str, timeout: float = 12.0) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def _parent_name_candidates(name: str) -> list[str]:
    """Return conservative parent names for PubChem fallback lookups.

    Only formulaic salt/counterion/solvate suffixes are removed.  Stripping a
    substituent from a real IUPAC name would silently attach the structure of a
    different molecule, which is worse than leaving the row unresolved.
    """
    cleaned = _clean_name(name)
    if not cleaned:
        return []
    candidates: list[str] = []

    def add(value: str) -> None:
        value = _clean_name(value)
        key = value.casefold()
        if value and key != cleaned.casefold() and value not in candidates:
            candidates.append(value)

    salt_suffix_re = re.compile(
        r"(?:\s+(?:bis|tris|tetrakis)?\(?(?:hexafluoro(?:phosphate|antimonate)|"
        r"tetrafluoro(?:borate)|chloride|bromide|iodide|bromide|perchlorate|"
        r"trifluoromethanesulfonate|triflate|tosylate)\)?)+$",
        re.IGNORECASE,
    )
    base = salt_suffix_re.sub("", cleaned).strip(" ,;:-")
    add(base)

    compact_salt_re = re.compile(
        r"(?:\s*(?:·|\*)?\s*(?:\d*(?:PF6|BF4|SbF6|Cl|Br|I|OTf|TfO)))+$",
        re.IGNORECASE,
    )
    add(compact_salt_re.sub("", cleaned))

    solvate_re = re.compile(
        r"(?:\s*(?:·|\*)?\s*(?:\d+\s*)?(?:hydrate|H2O|CH2Cl2|CHCl3|toluene|"
        r"acetonitrile|MeCN|ethanol|EtOH|THF))+$",
        re.IGNORECASE,
    )
    add(solvate_re.sub("", cleaned))

    # A trailing parenthetical counterion, for example
    # "compound name (PF6)2", can be removed without touching locants.
    add(re.sub(r"\s*\((?:PF6|BF4|SbF6)\)\s*\d*$", "", cleaned, flags=re.IGNORECASE))
    return candidates


def _normalized_query_name(value: object) -> str:
    text = _clean_name(str(value or "")).casefold()
    return re.sub(r"\s+", " ", text)


def _is_radical_monocation_query(value: object) -> bool:
    query = _normalized_query_name(value)
    return "•+" in query or query.endswith("-1-ium")


def _valid_pubchem_record(record: object, query_name: str = "") -> bool:
    """Reject stale, mismatched, and chemically implausible PubChem cache rows."""
    if not isinstance(record, dict):
        return False
    status = str(record.get("status") or "")
    if status not in {"ok", "not_found"}:
        return False

    stored_query = str(record.get("query_name") or "").strip()
    expected_query = str(query_name or stored_query).strip()
    if query_name and stored_query:
        if _normalized_query_name(stored_query) != _normalized_query_name(query_name):
            return False

    if status == "not_found":
        return not str(record.get("pubchem_cid") or "").strip()

    cid = str(record.get("pubchem_cid") or "").strip()
    if not cid.isdigit():
        return False

    # Radical monocations are commonly fuzzy-matched to the parent dication
    # (for example BIPY-Me•+ -> Paraquat). Never accept that structure.
    if _is_radical_monocation_query(expected_query or stored_query):
        formula = str(record.get("molecular_formula") or "")
        title = str(record.get("pubchem_title") or "").casefold()
        smiles = str(record.get("smiles") or "")
        if "+2" in formula or "paraquat" in title or len(re.findall(r"\[N\+\]", smiles)) >= 2:
            return False
    return True


class PubChemResolver:
    """Resolve chemical names against PubChem with a persistent JSON cache."""

    def __init__(
        self,
        cache_path: Path,
        image_dir: Path,
        json_fetcher: Callable[[str], dict] | None = None,
        bytes_fetcher: Callable[[str], bytes] | None = None,
        timeout: float = 8.0,
    ) -> None:
        self.cache_path = Path(cache_path)
        self.image_dir = Path(image_dir)
        self._json_fetcher = json_fetcher or (lambda url: _request_json(url, timeout=timeout))
        self._bytes_fetcher = bytes_fetcher or (lambda url: _request_bytes(url, timeout=max(timeout, 12.0)))
        self._cache: dict[str, dict] | None = None

    def _load_cache(self) -> dict[str, dict]:
        if self._cache is not None:
            return self._cache
        try:
            data = json.loads(self.cache_path.read_text(encoding="utf-8"))
            raw = data if isinstance(data, dict) else {}
            cleaned: dict[str, dict] = {}
            removed = False
            for key, value in raw.items():
                key_text = str(key)
                query_name = (
                    f"CID {key_text.split(':', 1)[1]}"
                    if key_text.casefold().startswith("cid:")
                    else key_text
                )
                if not _valid_pubchem_record(value, query_name):
                    removed = True
                    continue
                cleaned[key_text] = value
            self._cache = cleaned
            if removed:
                self._save_cache()
        except (OSError, ValueError):
            self._cache = {}
        return self._cache

    def _save_cache(self) -> None:
        if self._cache is None:
            return
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        self.cache_path.write_text(
            json.dumps(self._cache, ensure_ascii=False, indent=2, sort_keys=True),
            encoding="utf-8",
        )

    @staticmethod
    def _record_from_payload(
        payload: dict,
        query_name: str,
        fallback_cid: str = "",
    ) -> dict[str, str | bool] | None:
        properties_table = payload.get("PropertyTable") if isinstance(payload, dict) else None
        properties_list = (
            properties_table.get("Properties")
            if isinstance(properties_table, dict)
            else None
        )
        properties = properties_list[0] if isinstance(properties_list, list) and properties_list else {}
        if not isinstance(properties, dict):
            return None
        cid = str(properties.get("CID") or fallback_cid or "").strip()
        if not cid.isdigit():
            return None
        smiles = (
            properties.get("IsomericSMILES")
            or properties.get("SMILES")
            or properties.get("CanonicalSMILES")
            or properties.get("ConnectivitySMILES")
            or ""
        )
        return {
            "status": "ok",
            "resolved": True,
            "query_name": query_name,
            "pubchem_title": str(properties.get("Title") or ""),
            "iupac_name": str(properties.get("IUPACName") or ""),
            "molecular_formula": str(properties.get("MolecularFormula") or ""),
            "molecular_weight": str(properties.get("MolecularWeight") or ""),
            "smiles": str(smiles),
            "inchi_key": str(properties.get("InChIKey") or ""),
            "pubchem_cid": cid,
            "structure_source": "pubchem",
        }

    def resolve(self, name: str) -> dict[str, str | bool]:
        cleaned = _clean_name(name)
        if not cleaned:
            return {
                "status": "missing_name",
                "resolved": False,
                "structure_source": "unresolved",
            }
        cache_key = cleaned.casefold()
        cache = self._load_cache()
        cached = cache.get(cache_key)
        if _valid_pubchem_record(cached, cleaned):
            return dict(cached)
        if cached is not None:
            cache.pop(cache_key, None)
            self._save_cache()

        record = self._resolve_one(cleaned)
        if record.get("status") == "not_found":
            for parent in _parent_name_candidates(cleaned):
                parent_record = self._resolve_one(parent)
                if parent_record.get("status") == "ok":
                    parent_record = dict(parent_record)
                    parent_record["query_name"] = cleaned
                    parent_record["parent_query_name"] = parent
                    if _valid_pubchem_record(parent_record, cleaned):
                        cache[cache_key] = parent_record
                        self._save_cache()
                        return dict(parent_record)
                    continue
                if parent_record.get("status") == "error":
                    break
        if _valid_pubchem_record(record, cleaned):
            cache[cache_key] = record
            self._save_cache()
        return dict(record)

    def _resolve_one(self, cleaned: str) -> dict[str, str | bool]:
        """Resolve one exact name without recursively invoking fallback."""
        encoded = urllib.parse.quote(cleaned, safe="")
        url = PUBCHEM_PROPERTY_URL.format(name=encoded)
        try:
            payload = self._json_fetcher(url)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {
                    "status": "not_found",
                    "resolved": False,
                    "structure_source": "unresolved",
                    "query_name": cleaned,
                }
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": cleaned,
            }
        except (urllib.error.URLError, TimeoutError, OSError, ValueError):
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": cleaned,
            }

        if not isinstance(payload, dict) or payload.get("Fault"):
            fault = payload.get("Fault", {}) if isinstance(payload, dict) else {}
            fault_code = str(fault.get("Code") or "")
            if "NotFound" in fault_code:
                return {
                    "status": "not_found",
                    "resolved": False,
                    "structure_source": "unresolved",
                    "query_name": cleaned,
                }
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": cleaned,
            }

        record = self._record_from_payload(payload, cleaned)
        if record is None:
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": cleaned,
            }
        if not _valid_pubchem_record(record, cleaned):
            return {
                "status": "not_found",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": cleaned,
            }
        return record

    def resolve_cid(self, cid: str) -> dict[str, str | bool]:
        cid = str(cid or "").strip()
        if not cid.isdigit():
            return {
                "status": "invalid_cid",
                "resolved": False,
                "structure_source": "unresolved",
            }
        cache_key = f"cid:{cid}"
        cache = self._load_cache()
        cached = cache.get(cache_key)
        if _valid_pubchem_record(cached, f"CID {cid}"):
            return dict(cached)
        if cached is not None:
            cache.pop(cache_key, None)
            self._save_cache()

        url = PUBCHEM_CID_PROPERTY_URL.format(cid=cid)
        try:
            payload = self._json_fetcher(url)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                record: dict[str, str | bool] = {
                    "status": "not_found",
                    "resolved": False,
                    "structure_source": "unresolved",
                    "query_name": f"CID {cid}",
                }
                cache[cache_key] = record
                self._save_cache()
                return dict(record)
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": f"CID {cid}",
            }
        except (urllib.error.URLError, TimeoutError, OSError, ValueError):
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": f"CID {cid}",
            }

        if isinstance(payload, dict) and payload.get("Fault"):
            fault = payload.get("Fault") or {}
            if "NotFound" in str(fault.get("Code") or ""):
                record = {
                    "status": "not_found",
                    "resolved": False,
                    "structure_source": "unresolved",
                    "query_name": f"CID {cid}",
                }
                cache[cache_key] = record
                self._save_cache()
                return dict(record)
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": f"CID {cid}",
            }

        record = self._record_from_payload(payload, f"CID {cid}", fallback_cid=cid)
        if record is None:
            return {
                "status": "error",
                "resolved": False,
                "structure_source": "unresolved",
                "query_name": f"CID {cid}",
            }
        if _valid_pubchem_record(record, f"CID {cid}"):
            cache[cache_key] = record
            self._save_cache()
            return dict(record)
        return {
            "status": "error",
            "resolved": False,
            "structure_source": "unresolved",
            "query_name": f"CID {cid}",
        }

    def image_path(self, cid: str) -> Path:
        return self.image_dir / f"pubchem_{cid}.png"

    def ensure_image(self, cid: str) -> Path | None:
        cid = str(cid or "").strip()
        if not cid.isdigit():
            return None
        target = self.image_path(cid)
        root = self.image_dir.resolve()
        try:
            resolved_target = target.resolve()
        except OSError:
            return None
        if resolved_target.parent != root or resolved_target.name != f"pubchem_{cid}.png":
            return None
        if target.exists() and is_valid_png(target):
            return target
        url = PUBCHEM_IMAGE_URL.format(cid=urllib.parse.quote(cid, safe=""))
        try:
            body = self._bytes_fetcher(url)
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, OSError, ValueError):
            return None
        if not body or not _is_valid_png_bytes(body):
            return None
        self.image_dir.mkdir(parents=True, exist_ok=True)
        target = self.image_path(cid).resolve()
        if target.parent != self.image_dir.resolve():
            return None
        target.write_bytes(body)
        return target


def display_label(value: str) -> str:
    """Return the human-facing spelling for a paper-local label."""
    text = str(value or "").strip()
    literal = _literal_label_key(text)
    if literal in KNOWN_LABEL_DISPLAY:
        return KNOWN_LABEL_DISPLAY[literal]
    key = canonical_label(text)
    if key in KNOWN_LABEL_DISPLAY:
        return KNOWN_LABEL_DISPLAY[key]
    if re.fullmatch(r"\[?\d+\]?staffane", key):
        number = re.search(r"\d+", key)
        return f"[{number.group(0)}]staffane" if number else text
    for alias in sorted(KNOWN_NAMES, key=len, reverse=True):
        if not _is_label_key(alias):
            continue
        if _label_match_pattern(alias).fullmatch(text):
            return KNOWN_LABEL_DISPLAY.get(alias, text)
    if key in {"bipy-me•+", "bipyme•+"}:
        return "BIPY-Me•+"
    return text


def _label_match_pattern(alias: str) -> re.Pattern[str]:
    """Build a tolerant regex for labels that may lose hyphens in PDF text."""
    pieces: list[str] = []
    for char in alias:
        if char.casefold() == "-":
            pieces.append(r"[\s\-‐‑‒–—]*")
        elif char.casefold() == "•":
            pieces.append(r"[•·]?")
        elif char == "+":
            pieces.append(r"\+?")
        elif char.isspace():
            pieces.append(r"\s*")
        else:
            pieces.append(re.escape(char))
    # Treat '-' and '_' as part of the surrounding token.  A short alias such
    # as BIPY must never match the prefix of BIPY-SMeBn2+, and bare HTB must
    # not match HTB-NH2.  Charged suffixes are excluded for bare aliases too
    # because the '+' is optional in the alias pattern above.
    return re.compile(
        r"(?<![A-Za-z0-9_-])(?:" + "".join(pieces) + r")(?![A-Za-z0-9_+•·-])",
        re.IGNORECASE,
    )


def _normalize_for_mentions(text: str) -> str:
    text = str(text or "").replace("\u00ad", "").replace("\u200b", "")
    for dash in ("‐", "‑", "‒", "–", "—", "−"):
        text = text.replace(dash, "-")
    text = re.sub(r"-\s*\n\s*(?=[A-Za-z0-9])", "-", text)
    return re.sub(r"[ \t]+", " ", text)


def _first_alias_position(alias: str, text: str) -> int:
    pattern = _label_match_pattern(alias)
    match = pattern.search(text)
    return match.start() if match else -1


def _is_label_key(key: str) -> bool:
    """Return whether a paper-local label is plausible after case folding."""
    key = canonical_label(key)
    if not key or len(key) > 40:
        return False
    if key in LABEL_STOPWORDS or key in INTERNAL_LABEL_TOKENS:
        return False
    if key in KNOWN_NAMES:
        return True
    if key in BARE_LABEL_ALLOWLIST:
        return True
    if key.isdigit():
        return len(key) <= 2
    if CHEMICAL_WORDS_RE.search(key):
        return False
    return re.fullmatch(r"[a-z0-9+•.,-]{2,30}", key) is not None


def extract_label_mentions(
    pages: list[str],
    name_map: dict[str, str] | None = None,
) -> list[dict[str, str]]:
    """Find molecules named in a paper, including structures without a G/G0 row."""
    mapping = name_map or {}
    text = _normalize_for_mentions("\n".join(pages))
    found: dict[str, dict[str, object]] = {}

    def record(label: str, position: int, mention_kind: str = "inline") -> None:
        clean = display_label(label)
        key = canonical_label(clean)
        if not key or key in LABEL_STOPWORDS:
            return
        current = found.get(key)
        if current is None:
            found[key] = {
                "position": position,
                "label": clean,
                "mention_kind": mention_kind,
            }
            return
        if position < int(current["position"]):
            current["position"] = position
        if mention_kind == "family":
            current["mention_kind"] = "family"

    for match in LABEL_RE.finditer(text):
        raw = _label_from_parenthesis(match.group(1))
        if not raw or canonical_label(raw) in LABEL_STOPWORDS:
            continue
        if raw.isdigit() and len(raw) > 2:
            continue
        if canonical_label(raw) in mapping:
            record(raw, match.start())

    for key in mapping:
        if not _is_label_key(key):
            continue
        pos = _first_alias_position(key, text)
        if pos >= 0:
            record(key, pos)

    for alias in KNOWN_NAMES:
        if not _is_label_key(alias):
            continue
        pos = _first_alias_position(alias, text)
        if pos >= 0:
            record(alias, pos)

    # The staffane family has its own identity: "staffane 1" means
    # [1]staffane and must not collapse into generic compound 1.
    for match in re.finditer(
        r"\bstaffanes?\s+(\d{1,2})\b",
        text,
        re.IGNORECASE,
    ):
        number = int(match.group(1))
        if 0 < number <= 99:
            record(f"[{number}]staffane", match.start())

    # Explicit numbered compounds in running text ("compound 12").
    # Keep this narrower than the heuristic label finder so figure/table numbers
    # and citation superscripts do not become molecules.
    for match in re.finditer(
        r"\b(?:compound|molecule|derivative)\s+(\d{1,2}[a-z]?)\b",
        text,
        re.IGNORECASE,
    ):
        raw = match.group(1)
        if raw.isdigit() and len(raw) > 2:
            continue
        record(raw, match.start())

    # Capture family descriptions such as "staffanes 1–5" even when every
    # numbered structure is not paired with an IUPAC name in the main text.
    for match in re.finditer(
        r"staffanes?\s+(\d+)\s*(?:[–—-]\s*(\d+))?",
        text,
        re.IGNORECASE,
    ):
        start = int(match.group(1))
        end = int(match.group(2) or start)
        if 0 < start <= end <= 99 and end - start <= 20:
            for number in range(start, end + 1):
                record(f"[{number}]staffane", match.start(), "family")

    rows: list[dict[str, str]] = []
    for key, item in sorted(found.items(), key=lambda pair: pair[1]["position"]):
        position = int(item["position"])
        label = str(item["label"])
        name = mapping.get(key, "")
        standard = resolve_standard_name(label, mapping, name)
        rows.append(
            {
                "molecule_label": label,
                "molecule_name": name or standard,
                "standard_name": standard,
                "_position": str(position),
                "_mention_kind": str(item.get("mention_kind") or "inline"),
            }
        )
    return rows


@dataclass
class StructureTarget:
    paper_id: str
    file_name: str
    doi: str = ""
    title: str = ""
    molecule_label: str = ""
    molecule_name: str = ""
    standard_name: str = ""
    configuration_or_state: str = ""
    condition_summary: str = ""
    molecule_row_id: str = ""
    condition_ids: str = ""
    candidate_ids: str = ""


def _unique_join(values: Iterable[object], separator: str = "; ") -> str:
    seen: list[str] = []
    for value in values:
        text = str(value or "").strip()
        if text and text not in seen:
            seen.append(text)
    return separator.join(seen)


def _target_from_row(row: object) -> StructureTarget:
    def get(name: str) -> str:
        if isinstance(row, dict):
            return str(row.get(name) or "")
        return str(getattr(row, name, "") or "")

    return StructureTarget(
        paper_id=get("paper_id"),
        file_name=get("file_name"),
        doi=get("doi"),
        title=get("title"),
        molecule_label=get("molecule_label"),
        molecule_name=get("molecule_name"),
        standard_name=get("standard_name"),
        configuration_or_state=get("configuration_or_state"),
        condition_summary=get("condition_summary"),
        molecule_row_id=get("molecule_row_id") or get("row_id"),
        condition_ids=get("condition_ids"),
        candidate_ids=get("candidate_ids"),
    )


def _apply_pubchem_record(
    row: dict[str, str],
    record: dict[str, object] | None,
    resolver: PubChemResolver | None,
    download_images: bool,
    image_prefix: str | None = None,
) -> None:
    if image_prefix is None:
        image_prefix = _public_image_prefix(resolver)
    if record and record.get("status") == "ok":
        cid = str(record.get("pubchem_cid") or "").strip()
        if not cid.isdigit():
            return
        row["pubchem_cid"] = cid
        row["smiles"] = str(record.get("smiles") or "")
        row["inchi_key"] = str(record.get("inchi_key") or "")
        # Keep the paper/SI spelling in molecule_name. The machine-readable
        # standard name is PubChem's IUPAC name when one was returned.
        iupac_name = _clean_name(str(record.get("iupac_name") or ""))
        if iupac_name:
            row["standard_name"] = iupac_name
        row["structure_source"] = normalize_structure_source(
            str(record.get("structure_source") or "pubchem")
        )
        row["structure_image"] = ""
        if resolver and cid:
            image = resolver.image_path(cid)
            if download_images:
                try:
                    resolver.ensure_image(cid)
                except Exception:  # noqa: BLE001 - an image failure must not drop a structure row
                    pass
            if is_valid_png(image):
                row["structure_image"] = safe_structure_image(
                    f"{image_prefix}/{image.name}"
                )
        return

    # A network/API failure is not evidence that previously entered structure
    # fields are wrong. Preserve manual or cached values unless PubChem gave a
    # definitive not_found answer and the row has no manual identifiers.
    manual_identity = any(
        str(row.get(field) or "").strip()
        for field in ("pubchem_cid", "smiles", "inchi_key")
    ) or normalize_structure_source(str(row.get("structure_source") or "")) == "manual_override"
    status = str((record or {}).get("status") or "")
    if status == "not_found" and not manual_identity:
        row["pubchem_cid"] = ""
        row["smiles"] = ""
        row["inchi_key"] = ""
        row["structure_image"] = ""
        current_source = normalize_structure_source(str(row.get("structure_source") or ""))
        if current_source not in {"si_name", "paper_name"}:
            current_source = (
                "paper_name" if str(row.get("standard_name") or "").strip() else "unresolved"
            )
        row["structure_source"] = current_source
        return

    if not str(row.get("structure_source") or "").strip():
        row["structure_source"] = (
            "paper_name" if str(row.get("standard_name") or "").strip() else "unresolved"
        )
        row["structure_image"] = safe_structure_image(row.get("structure_image", ""))


def _public_image_prefix(resolver: PubChemResolver | None) -> str:
    """Return the canonical public prefix, independent of process cwd."""
    # Public CSV/UI links are always relative to the workspace output root.
    # safe_structure_image() enforces this exact prefix as a second boundary.
    return "outputs/structure_images"


def resolve_structure_rows(
    molecules: Iterable[object],
    pages_by_paper: dict[str, list[str]] | None = None,
    metadata_by_paper: dict[str, dict[str, str]] | None = None,
    name_maps: dict[str, dict[str, str]] | None = None,
    resolver: PubChemResolver | None = None,
    download_images: bool = False,
    si_name_maps: dict[str, dict[str, str]] | None = None,
    name_sources: dict[str, dict[str, str]] | None = None,
    si_pages_by_paper: dict[str, list[str]] | None = None,
) -> list[dict[str, str]]:
    """Create one digitized structure row per paper-local molecule.

    A structure is shared across conductance states and conditions, while all
    links to the concrete molecule/condition/candidate rows remain explicit in
    ``molecule_row_ids``, ``condition_ids`` and ``candidate_ids``.
    """
    pages_lookup = pages_by_paper or {}
    metadata_lookup = metadata_by_paper or {}
    si_maps = {key: dict(value) for key, value in (si_name_maps or {}).items()}
    source_overrides = name_sources or {}

    # Pages passed as SI-like text are never used to discover new molecules;
    # they only enrich labels that already exist in the main-paper data.
    effective_main_pages: dict[str, list[str]] = {}
    for paper_id, pages in pages_lookup.items():
        if is_supporting_information(pages):
            si_maps.setdefault(paper_id, extract_si_name_map(pages))
        else:
            effective_main_pages[paper_id] = pages
    for paper_id, pages in (si_pages_by_paper or {}).items():
        si_maps.setdefault(paper_id, extract_si_name_map(pages))

    maps: dict[str, dict[str, str]] = {
        paper_id: dict(mapping) for paper_id, mapping in (name_maps or {}).items()
    }
    molecule_list = list(molecules)

    # SI may enrich only molecules that already exist in the main-paper map,
    # conductance table, or candidate list. Never discover SI-only labels by
    # scanning the main text with an empty mapping.
    allowed_labels_by_paper: dict[str, set[str]] = {}
    for paper_id, mapping in maps.items():
        allowed_labels_by_paper.setdefault(paper_id, set()).update(
            canonical_label(label) for label in mapping if canonical_label(label)
        )
    for target in molecule_list:
        if target.molecule_label:
            allowed_labels_by_paper.setdefault(target.paper_id, set()).add(
                canonical_label(target.molecule_label)
            )
        for candidate_id in str(target.candidate_ids or "").split(";"):
            if candidate_id.strip():
                allowed_labels_by_paper.setdefault(target.paper_id, set()).add(
                    canonical_label(target.molecule_label)
                )
    for paper_id, mention_map in (name_sources or {}).items():
        for label in mention_map:
            allowed_labels_by_paper.setdefault(paper_id, set()).add(
                canonical_label(label)
            )

    def lookup_name(paper_id: str, label: str) -> tuple[str, str]:
        key = canonical_label(label)
        if not key:
            return "", ""
        mapping = maps.get(paper_id, {})
        value = mapping.get(key)
        if isinstance(value, dict):
            name = str(value.get("name") or value.get("standard_name") or "").strip()
            source = str(value.get("source") or "paper_name").strip()
            return name, normalize_structure_source(source)
        if value:
            source = (
                source_overrides.get(paper_id, {}).get(key)
                or source_overrides.get(paper_id, {}).get(label)
                or "paper_name"
            )
            return str(value), normalize_structure_source(source)
        si_value = si_maps.get(paper_id, {}).get(key)
        if si_value:
            # SI enrichment is only allowed for a label already present in the
            # main paper map, molecule rows, or candidate labels.
            if key in allowed_labels_by_paper.get(paper_id, set()):
                return str(si_value), "si_name"
        return "", ""
    grouped: dict[tuple[str, str], dict[str, str]] = {}
    order: list[tuple[str, str]] = []

    def add_target(
        paper_id: str,
        label: str,
        name: str,
        standard: str,
        source: str = "",
        state: str = "",
        condition: str = "",
        metadata: dict[str, str] | None = None,
        molecule_row_id: str = "",
        condition_ids: str = "",
        candidate_ids: str = "",
    ) -> None:
        clean_label = display_label(label)
        identity_label = canonical_label(clean_label)
        if not identity_label:
            identity_label = (
                f"__unlabeled_{molecule_row_id}"
                if molecule_row_id
                else f"__unlabeled_{len(order)}"
            )
        key = (paper_id, identity_label)
        if key not in grouped:
            meta = metadata or metadata_lookup.get(paper_id, {})
            grouped[key] = {
                "row_id": "",
                "paper_id": paper_id,
                "file_name": meta.get("file_name", ""),
                "doi": meta.get("doi", ""),
                "title": meta.get("title", ""),
                "molecule_label": clean_label,
                "molecule_name": name or standard,
                "standard_name": standard or name,
                "configuration_or_state": "",
                "condition_summary": "",
                "pubchem_cid": "",
                "smiles": "",
                "inchi_key": "",
                "structure_source": normalize_structure_source(source) if source else "",
                "structure_image": "",
                "molecule_row_ids": "",
                "condition_ids": "",
                "candidate_ids": "",
            }
            order.append(key)
        item = grouped[key]
        if molecule_row_id:
            item["molecule_row_ids"] = _unique_join(
                [item.get("molecule_row_ids"), molecule_row_id]
            )
        if condition_ids:
            item["condition_ids"] = _unique_join(
                [item.get("condition_ids"), condition_ids]
            )
        if candidate_ids:
            item["candidate_ids"] = _unique_join(
                [item.get("candidate_ids"), candidate_ids]
            )
        if state:
            item["configuration_or_state"] = _unique_join(
                [item.get("configuration_or_state"), state]
            )
        if condition:
            item["condition_summary"] = _unique_join(
                [item.get("condition_summary"), condition]
            )
        if not item["standard_name"] and (standard or name):
            item["standard_name"] = standard or name
        if not item["molecule_name"] and name:
            item["molecule_name"] = name
        if source and not item.get("structure_source"):
            item["structure_source"] = normalize_structure_source(source)

    for raw in molecule_list:
        target = _target_from_row(raw)
        mapping = maps.get(target.paper_id, {})
        mapped_name, mapped_source = lookup_name(target.paper_id, target.molecule_label)
        if mapped_name:
            mapping = dict(mapping)
            mapping[canonical_label(target.molecule_label)] = mapped_name
        standard = target.standard_name or mapped_name or resolve_standard_name(
            target.molecule_label,
            mapping,
            target.molecule_name,
        )
        source = mapped_source
        if not source and not target.standard_name and standard:
            source = "paper_name"
        name = target.molecule_name or standard
        if not target.molecule_label and not standard and not target.molecule_row_id:
            continue
        add_target(
            target.paper_id,
            target.molecule_label,
            name,
            standard,
            source,
            target.configuration_or_state,
            target.condition_summary,
            molecule_row_id=target.molecule_row_id,
            condition_ids=target.condition_ids,
            candidate_ids=target.candidate_ids,
        )

    # Include structures explicitly discussed in the paper even when no numeric
    # conductance row survived (for example BIPY-SPhBn2+ in the 2021 JACS paper).
    paper_metadata: dict[str, dict[str, str]] = {}
    candidate_labels: dict[str, set[str]] = {}
    for raw in molecule_list:
        target = _target_from_row(raw)
        if target.molecule_label:
            candidate_labels.setdefault(target.paper_id, set()).add(
                canonical_label(target.molecule_label)
            )
        paper_metadata.setdefault(
            target.paper_id,
            {
                "file_name": target.file_name,
                "doi": target.doi,
                "title": target.title,
            },
        )
    for paper_id, pages in effective_main_pages.items():
        mapping = maps.get(paper_id, {})
        # Enrich only labels already present in the paper's main mapping or data.
        for key, si_name in si_maps.get(paper_id, {}).items():
            if key in mapping:
                mapping.setdefault(key, si_name)
        meta = metadata_lookup.get(paper_id) or paper_metadata.get(paper_id) or {}
        for mention in extract_label_mentions(pages, mapping):
            label = mention["molecule_label"]
            if (
                label.isdigit()
                and canonical_label(label) not in candidate_labels.get(paper_id, set())
                and mention.get("_mention_kind") != "family"
            ):
                continue
            mapped_name, mapped_source = lookup_name(paper_id, label)
            source = mapped_source or (
                "paper_name" if mention.get("standard_name") else ""
            )
            add_target(
                paper_id,
                label,
                mapped_name or mention.get("molecule_name", ""),
                mention.get("standard_name", "") or mapped_name,
                source,
                metadata=meta,
            )

    # Papers that explicitly use a small named series (AQ-1/AQ-2) otherwise
    # pick up unrelated intermediate numbers such as "(4)" from the SI-aware
    # text. Keep the deliberately named series and discard those stray locants.
    series_prefixes: dict[str, str] = {}
    for pair in order:
        paper_id, _ = pair
        label = str(grouped[pair].get("molecule_label") or "")
        match = re.match(r"^([A-Za-z]+)-\d+", label)
        if match:
            series_prefixes.setdefault(paper_id, match.group(1).casefold())

    ordered_keys: list[tuple[str, str]] = []
    for pair in order:
        paper_id, _ = pair
        item = grouped[pair]
        label = str(item.get("molecule_label") or "").strip()
        prefix = series_prefixes.get(paper_id, "")
        if prefix and label.isdigit():
            continue
        ordered_keys.append(pair)

    paper_positions: dict[str, dict[str, int]] = {}
    for pair in ordered_keys:
        paper_id, identity = pair
        positions = paper_positions.setdefault(paper_id, {})
        positions[identity] = len(positions)

    def natural_order(pair: tuple[str, str]) -> tuple[int, int, str]:
        paper_id, identity = pair
        label = str(grouped[pair].get("molecule_label") or "")
        if label.isdigit():
            return (0, int(label), identity)
        return (1, paper_positions[paper_id][identity], identity)

    rows: list[dict[str, str]] = []
    for key in sorted(ordered_keys, key=natural_order):
        item = grouped[key]
        paper_id = item["paper_id"]
        identity = canonical_label(item.get("molecule_label", ""))
        if not identity:
            first_molecule = _unique_join(
                [item.get("molecule_row_ids"), item.get("candidate_ids")]
            )
            identity = first_molecule or "unlabeled"
        digest = hashlib.sha1(
            f"{paper_id}|{identity}".encode("utf-8")
        ).hexdigest()[:10]
        item["row_id"] = f"{paper_id}#S-{digest}"
        mapping = maps.get(paper_id, {})
        if not item.get("standard_name"):
            item["standard_name"] = resolve_standard_name(
                item.get("molecule_label", ""),
                mapping,
                item.get("molecule_name", ""),
            )
        if not item.get("molecule_name"):
            item["molecule_name"] = item.get("standard_name", "")
        current_source = normalize_structure_source(
            str(item.get("structure_source") or "")
        )
        if (
            resolver
            and current_source != "manual_override"
            and str(item.get("standard_name") or "").strip()
        ):
            record = None
            try:
                record = resolver.resolve(item["standard_name"])
            except Exception:  # noqa: BLE001 - PubChem must never abort extraction
                record = {"status": "error", "structure_source": "unresolved"}
            _apply_pubchem_record(item, record, resolver, download_images)
        else:
            # Preserve an honest source when PubChem is unavailable or the row
            # is a manual override. Existing identifiers remain intact.
            if current_source != "manual_override":
                current = normalize_structure_source(
                    str(item.get("structure_source") or "")
                )
                item["structure_source"] = (
                    current
                    if current in {"paper_name", "si_name", "manual_override"}
                    else ("paper_name" if item.get("standard_name") else "unresolved")
                )
        rows.append(item)
    return rows


def _read_structure_overrides(path: Path) -> dict[str, dict[str, str]]:
    raw: object = {}
    try:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raw = {}
    result: dict[str, dict[str, str]] = {}
    if isinstance(raw, dict):
        for key, value in raw.items():
            if isinstance(value, dict):
                result[str(key)] = {
                    str(field): ("" if text is None else str(text).strip())
                    for field, text in value.items()
                }
            elif isinstance(value, str):
                # Backward compatibility: old files mapped row_id directly to a
                # manually entered molecule label.
                if value.strip():
                    result[str(key)] = {"molecule_label": value.strip()}
    legacy_labels = Path(path).with_name("molecule_label_overrides.json")
    if Path(path).name == "structure_overrides.json" and legacy_labels.exists():
        try:
            old = json.loads(legacy_labels.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            old = {}
        if isinstance(old, dict):
            for key, label in old.items():
                if not str(label or "").strip():
                    continue
                result.setdefault(str(key), {"molecule_label": str(label).strip()})
    return result


def apply_structure_overrides(
    rows: Iterable[dict[str, str]],
    overrides_path: Path,
    resolver: PubChemResolver | None = None,
    download_images: bool = False,
) -> list[dict[str, str]]:
    """Overlay manually edited names, identifiers and PubChem enrichment."""
    overrides = _read_structure_overrides(overrides_path)
    editable = {
        "molecule_label",
        "molecule_name",
        "standard_name",
        "pubchem_cid",
        "smiles",
        "inchi_key",
        "structure_source",
        "structure_image",
    }
    result: list[dict[str, str]] = []

    def override_for(row: dict[str, str]) -> dict[str, str]:
        direct = overrides.get(str(row.get("row_id") or "").strip())
        if direct:
            return direct
        # Old molecule_label_overrides.json used molecule row IDs. Keep those
        # files usable by matching the structure row's linked molecule IDs.
        for molecule_id in re.split(r"[;,]", str(row.get("molecule_row_ids") or "")):
            matched = overrides.get(molecule_id.strip())
            if matched:
                return matched
        return {}

    for raw in rows:
        row = {name: str(raw.get(name, "") or "") for name in STRUCTURE_FIELDS}
        override = override_for(row)
        if override:
            name_changed = any(
                field in override
                and override[field] != str(raw.get(field) or "").strip()
                for field in ("molecule_label", "molecule_name", "standard_name")
            )
            for field in editable:
                if field in override:
                    row[field] = override[field]

            old_cid = str(raw.get("pubchem_cid") or "").strip()
            explicit_cid = override.get("pubchem_cid") if "pubchem_cid" in override else None
            explicit_smiles = "smiles" in override
            explicit_inchikey = "inchi_key" in override
            explicit_source = override.get("structure_source", "").strip()

            if name_changed:
                # A renamed row is a different chemical identity. Never leave
                # the previous molecule's CID/SMILES/InChIKey/image behind.
                row["pubchem_cid"] = ""
                row["smiles"] = ""
                row["inchi_key"] = ""
                row["structure_image"] = ""
                row["structure_source"] = ""

                label_text = _clean_name(row.get("molecule_label", ""))
                proposed_name = str(override.get("standard_name") or "").strip()
                if not proposed_name:
                    proposed_name = known_standard_name(row.get("molecule_label", ""))
                if not proposed_name and _looks_like_manual_chemical_name(label_text):
                    proposed_name = label_text
                if not proposed_name:
                    candidate_name = _clean_name(row.get("molecule_name", ""))
                    if _looks_like_manual_chemical_name(candidate_name):
                        proposed_name = candidate_name
                row["standard_name"] = proposed_name
                row["molecule_name"] = (
                    _clean_name(row.get("molecule_name", ""))
                    if "molecule_name" in override
                    else proposed_name
                ) or label_text

                # Resolve after clearing so both successful and failed lookups
                # have clean, auditable structure fields.
                resolved_ok = False
                if resolver and proposed_name:
                    try:
                        record = resolver.resolve(proposed_name)
                    except Exception:  # noqa: BLE001 - PubChem must not block edits
                        record = {"status": "error", "structure_source": "unresolved"}
                    _apply_pubchem_record(row, record, resolver, download_images)
                    resolved_ok = bool(
                        record
                        and record.get("status") == "ok"
                        and row.get("pubchem_cid")
                    )
                if not row.get("structure_source"):
                    row["structure_source"] = "unresolved"
                if not resolved_ok and not explicit_source:
                    row["structure_source"] = "unresolved"

            # A manually supplied CID always has priority over the previous row.
            if explicit_cid is not None:
                cid = str(explicit_cid or "").strip()
                if not cid:
                    row["pubchem_cid"] = ""
                    if not explicit_smiles:
                        row["smiles"] = ""
                    if not explicit_inchikey:
                        row["inchi_key"] = ""
                    row["structure_image"] = override.get("structure_image", "")
                    if not explicit_source:
                        row["structure_source"] = (
                            "paper_name" if row.get("standard_name") else "unresolved"
                        )
                    old_cid = ""
                else:
                    row["pubchem_cid"] = cid
                    record = resolver.resolve_cid(cid) if resolver else None
                    if record and record.get("status") == "ok":
                        resolved_row = dict(row)
                        _apply_pubchem_record(resolved_row, record, resolver, download_images)
                        row["smiles"] = (
                            row.get("smiles", "")
                            if explicit_smiles
                            else resolved_row.get("smiles", "")
                        )
                        row["inchi_key"] = (
                            row.get("inchi_key", "")
                            if explicit_inchikey
                            else resolved_row.get("inchi_key", "")
                        )
                        if not explicit_source:
                            row["structure_source"] = "pubchem"
                        if resolved_row.get("structure_image"):
                            row["structure_image"] = resolved_row["structure_image"]
                    else:
                        if not explicit_source:
                            row["structure_source"] = (
                                "pubchem"
                                if row.get("smiles") or row.get("inchi_key")
                                else (
                                    "paper_name"
                                    if row.get("standard_name")
                                    else "unresolved"
                                )
                            )
                        if resolver and not download_images:
                            image = resolver.image_path(cid)
                            if is_valid_png(image):
                                row["structure_image"] = (
                                    f"{_public_image_prefix(resolver)}/{image.name}"
                                )
                if old_cid != cid and not row.get("structure_image"):
                    row["structure_image"] = override.get("structure_image", "")

            if explicit_smiles:
                row["smiles"] = override["smiles"]
            if explicit_inchikey:
                row["inchi_key"] = override["inchi_key"]
            if explicit_source:
                row["structure_source"] = normalize_structure_source(explicit_source)
            if "structure_image" in override:
                row["structure_image"] = override["structure_image"]

            if (
                not name_changed
                and "standard_name" not in override
                and row.get("molecule_label")
            ):
                row["standard_name"] = known_standard_name(row["molecule_label"]) or row.get(
                    "standard_name", ""
                )
            row["structure_image"] = safe_structure_image(row.get("structure_image", ""))
            if not row.get("molecule_name"):
                row["molecule_name"] = row.get("standard_name", "")
            if not row.get("structure_source"):
                row["structure_source"] = (
                    "pubchem"
                    if row.get("pubchem_cid")
                    else ("paper_name" if row.get("standard_name") else "unresolved")
                )
        result.append(row)
    return result


def enrich_labels_with_structures(
    molecule_rows: Iterable[dict[str, str]],
    candidate_rows: Iterable[dict[str, str]],
    structure_rows: Iterable[dict[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Copy resolved structure metadata back onto conductance tables."""
    structure_list = list(structure_rows)
    by_id = {
        str(row.get("row_id", "")): row
        for row in structure_list
        if row.get("row_id")
    }
    lookup = {
        (row.get("paper_id", ""), canonical_label(row.get("molecule_label", ""))): row
        for row in structure_list
        if row.get("molecule_label")
    }

    def enrich(raw: dict[str, str]) -> dict[str, str]:
        item = dict(raw)
        target = by_id.get(str(item.get("structure_row_id", ""))) or lookup.get(
            (item.get("paper_id", ""), canonical_label(item.get("molecule_label", "")))
        )
        if not target:
            return item
        item["structure_row_id"] = target.get("row_id", "")
        for field in (
            "molecule_name",
            "standard_name",
            "pubchem_cid",
            "smiles",
            "inchi_key",
            "structure_source",
        ):
            if target.get(field):
                item[field] = target[field]
        return item

    return [enrich(row) for row in molecule_rows], [enrich(row) for row in candidate_rows]


def sync_structure_to_tables(
    structure_rows: Iterable[dict[str, str]],
    molecule_rows: Iterable[dict[str, str]],
    candidate_rows: Iterable[dict[str, str]] | None = None,
    condition_rows: Iterable[dict[str, str]] | None = None,
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
]:
    """Copy structure fields to every linked conductance table.

    Returns ``(molecules, candidates, conditions, structures)`` so the web
    layer can rebuild all four related outputs from one authoritative edit.
    """
    structures_list = [
        {name: str(row.get(name, "") or "") for name in STRUCTURE_FIELDS}
        for row in structure_rows
    ]
    molecules = [
        {
            **dict(row),
            "structure_row_id": str(row.get("structure_row_id") or ""),
            "condition_ids": str(row.get("condition_ids") or ""),
            "candidate_ids": str(row.get("candidate_ids") or ""),
        }
        for row in molecule_rows
    ]
    candidates = [
        {
            **dict(row),
            "structure_row_id": str(row.get("structure_row_id") or ""),
            "molecule_row_id": str(row.get("molecule_row_id") or ""),
            "condition_id": str(row.get("condition_id") or ""),
        }
        for row in (candidate_rows or [])
    ]
    conditions = [
        {
            **dict(row),
            "structure_row_id": str(row.get("structure_row_id") or ""),
            "molecule_row_id": str(row.get("molecule_row_id") or ""),
            "candidate_id": str(row.get("candidate_id") or ""),
        }
        for row in (condition_rows or [])
    ]

    def split_ids(value: object) -> list[str]:
        result: list[str] = []
        for item in str(value or "").replace(",", ";").split(";"):
            item = item.strip()
            if item and item not in result:
                result.append(item)
        return result

    def add_ids(current: object, values: Iterable[object]) -> str:
        return _unique_join([*split_ids(current), *values])

    indices: dict[str, dict[str, dict[str, str]]] = {
        "row": {},
        "pair": {},
        "molecule": {},
        "candidate": {},
        "condition": {},
    }

    def rebuild_indices() -> None:
        for bucket in indices.values():
            bucket.clear()
        for structure in structures_list:
            row_id = str(structure.get("row_id") or "").strip()
            if row_id:
                indices["row"][row_id] = structure
            pair = (
                str(structure.get("paper_id") or ""),
                canonical_label(str(structure.get("molecule_label") or "")),
            )
            if pair[0] and pair[1]:
                indices["pair"]["\0".join(pair)] = structure
            for field_name, bucket_name in (
                ("molecule_row_ids", "molecule"),
                ("candidate_ids", "candidate"),
                ("condition_ids", "condition"),
            ):
                for identifier in split_ids(structure.get(field_name)):
                    indices[bucket_name].setdefault(identifier, structure)

    def find_structure(
        row: dict[str, str],
        *,
        own_molecule_row: bool = False,
    ) -> dict[str, str] | None:
        explicit = str(row.get("structure_row_id") or "").strip()
        if explicit and explicit in indices["row"]:
            return indices["row"][explicit]
        pair = (
            str(row.get("paper_id") or ""),
            canonical_label(str(row.get("molecule_label") or "")),
        )
        if pair[0] and pair[1] and "\0".join(pair) in indices["pair"]:
            return indices["pair"]["\0".join(pair)]
        molecule_row_id = (
            str(row.get("row_id") or "")
            if own_molecule_row
            else str(row.get("molecule_row_id") or "")
        ).strip()
        if molecule_row_id and molecule_row_id in indices["molecule"]:
            return indices["molecule"][molecule_row_id]
        candidate_id = str(row.get("candidate_id") or "").strip()
        if candidate_id and candidate_id in indices["candidate"]:
            return indices["candidate"][candidate_id]
        condition_id = str(row.get("condition_id") or "").strip()
        if condition_id and condition_id in indices["condition"]:
            return indices["condition"][condition_id]
        for identifier in split_ids(row.get("candidate_ids")):
            if identifier in indices["candidate"]:
                return indices["candidate"][identifier]
        for identifier in split_ids(row.get("condition_ids")):
            if identifier in indices["condition"]:
                return indices["condition"][identifier]
        return None

    def link_rows() -> None:
        for structure in structures_list:
            structure["structure_image"] = safe_structure_image(
                structure.get("structure_image", "")
            )

        for row in molecules:
            structure = find_structure(row, own_molecule_row=True)
            if not structure:
                continue
            row_id = str(row.get("row_id") or "").strip()
            if row_id:
                structure["molecule_row_ids"] = add_ids(
                    structure.get("molecule_row_ids"), [row_id]
                )
            structure["candidate_ids"] = add_ids(
                structure.get("candidate_ids"), split_ids(row.get("candidate_ids"))
            )
            structure["condition_ids"] = add_ids(
                structure.get("condition_ids"), split_ids(row.get("condition_ids"))
            )
            row["structure_row_id"] = structure.get("row_id", "")

        for row in candidates:
            structure = find_structure(row)
            if not structure:
                continue
            candidate_id = str(row.get("candidate_id") or "").strip()
            if candidate_id:
                structure["candidate_ids"] = add_ids(
                    structure.get("candidate_ids"), [candidate_id]
                )
                row["candidate_id"] = candidate_id
            molecule_row_id = str(row.get("molecule_row_id") or "").strip()
            if molecule_row_id:
                structure["molecule_row_ids"] = add_ids(
                    structure.get("molecule_row_ids"), [molecule_row_id]
                )
            condition_id = str(row.get("condition_id") or "").strip()
            if condition_id:
                structure["condition_ids"] = add_ids(
                    structure.get("condition_ids"), [condition_id]
                )
            row["structure_row_id"] = structure.get("row_id", "")

        for row in conditions:
            structure = find_structure(row)
            if not structure:
                continue
            condition_id = str(row.get("condition_id") or "").strip()
            if condition_id:
                structure["condition_ids"] = add_ids(
                    structure.get("condition_ids"), [condition_id]
                )
                row["condition_id"] = condition_id
            candidate_id = str(row.get("candidate_id") or "").strip()
            if candidate_id:
                structure["candidate_ids"] = add_ids(
                    structure.get("candidate_ids"), [candidate_id]
                )
            molecule_row_id = str(row.get("molecule_row_id") or "").strip()
            if molecule_row_id:
                structure["molecule_row_ids"] = add_ids(
                    structure.get("molecule_row_ids"), [molecule_row_id]
                )
            row["structure_row_id"] = structure.get("row_id", "")

    # First pass discovers missing association IDs from the source tables, then
    # indices are rebuilt so the second pass can apply the new links everywhere.
    rebuild_indices()
    link_rows()
    rebuild_indices()
    link_rows()

    copied_fields = (
        "molecule_label",
        "molecule_name",
        "standard_name",
        "pubchem_cid",
        "smiles",
        "inchi_key",
        "structure_source",
        "structure_image",
    )

    def enrich(raw: dict[str, str], *, own_molecule_row: bool = False) -> dict[str, str]:
        row = dict(raw)
        structure = find_structure(row, own_molecule_row=own_molecule_row)
        if not structure:
            return row
        row["structure_row_id"] = structure.get("row_id", "")
        if "condition_id" in row or "candidate_id" in row:
            row["condition_id"] = row.get("condition_id", "")
        for field_name in copied_fields:
            value = structure.get(field_name, "")
            if field_name == "molecule_label" and not str(value or "").strip():
                continue
            if field_name == "structure_image":
                value = safe_structure_image(value)
            row[field_name] = value
        return row

    molecules = [enrich(row, own_molecule_row=True) for row in molecules]
    candidates = [enrich(row) for row in candidates]
    conditions = [enrich(row) for row in conditions]
    for structure in structures_list:
        structure["structure_image"] = safe_structure_image(
            structure.get("structure_image", "")
        )
    return molecules, candidates, conditions, structures_list


def write_structures(rows: Iterable[dict[str, str]], output_path: Path) -> None:
    """Write the public structure table with the fixed schema."""
    import csv

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=STRUCTURE_FIELDS,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in STRUCTURE_FIELDS})


STRUCTURE_FIELDS = [
    "row_id",
    "paper_id",
    "file_name",
    "doi",
    "title",
    "molecule_label",
    "molecule_name",
    "standard_name",
    "configuration_or_state",
    "condition_summary",
    "pubchem_cid",
    "smiles",
    "inchi_key",
    "structure_source",
    "structure_image",
    "molecule_row_ids",
    "condition_ids",
    "candidate_ids",
]
