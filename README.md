# Agent 1.0 — Chemical-Paper Experimental-Data Extraction

A small, auditable Python agent that reads high-level chemistry papers
(Angew / JACS level), finds experimental data — molecular conductance in
particular — keeps the original-text evidence, and writes the result to
CSV and Excel.

Agent 1.0 does not pretend to "understand everything". It does one
reliable job: pull the numbers you would otherwise hunt page by page into
a single reviewable table, each row carrying its source page and quote.

## What it does

1. Reads a folder of PDFs (or a PDF you upload / a DOI you paste).
2. Extracts text page by page.
3. Uses rules to find conductance values such as `1.5 x 10^-4 G0`,
   `2.3 nS`, or `log(G/G0) = -4.2`.
4. Normalizes them to `G/G0` and keeps the original wording and page.
5. Slices the nearby original text as evidence.
6. Judges whether a paper is about molecular conductance at all.
7. Aggregates per molecule and flags uncertain rows as `needs_review`.
8. Writes CSV + a multi-sheet Excel workbook.

## Web UI (visual mode)

```bash
# from this folder
uv run python web/server.py --port 8760
```

Then open <http://127.0.0.1:8760>. To let others on your LAN use it:

```bash
uv run python web/server.py --host 0.0.0.0 --port 8760
```

The UI lets you upload PDFs or paste a DOI (open-access sources only),
watch the agent read, inspect original-text evidence with page images,
label unlabeled molecules by hand, and change the review verdict
(`needs_review`) per row.

## Command line

```bash
uv run python agent1.py --help
```

See `README.zh-CN.md` for the full, step-by-step Chinese guide.

## Requirements

- Python 3.10+
- [`pdftotext`](https://poppler.freedesktop.org/) (Poppler) for PDF text and
  page rendering
- `openpyxl` for Excel output

The web server itself uses only the Python standard library.

## Outputs

Written to `outputs/`:

- `conductance_candidates.csv` / `.xlsx` — one row per detected value
- `molecule_conductance.csv` — per-molecule aggregate
- `paper_relevance.csv` — is this paper about molecular conductance?
- `coverage.csv` — per-paper extraction coverage

## Papers are not included

The `papers/` folder in this repository is intentionally empty: the
original PDFs are copyrighted journal articles and are not redistributed
here. Drop your own PDFs into `papers/`, or use the Upload / DOI
features in the web UI, then run the agent.

## A note on accuracy

This is a first-pass assistant, not an oracle. Every extracted value
ships with its page number and original-text quote. Treat the output as
a draft and confirm the final numbers yourself against the source.
