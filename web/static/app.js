/* Agent 1.0 · 前端交互
 * 复用后端 /api/* 接口：列出文献、SSE 实时阅读、候选数据、原文与页面图、下载。
 * 零构建、零依赖，直接由 web/server.py 提供。
 */

"use strict";

const $ = (id) => document.getElementById(id);

const state = {
  papers: [],
  candidates: [],
  conditions: [],
  molecules: [],
  structures: [],
  relevance: [],
  coverage: [],
  running: false,
  source: { paper: null, pages: [], index: 0 },
  filters: { query: "", onlyReview: false },
  condFilters: { query: "" },
  molFilters: { query: "", onlyReview: false },
  structFilters: { query: "" },
};

/* ------------------------- 小工具 ------------------------- */

function esc(value) {
  return String(value == null ? "" : value)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function refreshIcons(root) {
  if (window.lucide && typeof window.lucide.createIcons === "function") {
    window.lucide.createIcons({
      root: root || document,
      attrs: { width: 16, height: 16, "stroke-width": 1.8 },
    });
  }
}

function isReview(row) {
  const v = row.needs_review;
  return v === 1 || v === "1" || v === true || v === "True";
}

function dash(value) {
  const text = String(value == null ? "" : value).trim();
  return text ? text : "—";
}

function reportedValue(value, unit) {
  const v = String(value == null ? "" : value).trim();
  const u = String(unit == null ? "" : unit).trim();
  if (!u) return v;
  if (v.toLowerCase().includes(u.toLowerCase())) return v;
  return v ? `${v} ${u}` : u;
}

/* ------------------------- 文献库 ------------------------- */

async function loadPapers() {
  const paperList = $("paper-list");
  try {
    const res = await fetch("/api/papers");
    const data = await res.json();
    state.papers = data.papers || [];
    $("papers-root").textContent = data.root || "papers/";
    $("papers-root").title = data.root || "";
    $("paper-count").textContent = `${state.papers.length} 篇`;
    renderPaperList();
    updatePaperMetric();
  } catch (err) {
    paperList.innerHTML = `<li class="empty-hint">读取文献失败：${esc(err.message)}</li>`;
  }
}

function statusChip(paper) {
  if (paper.status === "ok") {
    const n = paper.candidate_rows || "0";
    return `<span class="chip ok">已提取 ${esc(n)}</span>`;
  }
  if (paper.status === "not_related_molecular_conductance") {
    return `<span class="chip">非分子电导 · 已跳过</span>`;
  }
  if (paper.status && paper.status.startsWith("no_")) {
    return `<span class="chip warn">无文本候选</span>`;
  }
  if (paper.status === "no_text_layer") {
    return `<span class="chip warn">需 OCR</span>`;
  }
  return "";
}

function renderPaperList() {
  const paperList = $("paper-list");
  if (!state.papers.length) {
    paperList.innerHTML = `<li class="empty-hint">papers/ 里还没有 PDF。</li>`;
    return;
  }
  paperList.innerHTML = state.papers
    .map((p) => {
      const meta = [p.journal, p.year].filter(Boolean).join(" · ");
      return `
        <li class="paper-item" data-paper="${esc(p.paper_id)}" tabindex="0" role="button"
            aria-label="打开论文 ${esc(p.title || p.file_name)}">
          <div class="paper-thumb">
            <img src="${esc(p.thumb)}" alt="" loading="lazy"
                 onerror="this.parentNode.innerHTML='<i data-lucide=\\'file\\'></i>';window.__refreshIcons&&window.__refreshIcons(this.parentNode)" />
          </div>
          <div class="paper-info">
            <span class="paper-title" title="${esc(p.title || p.file_name)}">${esc(p.title || p.file_name)}</span>
            <div class="paper-meta">
              <span class="muted">${esc(meta || p.file_name)}</span>
              ${statusChip(p)}
            </div>
          </div>
        </li>`;
    })
    .join("");
  refreshIcons(paperList);

  paperList.querySelectorAll(".paper-item").forEach((el) => {
    const open = () => openPaper(el.dataset.paper);
    el.addEventListener("click", open);
    el.addEventListener("keydown", (event) => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        open();
      }
    });
  });
}

function markActivePaper(paperId) {
  document.querySelectorAll(".paper-item").forEach((el) => {
    el.classList.toggle("is-active", el.dataset.paper === paperId);
  });
}

/* ------------------------- 添加文献：上传 / DOI ------------------------- */

function setAddStatus(text, kind) {
  const el = $("add-status");
  if (!text) {
    el.hidden = true;
    el.textContent = "";
    el.className = "add-status";
    return;
  }
  el.hidden = false;
  el.className = `add-status${kind ? " is-" + kind : ""}`;
  el.textContent = text;
}

async function uploadFiles(fileList) {
  const files = Array.from(fileList || []);
  if (!files.length) return;
  const pdfs = files.filter(
    (file) => /\.pdf$/i.test(file.name) || file.type === "application/pdf"
  );
  if (!pdfs.length) {
    setAddStatus("只能上传 PDF 文件", "error");
    return;
  }
  setAddStatus(`正在上传 ${pdfs.length} 个文件…`, "busy");
  let ok = 0;
  const problems = [];
  for (const file of pdfs) {
    try {
      const res = await fetch(`/api/upload?name=${encodeURIComponent(file.name)}`, {
        method: "POST",
        body: file,
      });
      const data = await res.json().catch(() => ({}));
      if (res.ok && data.ok) ok += 1;
      else problems.push(`${file.name}：${data.error || "HTTP " + res.status}`);
    } catch (err) {
      problems.push(`${file.name}：${err.message}`);
    }
  }
  await loadPapers();
  if (ok && !problems.length) setAddStatus(`已添加 ${ok} 篇文献`, "ok");
  else if (ok) setAddStatus(`已添加 ${ok} 篇，${problems.length} 个失败：${problems[0]}`, "error");
  else setAddStatus(problems[0] || "上传失败", "error");
}

async function fetchByDoi() {
  const input = $("doi-input");
  const doi = input.value.trim();
  if (!doi) {
    input.focus();
    setAddStatus("请输入 DOI", "error");
    return;
  }
  const btn = $("doi-btn");
  btn.disabled = true;
  setAddStatus(`正在解析 ${doi} …`, "busy");
  try {
    const res = await fetch("/api/fetch-doi", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ doi }),
    });
    const data = await res.json().catch(() => ({}));
    if (data.ok) {
      await loadPapers();
      input.value = "";
      setAddStatus(
        data.already ? data.message : `已获取：${data.title || data.file_name}`,
        "ok"
      );
    } else {
      setAddStatus(data.error || "获取失败", "error");
    }
  } catch (err) {
    setAddStatus(`获取失败：${err.message}`, "error");
  } finally {
    btn.disabled = false;
  }
}

/* ------------------------- 指标 / 进度 ------------------------- */

const run = {
  totalPapers: 0,
  papersDone: 0,
  pagesRead: 0,
  hits: 0,
  currentPage: 0,
  currentTotal: 0,
  cards: new Map(),
};

function updatePaperMetric() {
  $("m-papers").textContent = `${run.papersDone} / ${run.totalPapers || state.papers.length}`;
}

function updateMetrics() {
  updatePaperMetric();
  $("m-pages").textContent = String(run.pagesRead);
  $("m-hits").textContent = String(run.hits);
  const reviewCount = state.candidates.filter(isReview).length;
  $("m-review").textContent = String(reviewCount);
}

function setProgress(pct) {
  const value = Math.max(0, Math.min(100, Math.round(pct)));
  $("progress-fill").style.width = `${value}%`;
  $("progress-bar").setAttribute("aria-valuenow", String(value));
}

function updateProgress() {
  const total = run.totalPapers || state.papers.length || 1;
  const base = run.papersDone / total;
  const sub =
    run.currentTotal > 0
      ? (run.currentPage / run.currentTotal) / total
      : 0;
  setProgress((base + sub) * 100);
}

function setStatus(kind, text) {
  const pill = $("status-pill");
  pill.classList.remove("is-running", "is-done");
  if (kind === "running") pill.classList.add("is-running");
  if (kind === "done") pill.classList.add("is-done");
  const icon = pill.querySelector("svg, i");
  if (icon) {
    const name = kind === "running" ? "loader" : kind === "done" ? "circle-check" : "circle-dashed";
    const holder = document.createElement("i");
    holder.setAttribute("data-lucide", name);
    holder.setAttribute("aria-hidden", "true");
    icon.replaceWith(holder);
  }
  $("status-text").textContent = text;
  refreshIcons(pill);
}

/* ------------------------- 自动阅读（SSE） ------------------------- */

function makeReadCard(meta) {
  const el = document.createElement("li");
  el.className = "read-card";
  el.innerHTML = `
    <div class="read-card-head">
      <span class="read-card-title" title="${esc(meta.title || meta.file_name)}">
        ${esc(meta.index)}. ${esc(meta.title || meta.file_name)}
      </span>
      <span class="read-card-status chip">阅读中…</span>
    </div>
    <div class="read-card-body">
      <div class="page-strip"></div>
      <div class="preview-line">正在打开 PDF…</div>
    </div>`;
  return {
    el,
    chip: el.querySelector(".read-card-status"),
    strip: el.querySelector(".page-strip"),
    preview: el.querySelector(".preview-line"),
    dots: [],
  };
}

function setChip(chip, text, kind) {
  chip.className = `read-card-status chip${kind ? " " + kind : ""}`;
  chip.textContent = text;
}

function startRun() {
  if (state.running) return;
  state.running = true;
  $("run-btn").disabled = true;
  setStatus("running", "正在阅读…");

  run.totalPapers = state.papers.length;
  run.papersDone = 0;
  run.pagesRead = 0;
  run.hits = 0;
  run.currentPage = 0;
  run.currentTotal = 0;
  run.cards = new Map();
  updateMetrics();
  setProgress(0);

  const feed = $("reading-feed");
  feed.innerHTML = "";
  switchTab("read");

  const source = new EventSource("/api/run?pace=0.12");

  source.addEventListener("start", (event) => {
    const data = JSON.parse(event.data);
    run.totalPapers = data.papers || run.totalPapers;
    updatePaperMetric();
  });

  source.addEventListener("paper_start", (event) => {
    const data = JSON.parse(event.data);
    const card = makeReadCard(data);
    for (let i = 0; i < (data.pages || 0); i += 1) {
      const dot = document.createElement("span");
      dot.className = "page-dot";
      dot.title = `第 ${i + 1} 页`;
      card.strip.appendChild(dot);
      card.dots.push(dot);
    }
    feed.appendChild(card.el);
    feed.scrollTop = feed.scrollHeight;
    run.cards.set(data.paper_id, card);
    card.el.scrollIntoView({ block: "nearest" });
  });

  source.addEventListener("page", (event) => {
    const data = JSON.parse(event.data);
    const card = run.cards.get(data.paper_id);
    if (!card) return;
    const dot = card.dots[data.page - 1];
    if (dot) dot.classList.add("is-read");
    card.preview.textContent = data.preview || "…";
    run.pagesRead += 1;
    run.currentPage = data.page;
    run.currentTotal = data.total_pages;
    updateMetrics();
    updateProgress();
  });

  source.addEventListener("relevance", (event) => {
    const data = JSON.parse(event.data);
    const card = run.cards.get(data.paper_id);
    if (!card) return;
    const label =
      data.relevance === "related" ? "与分子电导相关" :
      data.relevance === "borderline" ? "可能相关，需确认" : "与分子电导不相关，跳过提取";
    const line = document.createElement("div");
    line.className = "hit-line relevance-line";
    line.innerHTML = `<i data-lucide="list-checks" aria-hidden="true"></i>
      <span>相关性：${esc(label)}</span>
      <span class="muted">得分 ${esc(data.score)}</span>`;
    card.el.querySelector(".read-card-body").appendChild(line);
    if (data.relevance === "unrelated") setChip(card.chip, "非分子电导", "warn");
    refreshIcons(line);
  });

  source.addEventListener("hits", (event) => {
    const data = JSON.parse(event.data);
    const card = run.cards.get(data.paper_id);
    if (card) {
      const dot = card.dots[data.page - 1];
      if (dot) dot.classList.add("has-hit");
      (data.samples || []).forEach((sample) => {
        const line = document.createElement("div");
        line.className = "hit-line";
        const label = sample.molecule_label ? `${esc(sample.molecule_label)} · ` : "";
        const g0 = sample.conductance_G0 ? `G/G₀ = ${esc(sample.conductance_G0)}` : "";
        line.innerHTML = `${label}<span class="hit-value">${esc(reportedValue(sample.conductance_as_reported, sample.reported_unit))}</span>
          <span class="muted">第 ${esc(data.page)} 页</span>
          <span class="tag">${esc(sample.match_kind)}</span>
          <span class="muted">${g0}</span>`;
        card.el.querySelector(".read-card-body").appendChild(line);
      });
    }
    run.hits += data.count || 0;
    updateMetrics();
  });

  source.addEventListener("paper_done", (event) => {
    const data = JSON.parse(event.data);
    const card = run.cards.get(data.paper_id);
    if (card) {
      if (data.status === "ok") {
        setChip(card.chip, `已提取 ${data.candidates} 条`, "ok");
      } else if (data.status === "skipped_unrelated") {
        setChip(card.chip, "非分子电导 · 已跳过", "warn");
      } else if (data.status === "no_text_layer") {
        setChip(card.chip, "需 OCR", "warn");
      } else {
        setChip(card.chip, "无文本候选", "warn");
      }
    }
    run.papersDone += 1;
    run.currentPage = 0;
    run.currentTotal = 0;
    updateMetrics();
    updateProgress();
  });

  source.addEventListener("warn", (event) => {
    const data = JSON.parse(event.data);
    const feed2 = $("reading-feed");
    const line = document.createElement("li");
    line.className = "read-card";
    line.innerHTML = `<div class="hit-line"><i data-lucide="circle-alert" aria-hidden="true"></i>
      <span>${esc(data.file_name || "")} · ${esc(data.message)}</span></div>`;
    feed2.appendChild(line);
    refreshIcons(line);
  });

  source.addEventListener("done", (event) => {
    const data = JSON.parse(event.data);
    source.close();
    finishRun(true, `完成：${data.papers} 篇 · ${data.candidates} 条候选`);
  });

  source.addEventListener("fatal", (event) => {
    const data = JSON.parse(event.data);
    source.close();
    finishRun(false, `无法运行：${data.message}`);
  });

  source.addEventListener("error", () => {
    // EventSource 在服务端正常结束时也会触发 error；若已收到 done 则忽略。
    if (!state.running) return;
    if (source.readyState === EventSource.CLOSED) {
      finishRun(false, "连接中断，请检查服务是否仍在运行");
    }
  });
}

async function finishRun(ok, message) {
  state.running = false;
  $("run-btn").disabled = false;
  setStatus(ok ? "done" : "idle", message);
  setProgress(100);
  await loadCandidates();
  await loadPapers();
  renderTable();
  renderConditions();
  renderMolecules();
  renderStructures();
  renderRelevance();
  updateMetrics();
}

/* ------------------------- 候选数据 ------------------------- */

async function loadCandidates() {
  try {
    const res = await fetch("/api/candidates");
    const data = await res.json();
    state.candidates = data.candidates || [];
    state.conditions = data.conditions || [];
    state.molecules = data.molecules || [];
    state.structures = data.structures || [];
    state.relevance = data.relevance || [];
    state.coverage = data.coverage || [];
    return true;
  } catch (err) {
    console.error("加载候选失败", err);
    return false;
  }
}

function rowMatches(row) {
  if (state.filters.onlyReview && !isReview(row)) return false;
  const q = state.filters.query.trim().toLowerCase();
  if (!q) return true;
  const haystack = [
    row.paper_id,
    row.file_name,
    row.journal,
    row.year,
    row.title,
    row.molecule_label,
    row.molecule_name,
    row.standard_name,
    row.configuration_or_state,
    row.condition_summary,
    row.condition_evidence,
    row.condition_binding,
    row.concentration,
    row.bias_voltage,
    row.electrode_potential,
    row.solvent,
    row.temperature,
    row.environment,
    row.light_exposure,
    row.series_resistor,
    row.pubchem_cid,
    row.smiles,
    row.inchi_key,
    row.structure_source,
    row.conductance_as_reported,
    row.conductance_G0,
    row.match_kind,
    row.evidence_quote,
  ]
    .join(" ")
    .toLowerCase();
  return haystack.includes(q);
}

function renderTable() {
  const body = $("data-body");
  const rows = state.candidates.filter(rowMatches);
  if (!state.candidates.length) {
    body.innerHTML = `<tr><td colspan="7" class="empty-hint">还没有数据，先运行一次自动阅读。</td></tr>`;
    return;
  }
  if (!rows.length) {
    body.innerHTML = `<tr><td colspan="7" class="empty-hint">没有符合筛选条件的记录。</td></tr>`;
    return;
  }
  body.innerHTML = rows
    .map((row, index) => {
      const review = isReview(row)
        ? `<button class="review-toggle is-review" type="button" data-candidate-id="${esc(row.candidate_id || "")}" title="点击设为已确认">待复核</button>`
        : `<button class="review-toggle is-ok" type="button" data-candidate-id="${esc(row.candidate_id || "")}" title="点击设为待复核">已确认</button>`;
      const editedMark = row.review_edited ? `<span class="review-edited">手动</span>` : "";
      return `
        <tr data-index="${index}">
          <td><span title="${esc(row.title || row.file_name)}">${esc(row.paper_id)}</span></td>
          <td class="num">${dash(row.page)}</td>
          <td>${dash(row.molecule_label)}</td>
          <td class="num">${esc(reportedValue(row.conductance_as_reported, row.reported_unit))}</td>
          <td class="num">${dash(row.conductance_G0)}</td>
          <td><span class="tag">${dash(row.match_kind)}</span></td>
          <td class="review-cell">
            <div class="review-field">${review}${editedMark}</div>
            <span class="review-status" role="status" aria-live="polite"></span>
          </td>
        </tr>`;
    })
    .join("");

  body.querySelectorAll("tr[data-index]").forEach((tr) => {
    tr.addEventListener("click", (ev) => {
      if (ev.target.closest(".review-cell")) return;
      const row = rows[Number(tr.dataset.index)];
      if (row) openDrawer(row);
    });
  });
  bindReviewToggles(body);
  refreshIcons(body);
}

function bindReviewToggles(body) {
  body.querySelectorAll(".review-toggle").forEach((btn) => {
    btn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      const row = state.candidates.find((r) => r.candidate_id === btn.dataset.candidateId);
      const next = isReview(row) ? "confirmed" : "review";
      submitCandidateReview(btn.dataset.candidateId, next, btn.closest(".review-cell"));
    });
  });
}

async function submitCandidateReview(candidateId, status, cell) {
  if (!candidateId) return;
  const statusEl = cell ? cell.querySelector(".review-status") : null;
  if (statusEl) {
    statusEl.textContent = "保存中…";
    statusEl.className = "review-status";
  }
  try {
    const res = await fetch("/api/candidate-review", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ candidate_id: candidateId, status }),
    });
    const data = await res.json().catch(() => ({}));
    if (!res.ok || !data.ok) throw new Error(data.error || `保存失败（${res.status}）`);
    const row = state.candidates.find((r) => r.candidate_id === candidateId);
    if (row) {
      row.needs_review = status === "confirmed" ? 0 : 1;
      row.review_edited = true;
    }
    renderTable();
    updateMetrics();
  } catch (err) {
    if (statusEl) {
      statusEl.textContent = err.message || "保存失败";
      statusEl.className = "review-status is-error";
    }
  }
}

/* ------------------------- 分子汇总 & 相关性 ------------------------- */

function moleculeMatches(row) {
  if (state.molFilters.onlyReview && !isReview(row)) return false;
  const q = state.molFilters.query.trim().toLowerCase();
  if (!q) return true;
  const haystack = [
    row.paper_id,
    row.file_name,
    row.journal,
    row.year,
    row.title,
    row.molecule_label,
    row.molecule_name,
    row.standard_name,
    row.configuration_or_state,
    row.condition_summary,
    row.condition_evidence,
    row.condition_binding,
    row.concentration,
    row.bias_voltage,
    row.electrode_potential,
    row.solvent,
    row.temperature,
    row.environment,
    row.light_exposure,
    row.series_resistor,
    row.pubchem_cid,
    row.smiles,
    row.inchi_key,
    row.structure_source,
    row.conductance_as_reported,
    row.conductance_G0,
    row.all_values_G0,
    row.review_notes,
  ]
    .join(" ")
    .toLowerCase();
  return haystack.includes(q);
}

function renderMolecules() {
  const body = $("molecule-body");
  if (!body) return;
  if (!state.molecules.length) {
    body.innerHTML = `<tr><td colspan="7" class="empty-hint">还没有分子级数据，先运行一次自动阅读。</td></tr>`;
    return;
  }
  const rows = state.molecules.filter(moleculeMatches);
  if (!rows.length) {
    body.innerHTML = `<tr><td colspan="7" class="empty-hint">没有符合筛选条件的分子。</td></tr>`;
    return;
  }
  body.innerHTML = rows
    .map((row, index) => {
      const review = isReview(row)
        ? `<span class="tag review">待复核</span>`
        : `<span class="tag ok">已确认</span>`;
      const edited = row.label_edited
        ? `<span class="label-edited">已手动命名</span>`
        : "";
      return `
        <tr data-index="${index}">
          <td><span title="${esc(row.title || row.file_name)}">${esc(row.paper_id)}</span></td>
          <td class="mol-label-cell">
            <div class="mol-label-field">
              <input class="mol-label-input" type="text" maxlength="60"
                data-row-id="${esc(row.row_id)}"
                value="${esc(row.molecule_label || "")}"
                placeholder="未标注 · 手动命名"
                aria-label="分子名称" />
              <button class="mol-save" type="button" data-row-id="${esc(row.row_id)}"
                title="保存名称" aria-label="保存名称">
                <i data-lucide="check" aria-hidden="true"></i>
              </button>
            </div>
            <span class="mol-label-status" role="status" aria-live="polite"></span>
            ${edited}
          </td>
          <td class="num">${esc(dash(row.conductance_G0))}</td>
          <td class="num">${esc(reportedValue(row.conductance_as_reported, row.reported_unit))}</td>
          <td class="num">${esc(dash(row.n_measurements))}</td>
          <td class="num">${esc(dash(row.n_distinct_values))}</td>
          <td class="review-cell">${review}</td>
        </tr>`;
    })
    .join("");
  body.querySelectorAll("tr[data-index]").forEach((tr) => {
    tr.addEventListener("click", (ev) => {
      if (ev.target.closest(".mol-label-cell")) return;
      const row = rows[Number(tr.dataset.index)];
      if (row) openDrawer(row);
    });
  });
  bindMoleculeEditors(body);
  refreshIcons(body);
}

function bindMoleculeEditors(body) {
  body.querySelectorAll(".mol-label-input").forEach((input) => {
    const cell = input.closest(".mol-label-cell");
    const submit = () => submitMoleculeLabel(input.dataset.rowId, input.value, cell);
    input.addEventListener("click", (ev) => ev.stopPropagation());
    input.addEventListener("keydown", (ev) => {
      if (ev.key === "Enter") {
        ev.preventDefault();
        submit();
      }
    });
    const btn = cell ? cell.querySelector(".mol-save") : null;
    if (btn) {
      btn.addEventListener("click", (ev) => {
        ev.stopPropagation();
        submit();
      });
    }
  });
}

async function submitMoleculeLabel(rowId, value, cell) {
  if (!rowId) return;
  const status = cell ? cell.querySelector(".mol-label-status") : null;
  const label = (value || "").trim();
  if (status) {
    status.textContent = "保存中…";
    status.className = "mol-label-status";
  }
  try {
    const res = await fetch("/api/molecule-label", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ row_id: rowId, label }),
    });
    const data = await res.json().catch(() => ({}));
    if (!res.ok || !data.ok) throw new Error(data.error || `保存失败（${res.status}）`);
    state.molecules = data.molecules || state.molecules;
    state.candidates = data.candidates || state.candidates;
    state.conditions = data.conditions || state.conditions;
    state.structures = data.structures || state.structures;
    renderTable();
    renderMolecules();
    renderConditions();
    renderStructures();
  } catch (err) {
    if (status) {
      status.textContent = err.message || "保存失败";
      status.className = "mol-label-status is-error";
    }
  }
}

/* ------------------------- 逐值实验条件 ------------------------- */

function searchableText(row, fields) {
  return fields
    .map((field) => (row[field] == null ? "" : String(row[field])))
    .join(" ")
    .toLowerCase();
}

function conditionMatches(row) {
  const q = state.condFilters.query.trim().toLowerCase();
  if (!q) return true;
  return searchableText(row, [
    "paper_id",
    "file_name",
    "title",
    "journal",
    "year",
    "molecule_label",
    "standard_name",
    "conductance_as_reported",
    "reported_unit",
    "conductance_G0",
    "configuration_or_state",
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
  ]).includes(q);
}

function renderConditions() {
  const body = $("condition-body");
  if (!body) return;
  if (!state.conditions.length) {
    body.innerHTML = `<tr><td colspan="10" class="empty-hint">还没有逐值条件数据，先运行一次自动阅读。</td></tr>`;
    return;
  }
  const rows = state.conditions.filter(conditionMatches);
  if (!rows.length) {
    body.innerHTML = `<tr><td colspan="10" class="empty-hint">没有符合筛选条件的实验条件记录。</td></tr>`;
    return;
  }
  body.innerHTML = rows
    .map((row, index) => {
      const standard =
        row.standard_name && row.standard_name !== row.molecule_label
          ? `<span class="cell-sub" title="${esc(row.standard_name)}">${esc(row.standard_name)}</span>`
          : "";
      const g0 = row.conductance_G0
        ? `<span class="cell-sub">G/G₀ ${esc(row.conductance_G0)}</span>`
        : "";
      return `
        <tr data-index="${index}">
          <td><span title="${esc(row.title || row.file_name)}">${esc(row.paper_id)}</span></td>
          <td><span class="cell-main">${dash(row.molecule_label)}</span>${standard}</td>
          <td class="num">
            <span class="cell-main">${esc(reportedValue(row.conductance_as_reported, row.reported_unit))}</span>
            ${g0}
          </td>
          <td class="cell-summary" title="${esc(row.condition_summary || "")}">${dash(row.condition_summary)}</td>
          <td>${dash(row.configuration_or_state)}</td>
          <td>${dash(row.concentration)}</td>
          <td>${dash(row.bias_voltage)}</td>
          <td>${dash(row.solvent)}</td>
          <td>${dash(row.temperature)}</td>
          <td><span class="tag">${dash(row.condition_binding)}</span></td>
        </tr>`;
    })
    .join("");
  body.querySelectorAll("tr[data-index]").forEach((tr) => {
    tr.addEventListener("click", () => {
      const row = rows[Number(tr.dataset.index)];
      if (row) openDrawer(row);
    });
  });
}

/* ------------------------- 分子结构 ------------------------- */

const STRUCTURE_SOURCE_LABEL = {
  pubchem: "PubChem",
  si_name: "SI 命名",
  paper_name: "论文命名",
  manual_override: "人工覆盖",
  unresolved: "未解析",
};

function structureMatches(row) {
  const q = state.structFilters.query.trim().toLowerCase();
  if (!q) return true;
  return searchableText(row, [
    "paper_id",
    "file_name",
    "title",
    "journal",
    "year",
    "molecule_label",
    "molecule_name",
    "standard_name",
    "configuration_or_state",
    "condition_summary",
    "pubchem_cid",
    "smiles",
    "inchi_key",
    "structure_source",
  ]).includes(q);
}

function linkedMoleculeRowId(row) {
  const linked = String(row.molecule_row_ids || "")
    .split(/[;,]/)
    .map((item) => item.trim())
    .filter(Boolean);
  return linked[0] || String(row.row_id || "");
}

function structureImageMarkup(row) {
  if (!row.pubchem_cid || !row.structure_image) {
    return `<div class="structure-thumb is-empty"><span class="structure-missing">无结构图</span></div>`;
  }
  const url = `/api/structure-image?cid=${encodeURIComponent(row.pubchem_cid)}`;
  return `
    <div class="structure-thumb">
      <img src="${url}" alt="${esc(row.standard_name || row.molecule_label || "分子结构")}"
        loading="lazy" onerror="this.style.display='none';this.nextElementSibling.hidden=false;" />
      <span class="structure-missing" hidden>无结构图</span>
    </div>`;
}

function renderStructures() {
  const body = $("structure-body");
  if (!body) return;
  if (!state.structures.length) {
    body.innerHTML = `<tr><td colspan="9" class="empty-hint">还没有分子结构数据，先运行一次自动阅读。</td></tr>`;
    return;
  }
  const rows = state.structures.filter(structureMatches);
  if (!rows.length) {
    body.innerHTML = `<tr><td colspan="9" class="empty-hint">没有符合筛选条件的分子结构。</td></tr>`;
    return;
  }
  body.innerHTML = rows
    .map((row, index) => {
      const source = STRUCTURE_SOURCE_LABEL[row.structure_source] || row.structure_source || "—";
      const cid = row.pubchem_cid
        ? `<a class="pubchem-link" href="https://pubchem.ncbi.nlm.nih.gov/compound/${encodeURIComponent(row.pubchem_cid)}"
             target="_blank" rel="noopener">${esc(row.pubchem_cid)}</a>`
        : "—";
      const edited = row.label_edited ? `<span class="label-edited">已手动命名</span>` : "";
      return `
        <tr data-index="${index}">
          <td><span title="${esc(row.title || row.file_name)}">${esc(row.paper_id)}</span></td>
          <td class="mol-label-cell">
            <div class="mol-label-field">
              <input class="mol-label-input" type="text" maxlength="60"
                data-row-id="${esc(linkedMoleculeRowId(row))}"
                value="${esc(row.molecule_label || "")}"
                placeholder="未标注 · 手动命名"
                aria-label="分子标号" />
              <button class="mol-save" type="button" data-row-id="${esc(linkedMoleculeRowId(row))}"
                title="保存名称并重新解析结构" aria-label="保存名称并重新解析结构">
                <i data-lucide="check" aria-hidden="true"></i>
              </button>
            </div>
            <span class="mol-label-status" role="status" aria-live="polite"></span>
            ${edited}
          </td>
          <td class="cell-name" title="${esc(row.standard_name || "")}">${dash(row.standard_name)}</td>
          <td class="cell-name" title="${esc(row.molecule_name || "")}">${dash(row.molecule_name)}</td>
          <td class="num">${cid}</td>
          <td class="cell-code" title="${esc(row.smiles || "")}">${dash(row.smiles)}</td>
          <td class="cell-code" title="${esc(row.inchi_key || "")}">${dash(row.inchi_key)}</td>
          <td><span class="tag">${esc(source)}</span></td>
          <td>${structureImageMarkup(row)}</td>
        </tr>`;
    })
    .join("");
  body.querySelectorAll("tr[data-index]").forEach((tr) => {
    tr.addEventListener("click", (ev) => {
      if (ev.target.closest(".mol-label-cell, a")) return;
      const row = rows[Number(tr.dataset.index)];
      if (row) openDrawer(row);
    });
  });
  bindMoleculeEditors(body);
  refreshIcons(body);
}

const RELEVANCE_LABEL = {
  related: "相关",
  borderline: "待确认",
  unrelated: "不相关",
};

function renderRelevance() {
  const list = $("rel-list");
  if (!list) return;
  if (!state.relevance.length) {
    list.innerHTML = `<li class="empty-hint">运行后这里显示每篇论文是否与分子电导相关。</li>`;
    $("rel-count").textContent = "—";
    return;
  }
  const order = { related: 0, borderline: 1, unrelated: 2 };
  const rows = [...state.relevance].sort(
    (a, b) => (order[a.relevance] ?? 9) - (order[b.relevance] ?? 9)
  );
  const counts = { related: 0, borderline: 0, unrelated: 0 };
  rows.forEach((row) => {
    counts[row.relevance] = (counts[row.relevance] || 0) + 1;
  });
  $("rel-count").textContent =
    `相关 ${counts.related} · 待确认 ${counts.borderline} · 不相关 ${counts.unrelated}`;
  list.innerHTML = rows
    .map((row) => {
      const kind = row.relevance === "related" ? "ok" : row.relevance === "borderline" ? "warn" : "";
      const label = RELEVANCE_LABEL[row.relevance] || row.relevance || "—";
      const signals = row.matched_signals ? ` · ${esc(row.matched_signals)}` : "";
      return `
        <li class="rel-item">
          <span class="chip ${kind}">${esc(label)}</span>
          <span class="rel-title" title="${esc(row.title || row.file_name)}">${esc(row.paper_id)} · ${esc(row.title || row.file_name)}</span>
          <span class="muted rel-meta">得分 ${esc(dash(row.relevance_score))}${signals}</span>
        </li>`;
    })
    .join("");
}

/* ------------------------- 证据抽屉 ------------------------- */

function fact(label, value) {
  const text = String(value == null ? "" : value).trim();
  if (!text) return "";
  return `<dt>${esc(label)}</dt><dd>${esc(text)}</dd>`;
}

function openDrawer(row) {
  const drawer = $("drawer");
  $("drawer-evidence").textContent = row.evidence_quote || "（本条没有记录到原文片段）";
  $("drawer-facts").innerHTML = [
    fact("论文", row.title || row.file_name),
    fact("期刊 / 年份", [row.journal, row.year].filter(Boolean).join(" · ")),
    fact("DOI", row.doi),
    fact("页码", row.page),
    fact("小节", row.section),
    fact("图 / 表", row.figure_table),
    fact("分子标号", row.molecule_label),
    fact("分子名称", row.molecule_name),
    fact("标准名称", row.standard_name),
    fact("构型 / 状态", row.configuration_or_state),
    fact("实验条件摘要", row.condition_summary),
    fact("条件绑定来源", row.condition_binding),
    fact("条件证据", row.condition_evidence),
    fact("测量方法", row.measurement_method),
    fact("电极", row.electrode),
    fact("锚定基", row.anchor_group),
    fact("浓度", row.concentration),
    fact("偏压", row.bias_voltage),
    fact("电极电位", row.electrode_potential),
    fact("溶剂", row.solvent),
    fact("温度", row.temperature),
    fact("环境", row.environment),
    fact("光照条件", row.light_exposure),
    fact("串联电阻", row.series_resistor),
    fact("PubChem CID", row.pubchem_cid),
    fact("SMILES", row.smiles),
    fact("InChIKey", row.inchi_key),
    fact("结构来源", row.structure_source),
    fact("原文数值", reportedValue(row.conductance_as_reported, row.reported_unit)),
    fact("换算 G/G₀", row.conductance_G0),
    fact("log10(G/G₀)", row.log10_G_G0),
    fact("全部数值 (G₀)", row.all_values_G0),
    fact("测量条数", row.n_measurements),
    fact("不同数值数", row.n_distinct_values),
    fact("误差 / 范围", row.error_or_range),
    fact("样本量", row.sample_size),
    fact("温度", row.temperature),
    fact("溶剂", row.solvent),
    fact("上下文类型", row.context_type),
    fact("识别规则", row.match_kind),
    fact("置信度", row.confidence),
    fact("复核状态", isReview(row) ? "待人工复核" : "已确认"),
    fact("复核备注", row.review_notes),
  ]
    .filter(Boolean)
    .join("");

  const img = $("drawer-image");
  const hasStructureImage = row.pubchem_cid && row.structure_image;
  if (row.page && row.paper_id) {
    img.innerHTML = `<img src="/api/page-image?paper=${encodeURIComponent(row.paper_id)}&page=${encodeURIComponent(row.page)}" alt="第 ${esc(row.page)} 页" />`;
  } else if (hasStructureImage) {
    img.innerHTML = structureImageMarkup(row);
  } else {
    img.innerHTML = `<div class="thumb-placeholder">页面预览</div>`;
  }

  drawer.classList.add("is-open");
  drawer.setAttribute("aria-hidden", "false");
  $("scrim").hidden = false;
}

function closeDrawer() {
  $("drawer").classList.remove("is-open");
  $("drawer").setAttribute("aria-hidden", "true");
  $("scrim").hidden = true;
}

/* ------------------------- 原文视图 ------------------------- */

async function openPaper(paperId) {
  const paper = state.papers.find((p) => p.paper_id === paperId);
  switchTab("source");
  markActivePaper(paperId);
  // 移动端是单列布局：文献库在上、原文面板在下，切换后把面板滚入视野。
  if (window.matchMedia("(max-width: 840px)").matches) {
    window.setTimeout(() => {
      $("panel-source").scrollIntoView({ behavior: "smooth", block: "start" });
    }, 60);
  }
  $("source-title").textContent = paper ? paper.title || paper.file_name : paperId;
  $("source-meta").textContent = paper
    ? [paper.journal, paper.year, paper.file_name].filter(Boolean).join(" · ")
    : paperId;
  $("page-text").textContent = "正在读取论文正文…";
  $("page-preview").innerHTML = `<div class="thumb-placeholder">页面预览加载中…</div>`;
  $("source-pager").hidden = true;

  state.source = { paper: paperId, pages: [], index: 0 };
  try {
    const res = await fetch(`/api/paper-pages?paper=${encodeURIComponent(paperId)}`);
    const data = await res.json();
    state.source.pages = data.pages || [];
  } catch (err) {
    $("page-text").textContent = `读取失败：${err.message}`;
    return;
  }
  if (!state.source.pages.length) {
    $("page-text").textContent = "这篇 PDF 没有可提取的文本层（可能是扫描件，需要先做 OCR）。";
    $("page-preview").innerHTML = `<div class="thumb-placeholder">无法渲染页面</div>`;
    return;
  }
  $("source-pager").hidden = false;
  renderSourcePage();
}

function renderSourcePage() {
  const { paper, pages, index } = state.source;
  if (!pages.length) return;
  $("page-text").textContent = pages[index] || "（本页无文本）";
  $("page-label").textContent = `${index + 1} / ${pages.length}`;
  $("page-preview").innerHTML = `<img src="/api/page-image?paper=${encodeURIComponent(paper)}&page=${index + 1}" alt="第 ${index + 1} 页" />`;
  $("page-prev").disabled = index === 0;
  $("page-next").disabled = index === pages.length - 1;
}

function stepPage(delta) {
  const next = state.source.index + delta;
  if (next < 0 || next >= state.source.pages.length) return;
  state.source.index = next;
  renderSourcePage();
}

/* ------------------------- 标签页 ------------------------- */

const TABS = ["read", "data", "conditions", "molecules", "structures", "source"];

function switchTab(name) {
  if (!TABS.includes(name)) return;
  TABS.forEach((tab) => {
    const isActive = tab === name;
    $(`tab-${tab}`).classList.toggle("is-active", isActive);
    $(`tab-${tab}`).setAttribute("aria-selected", String(isActive));
    $(`panel-${tab}`).hidden = !isActive;
  });
}

/* ------------------------- 事件绑定 ------------------------- */

function bindEvents() {
  $("run-btn").addEventListener("click", startRun);
  $("tab-read").addEventListener("click", () => switchTab("read"));
  $("tab-data").addEventListener("click", () => switchTab("data"));
  $("tab-conditions").addEventListener("click", () => switchTab("conditions"));
  $("tab-molecules").addEventListener("click", () => switchTab("molecules"));
  $("tab-structures").addEventListener("click", () => switchTab("structures"));
  $("tab-source").addEventListener("click", () => switchTab("source"));

  $("upload-btn").addEventListener("click", () => $("file-input").click());
  $("file-input").addEventListener("change", async (event) => {
    await uploadFiles(event.target.files);
    event.target.value = "";
  });
  $("doi-btn").addEventListener("click", fetchByDoi);
  $("doi-input").addEventListener("keydown", (event) => {
    if (event.key === "Enter") {
      event.preventDefault();
      fetchByDoi();
    }
  });

  $("data-search").addEventListener("input", (event) => {
    state.filters.query = event.target.value;
    renderTable();
  });
  $("only-review").addEventListener("change", (event) => {
    state.filters.onlyReview = event.target.checked;
    renderTable();
  });
  $("cond-search").addEventListener("input", (event) => {
    state.condFilters.query = event.target.value;
    renderConditions();
  });
  $("mol-search").addEventListener("input", (event) => {
    state.molFilters.query = event.target.value;
    renderMolecules();
  });
  $("mol-only-review").addEventListener("change", (event) => {
    state.molFilters.onlyReview = event.target.checked;
    renderMolecules();
  });
  $("struct-search").addEventListener("input", (event) => {
    state.structFilters.query = event.target.value;
    renderStructures();
  });

  $("drawer-close").addEventListener("click", closeDrawer);
  $("scrim").addEventListener("click", closeDrawer);
  document.addEventListener("keydown", (event) => {
    if (event.key === "Escape") closeDrawer();
  });

  $("page-prev").addEventListener("click", () => stepPage(-1));
  $("page-next").addEventListener("click", () => stepPage(1));
}

/* ------------------------- 启动 ------------------------- */

async function init() {
  window.__refreshIcons = refreshIcons;
  bindEvents();
  refreshIcons(document);
  await loadPapers();
  await loadCandidates();
  renderTable();
  renderConditions();
  renderMolecules();
  renderStructures();
  renderRelevance();
  updateMetrics();
  setProgress(0);
}

document.addEventListener("DOMContentLoaded", init);
