# Agent 1.0：高水平化学论文实验数据提取

这份手册的目标很具体：让你在明天之前，用一个能看懂、能运行、能审计的
Python 智能体，从 10 篇 Angew、JACS 或同级别论文中提取分子电导数据，
保留原文证据，并输出 CSV 和 Excel。

Agent 1.0 不做“全自动读懂一切”。它做的是更可靠的第一版：

1. 读取指定文件夹里的 PDF。
2. 按页提取文本。
3. 用规则识别分子电导数值，例如 `1.5 x 10^-4 G0`、`2.3 nS`、
   `log(G/G0) = -4.2`。
4. 统一换算为 `G0`，并保留原始写法和页码。
5. 截取数值附近原文作为证据。
6. 输出可筛选、可复核的 CSV 和 XLSX。
7. 对不确定行标记 `needs_review = 1`，等你人工确认。

这个版本的价值不是“取代人”，而是把 10 篇论文里需要逐页找的数字先集中到
一张表里。你只需要复核，不需要从零开始翻 PDF。

## 1. 明天前的交付物

最终至少交付这些东西：

```text
agent1_chemical_extraction/
  papers/
    paper_manifest.csv
    *.pdf
  outputs/
    conductance_candidates.csv
    conductance_candidates.xlsx
    coverage.csv
    review_log.csv
  work/
    text/
      *.txt
  agent1.py
  README.zh-CN.md
```

`conductance_candidates.csv` 是机器初稿。

`coverage.csv` 是每篇论文的覆盖情况。它告诉你每个 PDF 有没有文本层、
提取到几行候选、状态是 `ok` 还是需要处理，避免把“没提取到”误当成
“论文里没有数据”。

`review_log.csv` 是你的人工复核记录。可以用 `conductance_candidates.csv`
复制一份，然后填写 `reviewer`、`review_notes`，并把确认过的行改为
`needs_review = 0`。

## 2. 六小时执行表

| 时间 | 任务 | 完成标志 |
|---|---|---|
| 0:00-0:45 | 安装环境，跑通 `doctor` 和 `init` | 能看到 Python、pdftotext、openpyxl 状态 |
| 0:45-1:45 | 选 10 篇论文并下载 PDF | `papers/` 里正好有 10 个 PDF |
| 1:45-2:15 | 填写 `paper_manifest.csv` | 每篇论文有 DOI、期刊、年份、标题 |
| 2:15-2:45 | 运行 `text` 模式 | `work/text/` 下每篇论文有一个 txt |
| 2:45-3:15 | 运行 `extract` 模式 | 得到 CSV、XLSX 初稿和 `coverage.csv` |
| 3:15-5:00 | 逐篇人工复核 | 每个数字都有页码、原文证据、单位换算 |
| 5:00-5:30 | 补漏和去重 | 没有重复行，没有把器件指标误当分子电导 |
| 5:30-6:00 | 导出最终表格和简短报告 | 10 篇论文全部有记录或明确标记无数据 |

如果时间不够，优先完成“10 篇论文都能读、都能出候选行、都能追溯证据”，
不要一开始追求图表自动读数。

## 3. 怎么选 10 篇论文

### 3.1 入选标准

优先选同时满足下面条件的论文：

1. 期刊是 JACS、Angew. Chem. Int. Ed.，或更高水平的 Nature Chemistry、
   Nature Materials、Nature Nanotechnology、Science 等。
2. 论文有明确的单分子电导、分子结电导、分子线电导或单层电导数据。
3. PDF 有可复制文本，不是纯扫描图片。可以先打开 PDF，用鼠标选中一句话，
   如果能选中，通常有文本层。
4. 数据以正文、表格、图注或 Supporting Information 中的数字出现。
5. 有明确的分子编号，例如 compound 1、1a、TPD、BPD，便于对应到数据行。

不建议一开始选：

1. 纯综述。综述适合建立概念，不适合作为实验数据提取对象。
2. 纯理论计算论文，除非你明确要提取计算电导。
3. 只有一张电导图、正文完全不写数值的论文。图线读数应放到 Agent 1.1。
4. 和你目标体系无关的论文，否则复核成本会很高。

### 3.2 推荐检索式

在 Web of Science、Scopus、Google Scholar 或 Crossref 中检索：

```text
"single-molecule conductance" AND ("break junction" OR "molecular junction")
```

```text
"molecular conductance" AND ("JACS" OR "Angewandte")
```

```text
"single-molecule junction" AND ("G0" OR "nS" OR "conductance")
```

时间范围建议先限定在 2018-2024。2025-2026 的新论文也可以，但下载和
Supporting Information 可能不完整，明天前优先用稳定可得的论文。

### 3.3 可直接作为候选的真实论文

下面这些条目来自工作区已有的文献清单和公开 Crossref 元数据。它们不是
唯一答案，但它们都围绕分子电导或分子结输运，适合用来搭建第一批数据集。

优先选前 8 篇里符合你期刊要求的：

| 优先级 | 论文 | 期刊 | 年份 | DOI |
|---|---|---|---|---|
| 1 | Fluctuation in Interface and Electronic Structure of Single-Molecule Junctions Investigated by Current versus Bias Voltage Characteristics | JACS | 2018 | 10.1021/jacs.7b13694 |
| 2 | Anti-resonance features of destructive quantum interference in single-molecule thiophene junctions achieved by electrochemical gating | Nature Materials | 2019 | 10.1038/s41563-018-0265-4 |
| 3 | Structure-Independent Conductance of Thiophene-Based Single-Stacking Junctions | Angew. Chem. Int. Ed. | 2020 | 10.1002/anie.201913344 |
| 4 | Vertical Step-Growth Polymerization Driven by Electrochemical Stimuli from an Electrode | Angew. Chem. Int. Ed. | 2018 | 10.1002/anie.201809567 |
| 5 | Crystalline Unipolymer Monolayer with High Modulus and Conductivity | Angew. Chem. Int. Ed. | 2023 | 10.1002/anie.202216838 |
| 6 | Connections to the Electrodes Control the Transport Mechanism in Single-Molecule Transistors | Angew. Chem. Int. Ed. | 2024 | 10.1002/anie.202401323 |
| 7 | Conductance Evolution of Photoisomeric Single-Molecule Junctions under Ultraviolet Irradiation and Mechanical Stretching | JACS | 2024 | 10.1021/jacs.3c13752 |
| 8 | Potential-Induced High-Conductance Transport Pathways through Single-Molecule Junctions | JACS | 2019 | 10.1021/jacs.9b05448 |
| 9 | Single-Molecule Conductance through an Isoelectronic B-N Substituted Phenanthrene Junction | JACS | 2020 | 10.1021/jacs.0c00879 |
| 10 | Single-Molecule Conductance of 1,4-Azaborine Derivatives as Models of BN-doped PAHs | Angew. Chem. Int. Ed. | 2021 | 10.1002/anie.202014194 |
| 11 | Controlling Single Molecule Conductance by a Locally Induced Chemical Reaction on Individual Thiophene Units | Angew. Chem. Int. Ed. | 2020 | 10.1002/anie.201915200 |
| 12 | Achieving Efficient Multichannel Conductance in Through-Space Conjugated Single-Molecule Parallel Circuits | Angew. Chem. Int. Ed. | 2020 | 10.1002/anie.202000061 |

备用条目，如果前 12 篇中有些无法下载或没有可用文本：

| 论文 | 期刊 | 年份 | DOI |
|---|---|---|---|
| Composition and sequence-controlled conductance of crystalline unimolecular monolayers | Science Advances | 2023 | 10.1126/sciadv.adh0667 |
| Flicker Noise as a Probe of Electronic Interaction at Metal-Single Molecule Interfaces | Nano Letters | 2015 | 10.1021/acs.nanolett.5b01270 |
| Efficient Molecular Rectification in Metal-Molecules-Semimetal Junctions | J. Phys. Chem. Lett. | 2024 | 10.1021/acs.jpclett.4c02900 |
| Integrated molecular diode as 10 MHz half-wave rectifier based on an organic nanostructure heterojunction | Nature Communications | 2020 | 10.1038/s41467-020-17352-9 |

### 3.4 下载和命名

用学校图书馆、VPN、出版社页面或作者公开版本下载。不要用来源不明的
论文包。保存到：

```text
agent1_chemical_extraction/papers/
```

文件名建议统一为：

```text
FirstAuthor_Year_Journal_Keyword.pdf
```

例如：

```text
Isshiki_2018_JACS_Fluctuation.pdf
Li_2020_Angew_Thiophene.pdf
Tan_2024_JACS_Photoisomeric.pdf
```

### 3.5 填 `paper_manifest.csv`

打开 `papers/paper_manifest.csv`，每篇论文填一行：

```text
paper_id,file_name,doi,title,journal,year,authors,access_date,source_url,license,notes
```

最少填这些列：

1. `paper_id`：建议用文件名去掉 `.pdf`。
2. `file_name`：必须和实际 PDF 文件名完全一致。
3. `doi`：从论文首页或出版社页面复制。
4. `title`：论文标题。
5. `journal`：期刊名。
6. `year`：年份。

如果 `paper_manifest.csv` 没填完整，脚本仍能运行，但输出的 DOI、标题和
期刊列可能为空。人工复核时再补也可以。

## 4. 环境安装

这个仓库已经有 `uv` 配置和 `openpyxl`。在仓库根目录运行：

```bash
cd /Users/wushangxuan/Documents/ChatGPT/ai
uv run python agent1_chemical_extraction/agent1.py doctor
```

如果一切正常，你会看到 Python 版本和 pdftotext 路径。

如果 pdftotext 显示 `NOT FOUND`，先安装 Poppler：

```bash
brew install poppler
```

如果 openpyxl 显示 `NOT FOUND`，运行：

```bash
uv add openpyxl
```

如果你不想用 `uv`，也可以：

```bash
python3 -m pip install openpyxl
python3 agent1_chemical_extraction/agent1.py doctor
```

注意：PDF 文本提取优先用 `pdftotext`。没有 Poppler 时，脚本会尝试
`pypdf`。两条路都没有时，脚本会给出明确报错。

## 5. 第一次运行

### 5.1 初始化目录

```bash
cd /Users/wushangxuan/Documents/ChatGPT/ai/agent1_chemical_extraction
uv run python agent1.py init
```

### 5.2 把 10 篇 PDF 放进 `papers/`

确认：

```bash
ls papers/*.pdf
```

### 5.3 先只提取文本

```bash
uv run python agent1.py text --pdf-dir papers --out-dir work/text
```

打开 `work/text/`，重点检查：

1. 每篇论文是否都生成了 txt。
2. 文本里能不能搜到 `conductance`、`G0`、`nS`、`log`。
3. 页码分隔是否大致正确。
4. 有没有乱码或大量空页。

这一步很关键。只要文本层不可用，后面的规则提取就不会可靠。

## 6. 提取电导数据

运行：

```bash
uv run python agent1.py extract \
  --pdf-dir papers \
  --manifest papers/paper_manifest.csv \
  --out outputs/conductance_candidates.csv \
  --xlsx outputs/conductance_candidates.xlsx \
  --coverage-out outputs/coverage.csv
```

输出列的含义：

| 列 | 含义 |
|---|---|
| `paper_id` | 论文稳定编号 |
| `file_name` | PDF 文件名 |
| `doi` | DOI |
| `page` | 证据所在 PDF 页码 |
| `section` | 最接近的章节标题 |
| `figure_table` | 附近的 Figure、Table 或 Scheme 标签 |
| `molecule_label` | 论文里的分子编号，例如 compound 1、1a |
| `measurement_method` | STM-BJ、MCBJ、EC-STMBJ、EGaIn、CP-AFM 等 |
| `electrode` | 电极材料或平台 |
| `anchor_group` | 锚定基团 |
| `conductance_as_reported` | 论文里原始数值写法 |
| `reported_unit` | 原始单位或标度 |
| `conductance_G0` | 统一换算后的 G0 值 |
| `log10_G_G0` | log10(G/G0) |
| `error_or_range` | 误差或范围 |
| `sample_size` | 结数、曲线数或器件数 |
| `temperature` | 温度条件 |
| `solvent` | 溶剂或环境 |
| `context_type` | 语境类型：`single-molecule`、`molecular-assembly` 或 `unclear` |
| `match_kind` | 命中的规则：`scientific_g0`、`power_g0`、`direct_g0`、`siemens`、`log_g0` 或 `conductance_unit` |
| `evidence_quote` | 原文证据 |
| `confidence` | 规则置信度 |
| `needs_review` | 1 表示必须人工复核 |
| `reviewer` | 复核人 |
| `review_notes` | 复核备注 |

除了候选行 CSV，脚本还会写一份 `coverage.csv`，每篇论文一行：

| 列 | 含义 |
|---|---|
| `paper_id` | 论文稳定编号 |
| `file_name` | PDF 文件名 |
| `pages` | 提取到的页数，`0` 表示没有文本层 |
| `candidate_rows` | 这篇论文提取到多少行候选 |
| `status` | 覆盖状态，见下表 |
| `notes` | 状态说明 |

`status` 的三种取值：

| 状态 | 含义 | 你要做什么 |
|---|---|---|
| `ok` | 有文本层，且找到至少一行候选 | 进入人工复核 |
| `no_numeric_candidate_in_text` | 有文本层，但正文没找到数字 | 检查图、表或 Supporting Information，必要时补行 |
| `no_text_layer` | 没有文本层，多半是扫描版 | 先 OCR，再重跑 `text` 和 `extract` |

单位换算约定：

```text
1 G0 = 77.4809 microsiemens
1 nS = 0.001 microsiemens
1 microsiemens = 1 / 77.4809 G0
1 mS = 1000 / 77.4809 G0
```

`log(G/G0) = -4.2` 会换算成：

```text
G/G0 = 10^-4.2
```

## 7. 人工复核怎么做

Agent 1.0 的目标是减少搜索时间，不是替你判断科学含义。每个数字都要做
下面四步：

复核直接编辑 `outputs/review_log.csv`（它已经是 `conductance_candidates.csv`
的副本）。`needs_review = 0` 只代表“规则置信度高、分子标号清晰、数值在
0 < G/G0 ≤ 1 的物理范围内”，仍然要按下面四步亲眼核对；`needs_review = 1`
包括低置信度、没识别到分子标号、数值缺失或大于 1 G0（多半是单位/串列误报）
三类情况。

1. 打开论文 PDF，跳到 `page` 列指定页。
2. 在 `evidence_quote` 里找到对应句子，确认它真的包含这个数字。
3. 确认 `molecule_label` 对应的是哪个分子。必要时把 `molecule_name` 补上。
4. 确认单位和上下文。特别是：
   - 这是单分子结，还是单层、薄膜、器件？
   - 这是电导，还是电流、电导率、跨导、迁移率？
   - 这是单个值，还是范围、平均值、误差条？
   - 温度、溶剂、门电压、偏压是否写清楚？

复核后编辑 CSV：

1. 把确认行改为 `needs_review = 0`。
2. 填 `reviewer`。
3. 在 `review_notes` 写“已核对页码和单位”或写修正内容。
4. 如果一行是误报，不要删除，改为 `review_notes = excluded: not molecular conductance`，
   方便审计。
5. 如果某个分子在图里但正文没有数字，新增一行，`source` 信息写在
   `review_notes`，并把 `needs_review` 保持为 1。

## 8. 质量门槛

明天前至少满足这五条：

1. `papers/` 里有 10 篇 PDF，且 `outputs/coverage.csv` 里 10 篇都能对上号：
   要么是 `ok`，要么已明确写出原因（`no_text_layer`、
   `no_numeric_candidate_in_text`）。
2. 每篇论文至少有一行记录，或者在 `coverage.csv` 的 `notes` 里明确写出
   “该论文无可用分子电导数据”。
3. 每个 `conductance_G0` 都有 `page` 和 `evidence_quote`。
4. 每个 `conductance_G0` 都做过一次人工复核，`needs_review` 最终为 0 或
   有明确原因保持为 1。
5. 误报和重复行有处理记录，不直接把未复核数据当最终结论。

建议再做一个 10% 抽查：随机选 1 篇论文，从头重新找一遍电导数字，
检查 Agent 有没有漏掉明显数值。

## 9. Agent 1.1 升级路线

Agent 1.0 跑通后再加功能，顺序建议如下：

1. **LLM 辅助抽取**：用 `prompts/extract_conductance.md` 和
   `schemas/record.schema.json`，让模型按固定 JSON 输出。模型只能引用
   原文，不能编造。
2. **表格提取**：加入 `pdfplumber` 或 Camelot，专门解析正文和 Supporting
   Information 里的表格。
3. **图注和图形识别**：先提取 Figure 标题和轴标签，再考虑从图中读点。
   图线读数风险高，必须保留像素坐标和人工复核。
4. **OCR**：对扫描版 PDF 使用 OCR。优先尝试 `ocrmypdf`，再重新运行
   `text` 和 `extract`。
5. **DOI 和元数据自动补全**：用 Crossref 或 OpenAlex 自动补 DOI、期刊、
   年份、作者。
6. **化学结构归一化**：把分子编号关联到 SMILES、InChI 或结构图，建立
   分子级别的主键。
7. **多值统计**：把平均值、标准差、范围、样本量、温度、偏压等条件全部
   结构化，避免把不可比的数值放在同一列直接比较。

## 10. 常见问题

### 10.1 PDF 提取出来是空的

通常是扫描版，没有文本层。处理顺序：

1. 确认 PDF 能不能用鼠标选中文字。
2. 安装 `ocrmypdf`，做 OCR 后保存新 PDF。
3. 把 OCR 后的 PDF 放回 `papers/`，重新运行 `text` 和 `extract`。

### 10.2 找不到 pdftotext

```bash
brew install poppler
```

安装后运行：

```bash
uv run python agent1.py doctor
```

### 10.3 Excel 打开 CSV 中文乱码

脚本输出的 CSV 已经是 UTF-8 BOM。若仍然乱码，用 Excel 的“数据 > 从文本/CSV”
导入，编码选 UTF-8。

### 10.4 数字在图里，正文没有

Agent 1.0 不负责读图。先在 `review_notes` 写 `value only in figure`，
保持 `needs_review = 1`。等 Agent 1.1 再加图线提取。

### 10.5 同一论文提取出很多重复数字

先看 `evidence_quote`。如果同一句话被不同正则重复捕获，可以在复核时保留
最清楚的一行，其余行标记为 `duplicate`。后续版本会把去重键放到脚本里。

### 10.6 论文里是 `G/G0`，不是 `G0`

`G/G0` 本身就是以 G0 为单位的无量纲比值。如果数值是 `1.5 x 10^-4`，
那么 `conductance_G0 = 1.5 x 10^-4`。

## 11. 最终交付说明怎么写

最终报告建议只写四段：

1. 我选了哪 10 篇论文，期刊和 DOI 是什么。
2. Agent 1.0 的流程是什么：PDF、文本、规则识别、单位换算、证据、CSV/XLSX。
3. 提取了多少行，经过人工复核后剩下多少行，哪些论文没有可用数据。
4. 当前版本的局限：只能处理文本和简单表格，不能可靠读图，不能替代
   化学判断。

## 12. 工作区已有参考

工作区里的 `literature_bundle_structured/` 已经做过一版“PDF 文本提取 +
文献结构化输出”，可以作为字段和目录设计的参考。它的重点在主题总结，
Agent 1.0 的重点则是分子级数值、单位归一化和逐行原文证据。

## 13. 网页版：可视化运行 Agent 1.0

命令行之外，`web/` 里还有一个本地网页界面，把“自动阅读 -> 识别数据 ->
输出表格”的全过程可视化。它复用同一套 `agent1.py` 逻辑，只依赖 Python
标准库，不需要额外安装框架。

### 13.1 启动

```bash
cd agent1_chemical_extraction
uv run python web/server.py --port 8760
```

浏览器打开 <http://127.0.0.1:8760>。停止服务用 `Ctrl+C`。

### 13.2 界面上能看到什么

1. 左侧是文献库：列出 `papers/` 里的 PDF、期刊年份和每篇的提取状态。
   文献库里可以直接“上传 PDF”或“输入 DOI”补充原文（见 13.4）。
2. 右上角“开始自动阅读”：智能体逐页打开论文，进度条和阅读卡片实时点亮，
   识别到的数值以高亮行出现。
3. “实验数据”标签：完整候选表，可搜索、可勾选“只看待复核”，点任意一行
   打开右侧抽屉，看到原文证据、字段明细和对应页面截图。
4. “分子汇总”标签：先给出**论文相关性判定**（相关 / 待确认 / 不相关，含得分
   与命中的关键词），再给出**分子级电导汇总**（每篇论文每个分子的代表
   `G/G₀`、原文数值、测量数、不同值个数与复核标记）。可搜索、可只看待复核。
5. “原文”标签：左侧正文、右侧渲染页，可翻页。
6. 工具栏可下载 `conductance_candidates.csv`、`molecule_conductance.csv`、
   `paper_relevance.csv` 与 Excel（多工作表）。

### 13.3 页面背后的接口

| 路径 | 作用 |
| --- | --- |
| `/api/papers` | 列出文献与状态 |
| `/api/run?pace=0.12` | SSE 事件流，实时推送阅读、相关性判定与识别过程 |
| `/api/candidates` | 当前候选数据，含 `candidates` / `molecules` / `relevance` / `coverage` |
| `/api/paper-pages?paper=ID` | 某篇论文的分页正文 |
| `/api/page-image?paper=ID&page=N` | 把某页 PDF 渲染成图片 |
| `/api/download?which=csv\|xlsx\|coverage\|molecules\|relevance` | 下载结果文件 |
| `/api/upload?name=文件名.pdf` | POST 原始 PDF 字节，存入 `papers/` |
| `/api/fetch-doi` | POST `{"doi": "10.x/..."}`，按 DOI 多来源抓取原文 PDF |
| `/api/molecule-label` | POST `{"row_id": "...", "label": "..."}`，给“未标注”分子手动命名，留空则清除 |
| `/api/candidate-review` | POST `{"candidate_id": "...", "status": "confirmed\|review\|auto"}`，人工改复核结论 |

网页版每次运行仍会把结果写到 `outputs/`，和命令行版共用同一批产物。

### 13.4 添加文献：上传 PDF 或直接输入 DOI

不需要手动往 `papers/` 拖文件，左侧“文献库”标题下方就是入口：

1. **上传 PDF**：点“上传 PDF”，一次可选多个 `.pdf`。程序会校验文件头是不是
   真正的 PDF，命名冲突自动加 `_1`、`_2`，并写回 `paper_manifest.csv`。带中文名
   的文件也能正常上传。如果论文有 DOI，程序会顺便补全标题、期刊、年份。
2. **输入 DOI**：在输入框填 DOI（例如 `10.1021/ja0715804`），点按钮或按回车。
   智能体会按顺序尝试**多个来源**自动抓取 PDF（arXiv / bioRxiv 特判 → OpenAlex
   → Unpaywall → Crossref → Europe PMC → 出版社落地页直链），命中第一个能下载
   且文件头为 `%PDF` 的链接即停；顺带补全标题、期刊、年份。同一 DOI 已存在则直接
   复用并提示“已经在文献库里”。

两种方式都会立刻出现在左侧列表，接着点“开始自动阅读”即可，无需重启服务。

关于 DOI 抓取的边界，先讲清楚免得踩坑：

- 只有**开放获取（Open Access）**的论文能直接抓到 PDF。JACS、Angew 等订阅
  期刊的正式版通常会被出版社拦截，此时界面会提示“请改用上传 PDF”。
- 遇到这种情况，请从学校图书馆或数据库下载 PDF，再用“上传 PDF”。这是版权
  允许、也最稳的路径。
- 这是给 `papers/` 增加原文的入口，**不会**改变已有的 10 篇；反复上传同一篇
  不会覆盖旧文件。

### 13.5 相关性判定与分子级汇总

运行一次自动阅读后，每篇论文会先经过**相关性判定**，再决定是否提取：

- 命中分子电导/单分子结/量子电导（`G₀` 等）关键词会累积一个得分。得分
  `≥ 5.0` 记为“相关”，`≥ 2.0` 记为“待确认”，低于阈值记为“不相关”。
- **不相关**的论文不会进入提取阶段，在阅读卡片上标注 `skipped_unrelated`，
  节省时间也避免把无关数字塞进表格。
- 判定结果落盘为 `outputs/paper_relevance.csv`，也对应界面上的“论文相关性判定”
  列表和“相关性”下载按钮。

相关论文随后提取分子电导数据，除逐条候选（`conductance_candidates.*`）外，
还会按分子聚合成 `outputs/molecule_conductance.csv`，并写入 Excel 的
“分子电导汇总”工作表。聚合时给出每个分子的代表 `G/G₀`、原文数值、测量次数
与不同值个数；无法可靠定位标号或存在歧义的行会标记为**待复核**并在
`review_notes` 里说明原因。

Excel（`conductance_candidates.xlsx`）当前工作表顺序为：
`分子电导汇总 → 提取结果 → 论文相关性 → 覆盖情况 → 字段说明`。

### 13.6 给“未标注”的分子手动命名

arXiv、accepted 版或部分排版稿里，分子常常只有结构图、没有正文标号，聚合时
只能显示“未标注”，无法区分是哪一个分子。这类行现在可以人工补名：

1. 打开“分子汇总”标签，找到分子列显示灰色 `未标注 · 手动命名` 的行。
2. 直接在输入框里键入你起的名字（例如 `P1`、`分子 A`、`BDT-2`），按回车或点
   输入框右侧的对勾按钮提交。
3. 提交成功后，该行分子名旁会出现“已手动命名”小徽标，表格、CSV、Excel 里的
   分子名都会同步更新。

命名按一个**稳定标识 `row_id`**（形如 `anie2020_anie201913344#0`）保存到
`outputs/molecule_label_overrides.json`。它只认“第几篇论文的第几个分子”，
所以重新跑自动阅读、甚至重启服务后，你起的名字都还在。想清除某个名字，把
输入框清空再提交即可。

### 13.7 人工修改“复核”结论，以及复核列的显示

**复核列不再被遮挡。** 表格列比较多时，最后一列“复核”会被贴在表格右侧固定
显示（横向滚动到最后也能看到），窄屏和宽屏都不会被裁掉。

**复核结论可以点击更改。** “实验数据”表里的复核列现在是一个按钮：

- 琥珀色 `待复核`：智能体认为这行存疑（数字指代不清、缺上下文等），需要你判断。
- 绿色 `已确认`：你已核对过原文证据，认可这条数据。

点一下按钮即可在“待复核 ↔ 已确认”之间切换；人工改过的行会带一个“手动”小
标记。你的改动保存到 `outputs/candidate_review_overrides.json`，以
`candidate_id`（候选行关键字段的稳定哈希）为键，重跑和重启后依然保留。
CSV / Excel 里的 `needs_review` 也会跟着更新。

这两项改动都只是**记录你的判断**，不会改动论文原文，也不会让智能体“更聪明”。
自动抽取仍是初稿，最终结论以你人工核对后的结果为准。
