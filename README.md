# EXTARG

EXTARG（EXTreme-environment ARG locus attribution toolkit）是面向极端环境宏基因组（酸性矿山废水、盐湖、深地等）的抗生素抗性基因（ARG）宿主与复制子归属判定原型工具。

工具采用种子引导邻域组装的技术范式：以 ARG 库提取的种子为锚点抓取侧翼读段并组装局部邻域，再融合 ARG 身份校验、复制子丰度，以及可移动遗传元件（MGE）、辅助耐药基因（MRG）、分类注释、保守结构域四类独立证据，输出内源背景基因或获得性可移动基因的判定、宿主物种、染色体/质粒倾向与独立标定的归属置信。上游独立检索通道共五套库：ARG 库、MGE 库、MRG 库、分类标记序列库、保守结构域库；ARG 库同时承担探针提取与 ARG 比对校验，其余四类库只负责各自维度的证据检索，不参与探针生成。

当前版本已完成 `common/`、`seeds/`、`assemble/`、`evidence/` 的画像、过滤与打分核心算法闭环，流程调度、证据 I/O 层、五类上游检索产出链路、`score/` 证据融合/ARG 归属/置信汇总与 `report/` 渲染层；`probe` / `mine` 已接通 seeds 主链路入口，`pipeline` 可从 build-db 一键跑到 report；`report/` 只格式化既有 score 产物，不重算置信或新增判定。当前已在 WSL2 上用 HMMER 3.4 + Pfam 39.0 完成全库 `hmmpress`、全库 `hmmscan` 与 `build-db → search` 正对照端到端验证，验证证据见 `EXTARG_VALIDATION.md`。

> 工具定名 EXTARG（EXTreme-environment ARG locus attribution toolkit）；CLI 入口为 `extarg`。

## 安装

```bash
# Windows
cd D:\bioinfo\EXTARG
python -m pip install -e .

# WSL / Linux（推荐用于 HMMER/BLAST 实跑）
cd /mnt/d/bioinfo/EXTARG
python3 -m venv ~/venvs/extarg
source ~/venvs/extarg/bin/activate
python -m pip install -e .
```

WSL 下 venv 建议放在 ext4（如 `~/venvs/extarg`），不要放在 `/mnt/d`；否则可能出现 pip bootstrap 残缺或 PEP 668 `externally-managed-environment`。

依赖：运行时为 numpy、scipy、networkx（Python >= 3.10）；测试与构建依赖通过 `python -m pip install -e ".[dev]"` 安装；scikit-learn 为可选（`.[ml]`）。Biopython 不是运行依赖，代码不使用 Biopython。
外部工具：`makeblastdb`、`blastn`、`blastx` 需可执行并位于 PATH，或通过对应参数指定；保守结构域默认走 **Pfam-A HMM** 通路，需 `hmmpress`（建库）与 `hmmscan`（检索）可执行，可分别通过 `--hmmpress` / `--hmmscan` 指定。`--domain-mode blastn` 保留为 marker 代表序列的回退通路。本次实跑版本：HMMER 3.4、BLAST+ 2.12.0+（WSL）/ 2.17.0+（Windows）、Pfam 39.0。

查看版本：

```bash
extarg --version
```

### 容器（可复现运行环境）

```bash
docker build -t extarg .
# 资产不随镜像分发，运行时挂载本地 assets/ 与数据目录
docker run --rm -v "$PWD:/work" extarg --help
```

镜像基于 micromamba，按 `environment.yml` 固定 `blast=2.12` 与 `hmmer=3.4`；CI 会构建镜像并跑容器内 BLAST/HMMER 冒烟。也可本地 conda：

```bash
conda env create -f environment.yml
```

### 原始数据与面板获取

`assets/` 不随源码分发（见 `THIRD_PARTY_LICENSES.md`），但 `assets/sources.json` 会随源码分发。从克隆到可运行：

```bash
# 1) 下载可自动获取的来源并校验 SHA256；缺 URL 的来源会打印官方下载页
python scripts/build_assets.py fetch --config assets/sources.json

# 2) 手动补齐打印出的 BacMet2 / CARD / MGE 等来源后，归一化并生成面板与清单
python scripts/build_assets.py normalize --config assets/sources.json
python scripts/build_assets.py validate --config assets/sources.json
```

`fetch` 默认跳过哈希一致的已存在文件，`--force` 强制重下，`--normalize` 在下载校验通过后立即归一化；只要仍有需手动下载的来源，`fetch` 退出码为 2。逐步操作、目标路径、许可证与已知 SHA256 见 [`docs/ASSET_ACQUISITION.md`](docs/user/ASSET_ACQUISITION.md)。注意 BacMet2 与 ISfinder 的再分发条款未确认/禁止，请勿再分发由它们派生的面板。

### 合成数据冒烟（无需真实数据库）

```bash
python scripts/make_smoke_data.py --out smoke_data
```

该脚本生成确定性的合成 FASTA/FASTQ 与各面板，并打印仅用 BLAST 的 `build-db`/`probe` 建议命令，用于验证参数接线与文件格式；数据不具生物学意义。

## 用法

### 1. 建库（一次性）

```bash
extarg build-db --db refdb \
  --arg-fasta assets/panels/arg_panel_env.fasta \
  --tax-marker-fasta assets/panels/tax_marker_panel.fasta \
  --taxonomy assets/panels/taxonomy.tsv \
  --domain-hmm assets/raw/domain/current_release/Pfam-A.hmm.gz \
  --mge-panel assets/panels/mge_panel.fasta \
  --mrg-panel assets/panels/mrg_panel.fasta \
  --mrg-mode blastx \
  --threads 8
```

`build-db` 会把 Pfam-A HMM 解压/复制为 `<db>/domain.hmm` 并执行 `hmmpress`，生成 `<db>/domain.hmm.h3{f,i,m,p}`；检索时 `hmmscan` 使用同一路径，因此 `.hmm` 与四个索引文件需同时保留。若只使用旧的 marker 代表序列通路，显式加 `--domain-mode blastn --domain-marker-fasta <fasta>`。全 Pfam 建库实测约 2m21s、产物约 7.5GB。

`hmmscan` 默认不设硬超时（`--hmmscan-timeout 0`），避免全 Pfam 在 1 小时后被强制中断；需要保护时可显式设秒数，例如 `--hmmscan-timeout 21600`。`hmmpress` 默认 7200s，同样支持传 `0` 关闭硬超时。

### 1.1 开发用 Pfam 子集（可选）

本地开发/回归可使用 725 条 ARG/MGE/MRG 相关 Pfam 子集，缩短建库与扫描时间；该子集**只替代 domain 证据通道**，ARG/MGE/MRG/tax 仍走各自独立库，最终论文结论仍应使用全 Pfam。

```bash
python scripts/build_pfam_subset.py \
  --metadata assets/panels/domain_metadata.tsv \
  --full-hmm assets/raw/domain/current_release/Pfam-A.hmm.gz \
  --output ~/extarg_db/pfam_arg_mge.hmm \
  --manifest ~/extarg_db/pfam_arg_mge_accessions.tsv \
  --hmmpress hmmpress
```

实测选中 725 条（MGE 309、ARG 122、MRG 转运 256、调控 38），生成并 press 约 30s，产物约 123MB；选取规则与验证结果见 `EXTARG_VALIDATION.md` §7。

### 2. 一键运行

```bash
extarg run S1 \
  --r1 data/S1_R1.fastq.gz --r2 data/S1_R2.fastq.gz \
  --db refdb --workdir out \
  --arg-fasta assets/panels/arg_panel_env.fasta \
  --tax-marker-fasta assets/panels/tax_marker_panel.fasta \
  --taxonomy assets/panels/taxonomy.tsv \
  --domain-hmm assets/raw/domain/current_release/Pfam-A.hmm.gz \
  --mge-panel assets/panels/mge_panel.fasta \
  --mrg-panel assets/panels/mrg_panel.fasta \
  --mrg-mode blastx \
  --input-fasta data/S1_R1.fastq.gz \
  --ref-db assets/panels/arg_panel_env.fasta \
  --threads 8 --seed 0 --resume \
  --k-long 31,55 --k-short 21 \
  --min-support 2 \
  --ablate mge,mrg,domain \
  --run-build-db \
  --run-probe --overwrite-probe \
  --run-mine --overwrite-mine \
  --run-score --overwrite-score \
  --run-report --overwrite-report \
  --report-level locus
```

`run` 与别名 `pipeline` 共享同一组参数：配置建库输入时先执行 `build-db`，随后按 `probe → mine → search → evidence → score → report` 顺序分发。`probe.tsv`、`recruit.tsv` 与 `queries.fasta` 落在 `<workdir>/<SAMPLE>/`，score 与 report 产物分别落在 `<workdir>/<SAMPLE>/score/` 与 `<workdir>/<SAMPLE>/report/`。使用 `--no-run-probe` / `--no-run-mine` 可跳过入口步骤，`--overwrite-probe` / `--overwrite-mine` 可强制重算；`--no-run-score`、`--overwrite-score`、`--no-run-report`、`--overwrite-report` 对下游步骤含义相同。

局部组装前可选启用受控邻域招募：`--neighbor-radius N` 从 `queries.fasta` 的种子读段出发，按末端 k-mer 逐跳从 `--r1` / `--r2` / `--input-fasta` 的原始 reads 中招募邻近序列，合并写出 `<run_dir>/neighborhood_reads.fasta` 作为组装输入。`--neighbor-k`、`--neighbor-flank`、`--neighbor-min-support`、`--max-neighbor-reads` 分别控制边界 k-mer 长度、首尾窗口、最小共享 k-mer 数与输出读段上限；`N=0`（默认）关闭该功能，直接使用 `queries.fasta`。为便于组装接续，反向互补命中的读段会按边界方向输出。每一跳都要完整扫描一遍 reads，半径越大越慢，建议先用小半径并配合 `--max-neighbor-reads`。

分类证据分两条通道：逐 locus 的 `hits/tax_hits.tsv` 只来自 `contigs.fasta` 的 16S/ARG 共定位，短读数据上可能为空；启用 `--tax-profile` 后，另对 `--tax-profile-query`（FASTA/FASTQ(.gz)，缺省回退 `--input-fasta` / `--r1`）做样本级 16S 检索，按物种汇总写出 `hits/tax_profile.tsv`，并作为独立字段进入 `report/result.json` 与 HTML 的“样本级 16S 分类画像（非逐 locus 归属）”。`--tax-profile-max-queries` 可截断查询量；FASTQ 会先物化为 `<run_dir>/tax_profile_queries.fasta`。样本级支持度对整基因组查询会把覆盖度分母截断到 2000 bp 量级，避免长基因组把 16S 支持度压到接近 0。样本级画像描述群落标记组成，不能替代逐 locus 宿主归属；后者需要长读或完整组装上的 16S/ARG 共定位。



### 3. 分步执行（调试与消融）

```bash
extarg probe S1 --input-fasta data/S1_R1.fastq.gz --ref-db assets/panels/arg_panel_env.fasta --workdir out
extarg mine S1 --input-fasta data/S1_R1.fastq.gz --probe out/S1/probe.tsv --workdir out
extarg probe --run-dir out/S1 --input-fasta data/S1_R1.fastq.gz --ref-db assets/panels/arg_panel_env.fasta --overwrite
extarg mine --run-dir out/S1 --input-fasta data/S1_R1.fastq.gz --overwrite
extarg search S1 --db refdb --workdir out --taxonomy-map assets/panels/taxonomy.tsv --threads 8
extarg evidence S1 --db refdb --workdir out
extarg score S1 --workdir out --hits-dir out/S1/hits --synteny-profile out/S1/evidence/synteny_profile.tsv --overwrite-score
extarg report S1 --workdir out --report-level locus --overwrite
extarg report --run-dir out/S1 --no-run
extarg status S1 --workdir out
```

## 输入格式

| 输入 | 格式 | 说明 |
|---|---|---|
| R1/R2 | FASTQ 或 FASTQ.gz | R1 必需，R2 可选（单端模式） |
| ARG 库种子面板 | FASTA | 头部：`>family|allele|accession|source`，source 标注环境来源；兼具探针提取与 ARG 比对校验职能 |
| 分类标记序列库 | FASTA | 头部：`>accession|species|replicon`；当前由 NCBI RefSeq Targeted Loci 16S rRNA（Archaea/Bacteria）+ new_taxdump rankedlineage 归一化生成，用于宿主物种分类证据的 blastn 检索 |
| 分类标记映射 | TSV | taxonomy.tsv，每行 `登录号<TAB>物种名`；由 RefSeq 16S + NCBI rankedlineage 自动生成 |
| MGE 库面板 | FASTA | 头部：`>mge_type|source|name`，从公共数据库自行构建 |
| MRG 蛋白面板 | FASTA | 头部：`>mrg_type|source|name`，`mrg_type` 取 `efflux`/`porin`/`regulator`/`modifier`/`other`；默认走 blastx，当前由 BacMet2 EXP 753 条蛋白序列归一化生成 |
| 保守结构域 HMM 库 | HMMER3（`.hmm` / `.hmm.gz`） | 默认通路；`build-db --domain-hmm` 解压/复制并 `hmmpress`，`search` 对 contig 六框翻译 ORF 后 `hmmscan`，默认 `--cut_ga` |
| 保守结构域 marker 库 | FASTA | 旧 blastn 回退；头部：`>source|domain_id|domain_name`；需显式 `--domain-mode blastn` |
| Pfam 元数据 | TSV | `domain_metadata.tsv`，由 `Pfam-A.hmm.dat` 归一化生成，按去版本 Pfam accession 索引 |
| weights.json | JSON | 证据权重配置；评分公式与阈值由实现阶段定义，不在骨架中硬编码 |

tax 证据以完整七级分类为主，分类高阶域仅作为层级名称，不单独作为判定依据；蛋白保守结构域与分类高阶域是两类不同语义。

`assets/sources.json` 记录各面板来源、版本、SHA256 与 provenance 状态；ARG 面板来自 CARD 4.0.2（verified），MRG 面板来自 BacMet2 EXP（downloaded，已接入 blastx），tax 面板来自 NCBI RefSeq Targeted Loci 16S rRNA（Archaea/Bacteria，fna+gbff）与 NCBI new_taxdump/rankedlineage（downloaded，`used_by=tax,taxonomy_map`），MGE 面板来自 TnCentral（CC BY 4.0，ISfinder 可选且不可再分发）。保守结构域走 Pfam 39.0（CC0 1.0）：`domain_metadata.tsv` 由 `Pfam-A.hmm.dat` 生成（53275 条），HMM 检索使用 `Pfam-A.hmm.gz`；`assets/panels/domain_marker_panel.fasta`（2 条 smoke-test）仅保留为 `--domain-mode blastn` 的 legacy 回退。真实归一化面板统一位于 `assets/panels/`；根目录只保留 `sources.json`、`manifest.json`、`checksums.sha256`、`raw/` 与 `panels/`，旧 88 字节占位 FASTA/TSV 与 `domain_kmers.tsv` 已删除。

## 输出格式（落在 `<workdir>/<SAMPLE>/`）

| 文件 | 说明 |
|---|---|
| `journal.tsv` | 追加式 TSV 步骤日志，供断点状态查询 |
| `probe.tsv` | seeds 探针设计入口产物；固定字段为 `probe_id`、`seq`、`k`、`source_ref`、`position`、`strand`、`gc_content`、`melting_temp`、`ref_id`、`hit_count`、`unique`、`coverage_span`、`route` |
| `read_channel.tsv` | 短 k-mer 直检命中明细（旧通道占位） |
| `recruit.tsv` | seeds 索引检索入口产物；固定字段为 `read_id`、`probe_id`、`seed_hit_count`、`cluster_count`、`support`、`query_id` |
| `queries.fasta` | mine 命中的 reads，作为 assemble 输入与 no-assemble 回退送检序列 |
| `contigs.fasta` | 局部种子邻域组装 contig；仅围绕召回 ARG seed 双向延伸，不是全样本组装 |
| `assembly_report.json` | 局部组装质检：contig 数、总长、N50、长度/覆盖度/不完整标记、seed 成功失败数 |
| `search_queries.fasta` | 原始 reads 与 `contigs.fasta` 的只读合并查询，供 search 并行消费 |
| `tax_profile_queries.fasta` | 样本级 16S 查询物化 FASTA（FASTQ 输入时生成，可按 `--tax-profile-max-queries` 截断） |
| `hits/arg_hits.tsv` | ARG 比对命中；仅产出 hit 表，不做家族/等位判定 |
| `hits/mge_hits.tsv` | MGE 命中 |
| `hits/mrg_hits.tsv` | 辅助耐药基因命中 |
| `hits/tax_hits.tsv` | 逐 locus 宿主物种分类证据（来自 contigs 共定位） |
| `hits/tax_profile.tsv` | 样本级 16S 分类画像（启用 `--tax-profile` 时）；字段 `species`/`replicons`/`queries`/`mean_support`/`max_support`/`total_support` |
| `hits/domain_hits.tsv` | 蛋白保守结构域命中 |
| `evidence/synteny_profile.tsv` | 四类辅助证据融合画像表 |
| `score/features.json` | 每个 ARG 候选位点的五类原始 hits、evidence 画像、旧距离型 `SyntenyFeature`、归一化特征与 `feature_vector` |
| `score/attribution_result.tsv` | ARG 位点归属结论与综合置信度；`arg_family` / `arg_allele`、`mobility_level` / `mobility_evidence`、`replicon_type` / `replicon_confidence` 为真实判定值或 NA，固定字段见下文 |
| `score/confidence.json` | 原始 locus/contig/sample 三级统计 + `calibration` 元数据 + 每个位点的 `calibrated_confidence` / `confidence_tier` |
| `report/result.json` | 每个 locus 的结论摘要、置信度与关键证据，字段来自 score 产物，不重新判定 |
| `report/neighborhood.svg` | 基于 hits 与 evidence 画像绘制的邻域基因图，可被 XML 解析 |
| `report/report.html` | 自包含离线 HTML，内嵌 CSS 与邻域图，展示归属、置信与证据摘要 |

局部组装默认在 `mine` 后、`search` 前执行：先用 `probe.tsv` 与 `recruit.tsv` 定位召回 seed，再做 de Bruijn 建图、低覆盖 tip 修剪、bubble 合并/歧义保留、双向 seed 延伸和邻域截断；遇到分支、多路径、低覆盖或邻域半径上限时输出部分 contig 并在 `assembly_report.json` 标记 `incomplete`。一键流程可用 `--no-assemble` 跳过，仍以 `queries.fasta` 送检；也可单独运行 `extarg assemble --run-dir <run_dir>`。k-mer、最低覆盖度和邻域大小分别由 `--kmer-size`、`--min-coverage`、`--neighborhood-size` 配置，默认取首个 `k-long`、1 和 5000。图实现维护反向邻接索引，`predecessors` 为 O(1)，避免在 bubble/trim/延伸阶段对全边表反复扫描。启用 `--neighbor-radius` 时，会先以种子读段为中心逐跳招募邻近 reads（写出 `neighborhood_reads.fasta`），再只在该子集上建图，从而在不建全样本图的前提下把邻域放大到可能覆盖 16S 等侧翼标记；这也意味着 tax 证据的命中仍取决于 16S 能否与 ARG 邻域连通。当前实现只产出 contig 序列与质检信息，不写出 `graph.gfa`，也不改写上游 hit、evidence 画像或归属结果。

`attribution_result.tsv` 固定字段：
`contig_id`、`arg_family`、`arg_allele`、`evalue`、`identity`、`coverage`、`tax_assignment`、`tax_confidence`、`mge_linked`、`mrg_cooccur`、`synteny_score`、`final_confidence`、`locus_span`、`mobility_level`、`mobility_evidence`、`replicon_type`、`replicon_confidence`。`arg_family` / `arg_allele` 由 `evidence.arg.call_arg_family` 基于 ARG 比对行与参考面板元数据判定，不再固定写 `NA`；可通过 `score --arg-panel` 或一键流程同名参数提供 FASTA/TSV 面板，缺省时回退 hit subject 元数据。家族阈值默认为 identity ≥ 0.60、coverage ≥ 0.50，等位阈值默认为 identity ≥ 0.80、coverage ≥ 0.60，家族/等位得分差 ≤ 0.05 视为歧义；无命中、低 identity、跨家族歧义写 `NA`，面板缺等位元数据时只报家族。其它缺失证据统一写 `NA`，布尔值写 `true`/`false`，所有浮点置信度钳位在 `[0, 1]`；`report/result.json` 的 `score_fields` 直接复制这些结论，不重新判定。

`mobility_level` / `mobility_evidence` 由 MGE hits、蛋白保守结构域与邻域 synteny 判定：邻近可靠 MGE（距离 ≤ 1000，identity ≥ 0.70，coverage ≥ 0.60）且有邻近可靠移动结构域（evalue ≤ 1e-5，score ≥ 30）为 `high`；仅部分 MGE 片段、结构域不完整或 MGE 与邻域信号冲突（mge_score ≤ 0.20）为 `medium`；仅远端弱命中为 `low`；无 MGE hits 为 `fixed`，冲突原因写入 `mobility_evidence`。`replicon_type` / `replicon_confidence` 由染色体/质粒分类标记、邻域 synteny 与 MGE 上下文判定：质粒标记支持度 ≥ 0.60 且无邻近染色体保守区为 `plasmid`；染色体标记支持度 ≥ 0.60 且 synteny composite ≥ 0.60 为 `chromosome`；标记冲突、支持度差 < 0.10、synteny 不连续或无标记为 `uncertain`，冲突详情保留在 `RepliconCall.marker_summary`，不新增导出字段，也不改变 report 渲染。

`score --validation-set`（一键流程同名参数）接受带标注 TSV，必含 `locus_id` 与 `true_label`，可选 `raw_score` / `final_confidence` 或 `arg_identity`、`arg_coverage`、`mge_density`、`mrg_auxiliary_count`、`domain_hit_count`、`taxonomy_consistency`、`synteny_score` 特征列。`features.json` 每个位点新增 `feature_vector`，字段口径与上述特征列一致；缺失特征填 0。校准优先纯 Python 等距回归，sklearn 仅作可选依赖；sklearn 缺失时回退纯 Python 等距回归，验证集不可用或未给验证集时降级启发式。
`confidence.json` 保留原有 `locus` / `contig` / `sample` / `thresholds` key，新增 `calibration.mode` / `calibration.backend` / `calibration.validation_count` 与 `calibrated_loci[].calibrated_confidence` / `confidence_tier`，只修正置信数值，不修改 `attribution_result.tsv` 的归属结论；三级分档边界为 `high ≥ 0.7`、`medium ≥ 0.4`，其余为 `low`。术语统一：工具名 EXTARG，CLI 入口 `extarg`。

JSON 字段均为 EXTARG 自有命名，`score/` 产物由 `extarg/score/` 定义；`report/result.json` 由 `extarg/report/schema.py` 定义，`report/neighborhood.svg` 由 `extarg/report/svg.py` 绘制，`report/report.html` 由 `extarg/report/html.py` 组装。

## 开发阶段

| 阶段 | 内容 |
|---|---|
| P0 | 通用 IO、k-mer、抽样、日志；分层招募；单 k 局部组装；五类检索与 hits 产出；score 证据融合、ARG 归属与置信汇总；report 渲染层 |
| P1 | 内源/获得二分类、复制子判定、保守结构域判定、独立置信标定与消融开关 |
| P2 | 极端环境模拟数据生成器、置信阈值标定、双端路径消解、极低深度第二引擎、公开数据验证与性能优化 |

## 目录结构

```text
extarg/
  cli.py                 命令行入口
  pipeline.py            流程编排与断点续跑
  common/                序列 IO、k-mer、抽样、比对、状态日志、HMMER、Pfam 子集
  seeds/                 面板、探针、读段直检、招募
  assemble/              局部图、路径消解、延伸、contig
  evidence/              ARG/丰度/MGE/MRG/分类注释/保守结构域/共定位
  score/                 特征、评分、归属、置信
  report/                JSON 结构、SVG、HTML
assets/                   来源配置、原始数据、归一化面板与校验清单（gitignore，需 fetch）
scripts/                  资产获取/归一化、Pfam 开发子集构建、合成冒烟数据生成
tests/                    内嵌单元、链路与端到端测试
Dockerfile                固定 BLAST+/HMMER 的可复现镜像
environment.yml           conda 环境（固定外部工具版本）
LICENSE                   项目 MIT 许可
THIRD_PARTY_LICENSES.md   第三方数据许可与再分发边界
EXTARG_CONTEXT.md         当前状态、模块清单与恢复口径（gitignore，本地工作备忘录）
EXTARG_VALIDATION.md      环境、命令、原始结果与复现边界（gitignore，本地验证记录）
EXTARG_CHANGELOG.md       逐轮变更时间线（gitignore，本地变更时间线）
EXTARG_SNAPSHOT.html      静态状态快照（gitignore）
```

## 测试

```bash
python -m pytest -q
```

当前基线（2026-12-04）：`python -m pytest -q` → **385 passed**；`ruff check extarg tests scripts` 通过；覆盖率 90%（`pytest --cov=extarg`）；47 个 extarg 模块、27 处 `raise NotImplementedError` 护栏。发布相关新增了 `LICENSE`、`THIRD_PARTY_LICENSES.md`、`Dockerfile`、`environment.yml`、`.github/workflows/ci.yml`、`scripts/make_smoke_data.py` 与资产 `fetch` 的哈希校验/跳过能力。

## 验证记录

环境、HMMER 冒烟、全 Pfam 建库/扫描、管线端到端、725 条开发子集及 6-hit 交叉命中解释，见 `EXTARG_VALIDATION.md`。

## 引用

软件引用元数据见 [`CITATION.cff`](CITATION.cff)；版本变更见 [`CHANGELOG.md`](docs/user/CHANGELOG.md)，0.1.0 发布边界见 [`docs/RELEASE_NOTES_0.1.0.md`](docs/user/RELEASE_NOTES_0.1.0.md)。

## 许可

源代码以 MIT 许可发布，见 [`LICENSE`](LICENSE)。第三方序列/注释数据库的管理、再分发限制与引用见 [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)；`assets/` 不随源码分发，需按上文自行获取或由 `scripts/build_assets.py fetch` 下载。
