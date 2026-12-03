# EXTARG 长期记忆备忘录

> 最后更新：2026-12-02
> 用途：opencode 会话不持久，恢复工作时先读本文件，再继续实现。  
> 项目根目录：`D:\bioinfo\EXTARG`

## 1. 项目当前阶段

- **当前阶段：P2 assemble 局部种子邻域组装链路已完成并接入 pipeline；CARD、BacMet2、RefSeq16S+taxdump、TnCentral MGE 与 Pfam 39.0 真实资产均已接入；保守结构域默认切换为 Pfam-A HMM（hmmpress + hmmscan），blastn marker 通路保留为回退**。
- 备注：probe/mine/assemble/search/evidence/score/report 已全链路接线；README、CLI 帮助、`EXTARG_SNAPSHOT.html` 与 `EXTARG_CHANGELOG.md` 均按当前阶段同步，端到端可从 build-db 跑到 report。
- 历史记录：`domain.py` 闭环时为 evidence 6/7、201 passed；`domain.py` 状态仍见 §3 清单，`DomainCall` 语义差异仍见 §6.4。
- 已完成清单追加：全链路产物契约表已定义并同步到 README 与 `EXTARG_SNAPSHOT.html`（见 §9）。
- 已完成清单追加：五类 hits.tsv 全量产出（arg/mge/mrg/tax/domain）。
- P0 的 `common/` 模块已 **5/5 全部闭环**：`journal.py`、`fastx.py`、`kmer.py`、`sampling.py`、`blast.py`。
- `seeds/` 进度：**6/6 全部闭环，已完成代码规范化，交付就绪**（`index.py`、`probe.py`、`filter.py`、`coverage.py`、`export.py`、`build.py`）。
- `assemble/` 已闭环：模块文件为 4 个（`contigs.py`、`graph.py`、`pathex.py`、`walk.py`）；de Bruijn 建图/低覆盖 tip 修剪/bubble 合并与歧义保留、路径打分与选择、seed 双向延伸、邻域截断与 FASTA/JSON 质检写出均已接入 pipeline。
- `evidence/` 进度：**7/7 全部闭环**（`arg.py`、`abundance.py`、`mge.py`、`mrg.py`、`taxonomy.py`、`domain.py`、`synteny.py` 均已交付就绪）。
- 测试用例数（当前口径）：`python -m pytest -q` → **381 passed**（2026-12-03 ARG/MGE/MRG Pfam 开发子集后复测；早期 215/243/341/348/350/355/356/358/376 等口径见下方历史记录）。
  - 本轮新增 `tests/test_hmmer.py` 与 `tests/test_domain_hmm.py`，并扩展 `test_asset_build.py`、`test_cli_search.py`、`test_search_chain.py`、`test_score_cli.py`；下方 215 项分解表仅覆盖早期基线。
   - 备忘口径曾写“53 个新增测试”，已按实际收集结果修正；上方分解表仅覆盖早期 215 项，后续新增 `test_pipeline_dispatch.py`、`test_evidence_io.py`、`test_adapter.py`、`test_blast_commands.py`、`test_cli_evidence_status.py` 共 28 项，合计 243；恢复工作时以实际运行结果为准。
   - 本轮新增 `test_search_chain.py`、`test_cli_search.py` 共 27 项；search 阶段 `python -m pytest -q` → 270 passed（2026-11-28 复测）。
  - score 阶段新增 `test_score_attribution.py`、`test_score_cli.py` 共 13 项；`python -m pytest -q` → 283 passed（2026-11-28 复测，保留为 report 阶段基线）。
  - report 阶段新增 `test_report_render.py`、`test_cli_report.py` 共 10 项，并扩展 score 端到端测试；阶段基线 `python -m pytest -q` → **293 passed**（2026-11-28 复测，历史口径）。
- 已完成清单：report/ 三类产物 `result.json` / `neighborhood.svg` / `report.html`，只格式化 score 产物，不新增判定逻辑；probe/mine 入口接线已完成，`pipeline` 可从 build-db 一键跑到 report。
- 验收口径：保留历史 283 passed/49 桩、report 阶段 293 passed/44 桩、probe/mine 阶段 299 passed/45 模块/44 桩；call_arg_family 阶段 307 passed/45 模块/43 桩；score 标定阶段 320 passed/45 模块/37 桩；P1 后段 323 passed/45 模块/35 桩；P2 assemble 阶段 341 passed/45 模块/33 桩；资产基线阶段 348 passed/45 模块/33 桩；BacMet2 来源登记阶段 350 passed/45 模块/33 桩；BacMet2 blastx 阶段 355 passed/45 模块/33 桩；真实 MGE 面板阶段 358 passed/45 模块/27 桩；Pfam-A HMM 阶段 375 passed/46 模块（历史桩数沿用 `NotImplementedError` 子串口径；自 2026-12-01 起统一为真实 `raise NotImplementedError` 语句计数）。
- 已完成记录：`evidence.arg.call_arg_family` 已落地并接入 score 出口；`attribution_result.tsv` 与 `result.json` 的 `arg_family` / `arg_allele` 给出真实判定，阈值与面板口径见 §16。
- 已完成记录：`features.py` 特征提取、`model.py` PAVA isotonic 校准、`confidence.py` 三级分档与验证集接入均已落地，sklearn 为可选依赖，缺失时回退纯 Python 等距回归，无验证集时降级启发式。
- 已完成记录：`classify_mobility` 与 `decide_replicon` 已落地为真实规则实现；`attribution_result.tsv` / `result.json` 已增加 `mobility_level`、`mobility_evidence`、`replicon_type`、`replicon_confidence`。
- 已完成记录：`call_arg_family`、`mobility` / `replicon` 判定、置信度标定均已落地；当前以 ARG/MGE/MRG Pfam 开发子集阶段 **381 passed/47 模块**为准（桩数为真实 `raise NotImplementedError` 语句口径；`common/hmmer.py`、`common/pfam.py` 为新增模块）。
- 已完成记录：`graph.py` 建图与修图、`pathex.py` 路径打分与选择、`walk.py` seed 延伸与邻域提取、`contigs.py` 写出与质检均已实现，并经 pipeline 的 `mine → assemble → search` 接线。
- 本轮备注：只补 assemble 局部组装链路与 pipeline 接线，不改画像、置信度标定、归属判定与 report 渲染；仅对召回 seed 位点做局部双向延伸，非全样本组装。
- 保留语义与边界记录：`DomainCall`（分类域）vs `DomainHit`（蛋白保守结构域）；MRG 旧桩（金属抗性共选择）vs 新画像（辅助耐药基因）；`seeds.recruit` / `readchannel` / `panel` 与 evidence 旧接口桩按计划保留。

- 文档口径：5 类检索库基准与术语约束见 §11；§11.3 列出未闭环工程项。

## 2. 核心架构约束

- 技术栈：Python 3.10+，标准库 + numpy/scipy/networkx/pytest。**不引入 Biopython**（`pyproject.toml` 依赖已移除 `biopython`）。
- 命名规范：所有代码必须为 EXTARG 自有命名，严禁出现 MGM2 等来源项目名称。
- 确定性：测试和日志必须支持 `EXTARG_DETERMINISTIC=1` 环境变量；当前 `journal.py` 在该变量为 `"1"` 时固定时间戳 `"2024-01-01T00:00:00Z"`；`tests/conftest.py` 有固定 `random.seed(0)` 的 autouse fixture。
- 旧接口兼容：保留 `ReadFiles`、`SamplePlan`、`SampleSummary`、`AlignmentRow`、`BlastRunner`、`reservoir_sample`、`extrapolate_depth` 等旧桩，避免 `seeds/`、`evidence/`、`assemble/` 模块导入断裂。
  - 实际保留范围还包括：`SequenceRecord`、`run_makeblastdb`、`run_blastn`、`parse_alignment_rows`。
  - 已验证导入：`extarg.seeds.probe`、`extarg.seeds.readchannel`、`extarg.evidence.abundance`、`extarg.evidence.arg`、`extarg.evidence.mge`、`extarg.evidence.mrg`、`extarg.evidence.taxonomy`。
- 测试约定：全部内嵌测试，不依赖外部文件（用 `StringIO`/`tmp_path` 临时文件模拟）；数值断言避免直接 `== float('nan')`，用 `math.isnan()`。
- 桩代码规则：不在本次范围内的函数保留桩实现，确保导入不断裂；桩代码不写测试。
  - 当前桩多为 `raise NotImplementedError(...)`，不是 `pass`/返回空值；未破坏导入，后续按用户口径可改为 `pass`/返回空值或直接实现。
- 验收标准：每个文件实现后运行 `pytest -q`，新增用例全部通过 + 旧用例不回归失败，才算闭环。
- 用户交互偏好：每轮开头必须用**两句话**复述理解；改动结束后必须按第 7 节格式总结。详见“## 7. 对话输出规范（每轮必须遵守）”。

## 3. 模块完成度清单

### common/（7/7 已闭环）

- [x] `journal.py` — 断点续跑、确定性时间戳
- [x] `fastx.py` — 双端质控整对丢弃
- [x] `kmer.py` — 双层接口：uint64/bytes 滚动哈希 + 字符串兼容层
- [x] `sampling.py` — 分层采样、代表性分数
- [x] `blast.py` — tabular 解析、E-value 过滤
- [x] `hmmer.py` — `HmmerRunner`、hmmpress/hmmscan 调用、domtblout 解析与索引校验
- [x] `pfam.py` — Pfam 开发子集选取、HMM 流式抽取、accession 清单

补充：`extarg/pipeline.py` 已对齐 journal 接口；`tests/test_skeleton.py` 的 2 个基础导入/帮助用例保留并通过。

### seeds/（6/6 已闭环，代码规范化交付就绪）

- [x] `index.py` — minimizer 索引
- [x] `probe.py` — 探针核心类型 + 候选提取
- [x] `filter.py` — 探针过滤：去冗余、特异性、复杂度
- [x] `coverage.py` — 探针覆盖度评估
- [x] `export.py` — 导出探针库为 FASTA/TSV
- [x] `build.py` — 端到端构建流程

### assemble/（4/4 已闭环，交付就绪）

- [x] `contigs.py` — 种子邻域局部 contig 截取与校验
- [x] `graph.py` — 轻量 de Bruijn 局部图构建、修剪与泡合并
- [x] `pathex.py` — 分支路径枚举、评分与选择
- [x] `walk.py` — 种子锚定双向延伸

### evidence/（7/7 全部闭环，交付就绪）

- [x] `arg.py` — ARG 身份确认与家族/等位判定
- [x] `abundance.py` — 丰度证据
- [x] `mge.py` — MGE 命中过滤、区域合并与画像
- [x] `mrg.py` — 辅助耐药相关基因命中过滤与画像
- [x] `taxonomy.py` — 分类指派过滤、层级汇总与画像
- [x] `domain.py` — 蛋白保守结构域命中过滤与画像
- [x] `synteny.py` — 四类辅助证据共定位融合打分

### score/（融合、ARG 判定与置信标定已实现；归属细分桩保留）

- [x] `attribution.py` — 五类 hits + evidence 画像融合、`merge_all_evidence`、`assign_argin_locus`、归属 TSV I/O
- [x] `feature_export.py` — `features.json` 原始证据与特征向量导出、`confidence.json` 原始统计 + 校准统计
- [x] `__init__.py` — 四个对外接口与数据类统一导出
- [x] `features.py` — `extract_features` / `load_validation_set` / `assemble_features` / `normalize_features`
- [x] `model.py` — `load_weights` / `combine_evidence` / 纯 Python + 可选 sklearn 等距回归
- [x] `confidence.py` — `build_calibration_table` / `calibrate_confidence` / 三级分类与降级

### report/（5/5 全部闭环，渲染层交付就绪）

- [x] `schema.py` — `result.json` 汇总结构与序列化
- [x] `svg.py` — `neighborhood.svg` 纯 Python 绘制
- [x] `html.py` — `report.html` 单文件离线报告
- [x] `render.py` — 输入校验、产物幂等与三类渲染入口
- [x] `__init__.py` — 统一导出渲染入口

## 4. 新对话恢复指令与一致性核对规则

> “请先阅读 EXTARG_CONTEXT.md，确认当前进度。”

收到该指令后必须按顺序执行：

1. 读取 `EXTARG_CONTEXT.md`、`EXTARG_CHANGELOG.md`、`EXTARG_SNAPSHOT.html` 与 `EXTARG_VALIDATION.md`。
2. 核对真实项目状态：运行 `python -m pytest -q`，统计 `extarg` 模块数与 `raise NotImplementedError` 数量，并检查资产面板、产物契约和 git 状态是否与文档口径一致。
3. 对比文档口径与真实结果；若发现不一致，先如实列出差异，**不要擅自更新** `EXTARG_CONTEXT.md` / `EXTARG_SNAPSHOT.html` / `EXTARG_CHANGELOG.md`，先询问用户是否需要更新。
4. 只有用户明确确认后，才同步更新相关文档，并按 §7.2 输出改动总结。

## 5. 文档说明

本文件仅作状态备忘录，不包含任何代码实现。每完成一个模块后更新对应清单状态。有实质改动的溯源记录见 `EXTARG_CHANGELOG.md`；静态分享快照见 `EXTARG_SNAPSHOT.html`；真实运行与复现证据见 `EXTARG_VALIDATION.md`。三者的分工见 `EXTARG_CHANGELOG.md` 顶部。

## 6. 关键实现细节备忘（补充）

### 6.1 环境与验证

- `pyproject.toml`：`requires-python = ">=3.10"`，依赖为 `numpy`、`scipy`、`networkx`、`pytest`（不含 `biopython`）。
- 已执行过 `pip install -e .`；本地 Python 3.10.7。
- 最后一次完整验证：`python -m pytest -q` → `381 passed`（2026-12-03，ARG/MGE/MRG Pfam 开发子集后复测；Windows 与 WSL Ubuntu-24.04 均为 381 passed；清理 `__pycache__`/`.pytest_cache`）。
- 每次收尾清理 `__pycache__` 与 `.pytest_cache`。
- 当前目录是 git 仓库；用户未明确要求时不要 commit。

### 6.2 已完成模块行为要点

- `journal.py`：`log_start` / `log_complete` / `log_fail` / `is_step_done`；追加式 TSV；线程锁；`is_step_done` 只看该 step 最后一条事件。
- `fastx.py`：`FastxRecord(id, seq, qual, raw_id)`；支持 FASTA/FASTQ 及 `.gz`，Phred+33；默认 `min_len=50`、`max_n_ratio=0.05`、`trim_q=20`；双端任一端 QC 失败则整对丢弃；ID 不匹配时 `ValueError` 消息格式为 `R1 line {r1_line}: '{r1.id}' != R2 line {r2_line}: '{r2.id}'`。
- `kmer.py`：`KmerCode(frozen, order=True)`；`k<=31` 用 `np.uint64` 位滚动，`k>31` 走大端 `bytes` + `deque`；非 ACGT 重置状态；`canonical_code` 对 uint64 做 2-bit 取反+反转，对 bytes 做解码/反向互补/重编码；字符串层 `kmers_of`、`canonical`、`count_kmers`、`kmer_spectrum`。
- `sampling.py`：`representative_score` 用逆频率 `1/f` 的几何平均，缺库或 `f<=0` 按 `f=1`；`stratified_sample` 按分数降序稳定排序并赋予 0 起始 rank；`random_subsample` 用 `random.Random(seed).sample`；空 `sample_stats` 数值字段为 0。
- `blast.py`：`parse_tabular` 惰性解析标准 12 列，坏行发 `UserWarning` 跳过；`is_reverse_strand` 由 `s_start > s_end` 判定；`best_hit_per_query` 支持 `evalue`/`bitscore`/`pident`，持平保留先出现者；`compute_coverage` 不裁剪到 1.0，非正长度抛 `ValueError`；E-value 分箱边界为 `<1e-50`、`[1e-50,1e-10)`、`[1e-10,1e-5)`、`[1e-5,1e-1)`、`>=1e-1`。
- `mge.py`：`MGEType` 四类（IS/integrase/transposase/conjugation）；`MGEHit.is_reliable` 阈值 0.7/0.6，`MGERegion.is_complex` 需 >=2 种类型，`MGEProfile.is_mobile_rich` 阈值 0.3；`filter_mge_hits` 默认 0.6/0.5 且返回新列表；`merge_adjacent_hits` 按 contig 分组、start 升序、间距 <=50 合并、类型取并集；`build_mge_profiles` 过滤后按区域总长计算占比并钳位 0~1，空 contig 长度时占比 0.0，结果按 contig_id 排序，只读输入。ARG 可移动性与共定位打分留给 `synteny.py` 与归属融合模块。
- `mrg.py`：`MRGType` 四类（efflux/porin/regulator/modifier），与核心 ARG 分开；`MRGHit.is_reliable` 阈值 0.7/0.6；`MRGProfile.is_mrg_rich` 阈值 0.2，`type_diversity` 为类型集合大小；`filter_mrg_hits` 默认 0.6/0.5 且返回新列表；`build_mrg_profiles` 过滤后汇总命中类型与命中长度之和（不做区间去重），占比钳位 0~1，空 contig 长度时 0.0，按 contig_id 排序，只读输入。耐药表型与 ARG-MRG 共定位打分留给 `synteny.py` 与归属融合模块。
- `taxonomy.py`：`TaxRank` 七级（domain→species）；`TaxAssignment.__post_init__` 将 confidence 钳位 0~1，`is_reliable` 阈值 0.8；`TaxProfile.is_classified` 看是否存在可靠指派，`domain` 返回首个 DOMAIN 名；`filter_reliable_assignments` 默认阈值 0.7 且返回新列表；`pick_best_species` 只取可靠 SPECIES 中置信度最高者，无则 None；`build_tax_profiles` 过滤后按层级顺序稳定排序，best_species 需可靠，best_genus 取通过过滤的 GENUS 中置信度最高者（不要求 0.8，适配新类群），无匹配均为 None；按 contig_id 排序且只读输入。仅消费上游分类结果，不做底层比对。
- `domain.py`：`DomainSource` 四类（Pfam/TIGRFAM/CDD/SUPERFAMILY）；`DomainHit.is_reliable` 为 evalue <= 1e-5 且 score >= 30；`DomainProfile.is_domain_rich` 阈值 0.3，`source_diversity` 为来源集合大小；`filter_domain_hits` 默认 evalue <= 1e-3、score >= 20 且返回新列表；`build_domain_profiles` 过滤后汇总 domain_id 集合与命中长度之和（不做区间去重），占比钳位 0~1，空 contig 长度时 0.0，按 contig_id 排序且只读输入。默认 `search_domain_hmm` 对 contig 做六框翻译、按 `*` 切 ORF、写临时蛋白 FASTA 并调用 `hmmscan --domtblout --cut_ga`；domtblout envelope 坐标映射回 contig 1-based 闭区间，Pfam accession 去版本号作为 `domain_id`，按 `(contig_id, domain_id, start, end)` 去重。`search_domain_markers` 保留为 blastn 回退；大量新颖蛋白无注释时画像可为空。
- `synteny.py`：融合 MGE/MRG/tax/domain 四类画像；`score_mge` 仅认可靠 MGE 命中（1.0/0.0），`score_mrg` 与 `score_domain` 为富集 1.0/有命中 0.5，`score_tax` 为可靠物种 1.0/仅属 0.5；有效证据数按各类画像的有效性判定（MGE 有命中、MRG 有命中、tax 有可靠指派、domain 有命中），分级 0/1/2/>=3 对应 NONE/WEAK/MODERATE/STRONG；`compute_composite` 默认权重 0.35/0.25/0.20/0.20，外部权重先与默认值合并再按总和归一化，总和 <=0 时返回 0.0，最终钳位 0~1；`build_synteny_profiles` 按 contig_id 排序、缺失画像置 None、只读输入。只做证据汇总打分，不改上游注释。
- `score/attribution.py`：按 `probe_id`/`contig_id`/`accession` 对齐五类 hits 与 `SyntenyProfile`；`merge_all_evidence` 支持路径或对象输入，并用 `evidence.adapter` 在新旧 `SyntenyProfile`/`SyntenyFeature` 间转换；无 evidence 画像但有辅助 hits 时在 score 内部构造降级画像；不改 `evidence/synteny.py`。
- `score/feature_export.py`：`features.json` 保存每个候选位点的五类原始 hits、画像、旧距离型 `SyntenyFeature`、`FeatureBundle` 与归一化信号；`confidence.json` 汇总 locus/contig/sample 三级统计，高置信阈值 0.7、中置信阈值 0.4；journal 追加 score 阶段起止、候选数与高置信数事件。

### 6.3 已踩过的坑与修正

- `test_kmer` 中 `ACGTACGTACGT` 的 k=3 窗口是 10 个，`ACG` 占 3 个；部分高频场景期望值曾误写为 `100 ** (-1/3)`，已修正为 `100 ** (-3/10)`。
- `test_sampling` 中同一序列 k=3 共 10 个窗口，`ACG` 出现 3 次；几何平均期望值已修正为 `100 ** (-3/10)`。
- `test_blast` 中 5 条样例的 `mean_evalue` 已修正为 `0.10020002`。
- Windows 控制台显示中文可能乱码，但源文件为 UTF-8，不影响 pytest。

### 6.4 待决/非阻塞事项

- 桩函数策略（2026-11-18 已确认）：`build.py` 实际调用链已为真实实现；`seeds/` 中保留的旧路由/招募桩（`probe.py` 的 `ProbeDepth`/`estimate_seed_depths`/`route_seeds`/`write_probe_table`，`recruit.py` 全部）及 `evidence/`、`assemble/` 未进入阶段的桩继续保留 `raise NotImplementedError` 作为未实现护栏，不改为 `pass`。
- `build_probes_from_fasta` 保留 `m` 预留参数；当前 minimizer 索引构建仅使用 `k` 和 `w`（已在 docstring 注明），待 `index` 支持 `m` 后启用。
- 超大数据集下的流式/蓄水池采样版本：`random_subsample` 当前仍物化列表，留待后续。
- `blast.parse_tabular` 按规范只接受路径字符串或文本句柄；`pathlib.Path` 需调用方传 `str(path)`。
- `mge.py` 保留旧 `MgeSegment` 与三个 `raise NotImplementedError` 桩（`detect_structural_mge` / `merge_mge_segments` / `write_mge_table`）；`search_mge_library` 已有 blastn 实现，新画像接口独立，不改动这些桩。
- `mrg.py` 保留旧 `MrgSegment` 与一个 `raise NotImplementedError` 桩（`write_mrg_table`）；`search_mrg_panel` 已有 blastn 实现。注意语义差异：旧接口描述为“金属抗性基因共选择”，新 `MRGType` 指辅助耐药基因（外排泵/孔蛋白/调控因子/修饰酶）；下游统一前以新画像接口为准。
- `taxonomy.py` 保留旧 `TaxonCandidate` 与一个 `raise NotImplementedError` 桩（`unique_region_markers`）；`load_taxonomy` / `candidate_taxa` 已随检索链实现，新画像接口独立。设计取舍：物种级要求可靠（0.8）以避免新类群误报，属级只要求通过过滤阈值，便于极端环境样本在物种级无匹配时仍保留属级信息。
- `domain.py` 保留旧 `DomainCall` 与两个 `raise NotImplementedError` 桩（`load_domain_markers` / `call_domain`），供 `score/features.py` 导入。注意语义差异：旧桩的“domain”指细菌/古菌分类域，新 `DomainHit` 指 Pfam/TIGRFAM/CDD 等蛋白保守结构域；下游统一前以新画像接口为准。
- `synteny.py` 保留旧 `SyntenyFeature` 与 `raise NotImplementedError` 桩 `compute_synteny`，供 `score/features.py` 导入；新 `SyntenyScore`/`SyntenyProfile` 画像接口独立，不改动旧桩。新旧接口已在 `score/attribution.py` 内部通过 `evidence.adapter` 对齐，`evidence/synteny.py` 本轮未修改。

## 7. 对话输出规范（每轮必须遵守）

这是用户对 opencode 的硬性输出要求，恢复会话后每一轮都要执行，不要等用户再次提醒。

### 7.1 每轮开头

- 在调用任何工具或给出结论之前，先用**两句话**复述对用户本轮请求的理解。
- 两句话要具体对应本轮任务，不要使用空泛套话。
- 格式示例：
  - 第一句：说明本轮要实现/修改什么。
  - 第二句：说明会先检查什么、避免什么风险，或验证方式。

### 7.2 每轮改动结束后

- 只要发生了文件改动，就必须在回复末尾按以下三项明确总结：
  1. **改动文件与核心改动点**：逐个列出改了哪些文件，以及每个文件改了什么、为什么改。
  2. **验证结果**：写出实际运行的命令和结果，例如 `python -m pytest -q` → `43 passed`。
  3. **还剩什么没做**：列出未完成、待确认或有意保留的桩/边界事项。
- 即使没有代码改动，也要说明“未改动任何代码”，并给出已做的核对结果。
- 不要在总结后追加与任务无关的客套话。

### 7.3 与验收标准的衔接

- “改动结束”只有在完成第 2 节验收标准后才成立：新增用例通过 + 旧用例不回归失败。
- 若测试失败，先修复并复跑；总结中必须写最终通过结果，不要只写失败过程。
- 收尾时清理 `__pycache__` 与 `.pytest_cache`，并在总结中可简要注明。

### 7.4 变更时间线（有实质改动才记录）

- 仅在发生**实质性改动或重要决策**时记录：代码/资产/文档改动、验收口径变化、用户确认的设计取舍或恢复核对结论。
- 纯问答、状态确认、解释说明、无文件改动且无新结论的对话**不必**写入 `EXTARG_CHANGELOG.md`，避免流水账。
- 需要记录时，在 `EXTARG_CHANGELOG.md` 顶部倒序追加（最新在最前）；条目必须包含日期、记录序号、简短主题、目的、改动文件与核心改动点、验证结果、待办/边界、关联上下文。
- 对未记录的轮次，仍按 §7.2 在回复中说明“未改动任何代码/文档”及核对结果，但不追加 CHANGELOG。
- 恢复会话时的文档一致性核对规则见 §4；发现不一致时先询问用户，不要自动改写三份文档。

## 9. 全链路产物契约清单（本轮定义）

```text
run_dir/
├── journal.tsv                # 步骤日志（已有，现统一为 journal.tsv）
├── ref/                       # blast 参考库
├── probe.tsv                  # seed 探针结果
├── recruit.tsv                # 读段招募结果
├── queries.fasta              # 邻域延伸 query 序列
├── contigs.fasta              # 组装得到 contig
├── hits/
│   ├── arg_hits.tsv
│   ├── mge_hits.tsv
│   ├── mrg_hits.tsv
│   ├── tax_hits.tsv
│   └── domain_hits.tsv
├── evidence/
│   └── synteny_profile.tsv    # 最终融合证据画像表
├── score/
│   ├── features.json
│   ├── attribution_result.tsv
│   └── confidence.json
└── report/
    ├── result.json
    ├── neighborhood.svg
    └── report.html
```

- 各 TSV/JSON 的具体字段后续按模块数据类补齐；本轮先保证目录结构与读写接口稳定。
- 契约同时写入 `extarg/pipeline.py` 的模块注释，避免文档与代码分叉。
- 待完成清单中“定义全链路产物契约表”已由本节完成。

## 10. 本轮实现结果（P0 启动）

- `pipeline.py`：`build_reference_db` 支持幂等建库与 force 覆盖；`dispatch_step` 支持 FULL_STEP_ORDER 路由、completed/failed 跳过、force 重跑、异常包装与 journal 记录；`show_status` 读取 `journal.tsv` 按中文状态输出；`run_workflow` 不再自动重跑已完成/失败步骤。
- `evidence/` I/O：新增 `io_utils.py` 统一 TSV 编码/解析与 `EvidenceIOError`；arg/mge/mrg/taxonomy/domain/synteny 均支持 `iter_*`/`load_*`/`write_*`；MGE/MRG 检索封装已接通 `run_blastn` 与 hits 写出。
- `evidence/adapter.py`：新增 `ProfileFeature`、`profile_to_feature`、`feature_to_profile` 及 Candidate/DomainCall/SyntenyFeature 转换，支持缺失证据降级与未知枚举回退。
- `common/blast.py`：实现 `run_makeblastdb` 与 `run_blastn`，使用列表参数调用外部程序，覆盖程序缺失、非零退出与超时并写 journal。
- CLI：`evidence` 子命令新增 `--contigs`、`--hits-dir`、`--output`，可独立从 contigs+hits 输出 `synteny_profile.tsv`；`status` 可读取 `journal.tsv`。
- 验证：新增测试覆盖调度、I/O 往返、适配器、blast 异常与 CLI 端到端；全量测试 `python -m pytest -q` → 243 passed；42 个 `extarg` 模块全部可导入。
- 仍未闭环：`probe`、`mine`、`score`、`report` 的模块入口仍是旧桩；README 输出格式表已与产物清单对齐（见 §11）；剩余 51 处 `NotImplementedError` 未承诺清零。

## 11. 文档口径对齐与遗留工程项（2026-11-22）

### 11.1 已确认的设计口径（基准）

- 产物契约 5 类命中表为基准：`arg / mge / mrg / tax / domain`，不产出 `ref_hits.tsv`。
- 上游独立检索通道共 5 套库：ARG 库、MGE 库、MRG 库、分类标记序列库、保守结构域库。
- ARG 库双职能：探针提取 + ARG 比对校验；其余 4 类库只负责各自维度的证据检索，不参与探针生成。
- 证据层包含四类独立证据：MGE、MRG、分类注释、保守结构域，与 `synteny.compute_composite` 的四类输入一致。
- 术语约束：文档不再单独使用“域”；protein domain 统一称“保守结构域”；taxonomy 顶层 rank 称“分类高阶域”，tax 证据以完整七级分类为主，不单独用高阶域判定。
- PPT 主线保留原有归属判定设计（探针设计 → 序列挖掘 → 邻域搜索 → 证据评估 → 融合打分 → 报告生成），不采用“转移风险判定”版本。

### 11.2 本轮已改文档

- `extarg/cli.py`：`build-db` / `search` / `evidence` 帮助文本，以及 `--ref-fna` / `--taxonomy` / `--panel` 参数说明。
- `extarg/pipeline.py`：模块顶部契约注释中 `ref/` 与 `hits/` 说明。
- `README.md`：项目描述、输入表、输出表、开发阶段、目录结构、七级分类说明；测试数更正为 243。
- 验证：`python -m pytest -q` → 243 passed；`python -m extarg.cli --help` 新文本已生效（Windows 控制台中文乱码属终端编码问题，源文件为 UTF-8）。

### 11.3 历史待办（前两项已由 §12 闭环，保留原文以记录问题来源）

- 代码逻辑未同步：`build-db` 实际仍只建参考库；`search` 仍只跑 MGE/MRG 两类；`arg_hits.tsv` 未产出；分类标记序列库与保守结构域库检索仍是 `raise NotImplementedError` 桩。
- 5 套库的建库参数未补齐：缺独立 ARG 库入口与保守结构域库入口；`--ref-fna` 当前仍作为参考序列参数使用，需按“ARG 库双职能”重新定位。
- 术语约束仅落实在 `README.md`、`extarg/cli.py`、`extarg/pipeline.py` 三处；其它模块 docstring 与代码标识符中的英文 `domain` 未改（属代码命名，不阻断导入，暂不处理）。
- `score/` 融合判定、`report/` 报告生成仍为桩；全包剩余 51 处 `NotImplementedError` 未清零。
- 后续实现 5 类检索时，需同步重跑 CLI 帮助、README 输出表、pipeline 契约三处的一致性核对。

## 12. 本轮备注（search 链路补齐）

- 本轮补 ARG/taxonomy/domain 三类检索产出；MGE/MRG 维持现有实现不变。
- 本轮仅做比对检索输出 hit 表，ARG 等位/家族判定逻辑仍为桩。
- `evidence/adapter.py` 仅打通 score/report 所需转换，本轮不改 adapter 语义。
- 保留既有语义差异记录：`DomainCall`（分类域）与 `DomainHit`（蛋白保守结构域）；MRG 旧桩（金属抗性共选择）与新画像（辅助耐药基因）。
- 建库入口：`build-db` 暴露 `--arg-fasta`、`--tax-marker-fasta`、`--domain-marker-fasta`，并保留 `--ref-fna` 兼容别名；五套库前缀为 `db/{arg,taxonomy,domain,mge,mrg}`，旧 `db/ref` 仅在无独立 ARG 库时回退。
- 检索入口：`search_arg_library` / `search_taxonomy_markers` / `search_domain_markers` 均复用 `run_blastn`，保守结构域库不接 hmmer/hmmsearch。
- 产物：`hits/{arg,mge,mrg,tax,domain}_hits.tsv` 五张表固定输出；通过 `--arg/--no-arg` 等同名开关控制，`--taxonomy-map` 提供分类映射。
- 术语：`tax` 语义为宿主物种分类证据，`domain` 语义为蛋白保守结构域；旧 `TaxRank.DOMAIN`、`DomainCall`、`MrgSegment` 仅作兼容保留并已在 docstring 澄清。
- 工程债：`build_probes_from_fasta` 的 `m` 保持预留并注明原因；`random_subsample` 增加流式 TODO；`parse_tabular` 仍按现契约由调用方传 `str(path)`。
- 验证：新增 `tests/test_search_chain.py`、`tests/test_cli_search.py`；`python -m pytest -q` → **270 passed**；42 个 extarg 模块导入通过；`build-db --help` / `search --help` 新参数已核对。
- 桩口径历史记录：全包 `raise NotImplementedError` 由 51 处降至 49 处（`load_taxonomy`、`candidate_taxa` 已随检索链实现）；report 渲染 5 桩闭环后当前为 44 处，不承诺清零，probe/mine 入口与 score 内 P1/P2 判定桩保留护栏。

## 13. 本轮备注（score 证据融合与 ARG 归属）

- 本轮只改 `score/`、`pipeline.py`、`cli.py`、`README.md`、测试与 `EXTARG_CONTEXT.md`；`evidence/synteny.py`、`search/`、`assemble/`、`seeds/` 未改。
- `score/attribution.py` 新增 `merge_all_evidence`、`assign_argin_locus`、归属 TSV 读写；`score/feature_export.py` 新增 `dump_features_json`、`compute_confidence_summary`；`score/__init__.py` 统一导出四个对外接口。
- `attribution_result.tsv` 固定字段：`contig_id`、`arg_family`、`arg_allele`、`evalue`、`identity`、`coverage`、`tax_assignment`、`tax_confidence`、`mge_linked`、`mrg_cooccur`、`synteny_score`、`final_confidence`、`locus_span`；空证据写 `NA`，布尔写 `true`/`false`，浮点置信度钳位 `[0, 1]`。
- 家族/等位字段底层调用 `evidence.arg.call_arg_family` 原有桩，当前未实现时回退 `NA`；本轮不实现家族/等位判定，也不改 `evidence/arg.py`。
- 新旧画像适配只在 `score/attribution.py` 内通过 `evidence.adapter` 完成：优先读 `synteny_profile.tsv`，缺失但有辅助 hits 时构造降级 `SyntenyProfile`，并保留旧 `SyntenyFeature` 字段到 `features.json`。
- 综合置信默认权重：`arg=0.35`、`marker=0.20`、`mge=0.15`、`mrg=0.10`、`domain=0.10`、`synteny=0.10`；外部权重非负并归一化，空权重总和返回 0.0。
- `confidence.json` 含 locus/contig/sample 三级统计；高置信阈值 0.7、中置信阈值 0.4；journal 追加 score 阶段起止、候选位点数与高置信位点数。
- `pipeline.py`：`_run_score` 读取 hits 五表与 evidence 画像并写出三份 score 产物；已有产物默认幂等跳过，`--overwrite-score` 强制重算；`run_workflow` 支持 `--no-run-score`。
- `cli.py`：新增 `pipeline` 作为 `run` 别名，帮助文本列出 score 产物路径；`score` 子命令新增 `--hits-dir`、`--synteny-profile`、`--output-dir`、`--overwrite-score`，保留 `--model`/`--ablate` 兼容参数。
- 验收：新增 `tests/test_score_attribution.py`、`tests/test_score_cli.py` 共 13 项；`python -m pytest -q` → **283 passed**；43 个模块导入检查通过；剩余 49 处 `NotImplementedError` 护栏桩保持不变，report 渲染与 score 内 P1/P2 判定桩不在本轮范围。

## 14. 本轮备注（report 渲染层）

- 本轮只改 `report/`、`pipeline.py`、`cli.py`、`README.md`、测试与 `EXTARG_CONTEXT.md`；`score/` 判定逻辑、`evidence/synteny.py`、`search/`、`assemble/`、`seeds/` 未改。
- 渲染输入固定为 `score/{features.json,attribution_result.tsv,confidence.json}`、`evidence/synteny_profile.tsv` 与 `hits/{arg,mge,mrg,tax,domain}_hits.tsv`；任一缺失由 `ReportRenderError` 一次性列出，不静默生成空报告。
- `result.json` 记录 `locus_id`、`judgment_result`、复制自 score 的 confidence 与关键证据；`score_fields` 字段顺序与 `ATTRIBUTION_FIELDS` 一致，不重算置信、不新增判定。
- `neighborhood.svg` 用 `xml.etree.ElementTree` 纯 Python 生成，展示 ARG/MGE/MRG/DOMAIN/TAX 五类轨道、composite 画像分与 legend，可被 XML 解析。
- `report.html` 为单文件离线报告，内嵌 CSS 与邻域 SVG，无 CDN；展示归属表、置信度、证据画像摘要与邻域图。
- `pipeline.py`：`_run_report` 由 `run_dir` 推导输入/输出路径，三份产物已存在且非空时跳过，`--overwrite-report` 强制重渲染，`--no-run-report` 跳过；dispatch 统一写 completed/failed journal。
- `cli.py`：`report` 子命令支持 `sample + --workdir` 或 `--run-dir`，新增 `--overwrite` / `--no-run`，帮助文本列出三类产物；`pipeline` 别名同步支持 report 开关。
- 验收：新增 `tests/test_report_render.py`、`tests/test_cli_report.py` 共 10 项，扩展 `tests/test_score_cli.py` 端到端至 report；`python -m pytest -q` → **293 passed**；44 个模块导入检查通过；`report --help` / `pipeline --help` 产物路径已核对；样例 `report --run-dir` 完整生成三件；剩余 44 处 `NotImplementedError` 护栏桩为历史 49 处扣除 5 个 report 渲染桩。

## 15. 本轮备注（probe/mine 入口接线）

- 本轮只改 `pipeline.py`、`cli.py`、`README.md`、测试与 `EXTARG_CONTEXT.md`；未改 seeds 内部算法，也未改 evidence/score/report 判定逻辑。
- `pipeline.py`：`_run_probe` 调用 `seeds.build.build_probes_from_fasta` 并写 `probe.tsv`；`_run_mine` 调用 `seeds.index` 闭环检索 API 并写 `recruit.tsv` / `queries.fasta`；两者均做表头校验、幂等跳过、`--overwrite-*` 强制重跑与 journal 成功/失败记录。
- `run_workflow`：配置建库输入时先执行 build-db，再按 `probe → mine → search → evidence → score → report` 分发；mine 产物自动作为下游 `contigs`。
- `cli.py`：`probe` / `mine` 支持 `sample + --workdir` 或 `--run-dir`，新增 `--input-fasta`、`--ref-db` / `--probe`、`--overwrite`、`--no-run`；`run` / `pipeline` 同步支持 build-db/probe/mine 开关与覆盖参数，帮助文本列出 `probe.tsv` / `recruit.tsv`。
- `README.md`：一键示例扩为 build-db → probe → mine → search → evidence → score → report；输出表逐项列出 `probe.tsv` 与 `recruit.tsv` 固定字段。
- 验收：新增 `tests/test_probe_mine_entry.py` 6 项，扩展 `tests/test_score_cli.py` 端到端到完整链路；`python -m pytest -q` → **299 passed**；45 个模块导入通过；44 处 `raise NotImplementedError` 护栏桩保持不变；probe/mine/pipeline `--help` 已核对。

## 16. 本轮备注（ARG 家族/等位判定）

- 本轮只补 `call_arg_family` 判定与 score 出口接线，不重写画像/融合/渲染；不新增或重跑比对，不修改原始 blast hit 记录。
- 判定输入：ARG 库比对行（复用 `common.blast.parse_tabular`，按现契约传 `str(path)`）+ ARG 参考面板 family/allele 元数据；输出与 score/attribution 期望的 `ArgCall` 数据类对齐。
- 判定口径：先按命中聚合到家族，再在家族内按 identity/coverage 择优定等位；阈值优先取面板字段，未提供时使用具名可配置常量，不写无说明魔法数。
- 边界：无命中、低 identity、跨家族歧义返回 NA 或低置信标记；面板缺 family/allele 元数据时降级为只报家族；只读输入 FASTA/TSV。
- 阈值口径：家族 `identity ≥ 0.60` / `coverage ≥ 0.50`，等位 `identity ≥ 0.80` / `coverage ≥ 0.60`，得分差 `≤ 0.05` 视为歧义；阈值优先取面板 `min_identity` / `min_coverage` / `allele_min_identity` / `allele_min_coverage`，其次具名常量。
- 面板口径：支持 FASTA 头部 `family|allele|accession|source` 与 TSV 列 `family`、`allele`、`accession`、`source`；`score --arg-panel` / `pipeline --arg-panel` 可显式提供，缺省回退 hit subject 元数据。
- 降级规则：无命中、低 identity、低 coverage、跨家族/等位歧义写 `NA` 并在 `ArgCall.basis` 标记原因；缺等位元数据时只报家族。
- 验收：新增 `tests/test_arg_call.py` 8 项，扩展 `tests/test_score_cli.py` 端到端断言 attribution 与 result.json 非 NA；`python -m pytest -q` → **307 passed**，45 个模块导入通过，`raise NotImplementedError` 由 44 降至 43；search/evidence/score `--help` 已核对。

## 17. 本轮备注（score 置信度标定 P1/P2）

- 本轮只补 score 置信度标定与验证集评估，不改归属判定主逻辑、不改 `arg_family` / `arg_allele`、不改 evidence 画像与 report 渲染。
- 验证集格式：带标注 TSV，必含 `locus_id`、`true_label`，其余列可携带原始证据；路径由 `score --validation-set` 配置。
- 校准策略：优先纯 Python isotonic regression，sklearn 仅作为可选分支；sklearn 缺失时回退纯 Python 等距回归，验证集不可用或无验证集时降级为启发式规则，保持向后兼容。
- 输出契约：`confidence.json` 保留原有 `locus` / `contig` / `sample` / `thresholds` 等 key，新增 `calibrated_confidence` 与 `confidence_tier`，只修正置信数值，不覆盖 `attribution_result.tsv` 的判定结论。
- 保留既有口径：299 passed/45 模块/44 桩为 probe/mine 阶段基线；call_arg_family 阶段 307 passed/43 桩；DomainCall/DomainHit 语义差异、MRG 语义差异、`seeds.recruit` / `readchannel` / `panel` 桩按计划保留。
- 验收：新增 `tests/test_score_features.py` 4 项、`tests/test_score_calibration.py` 8 项，扩展 score 归因/CLI 测试；`python -m pytest -q` → **320 passed**，45 个模块导入通过，`raise NotImplementedError` 由 43 降至 37；`score --help` / `run --help` 已核对。
- 覆盖：`extract_features` 五类 hits + 画像路径、缺失证据降级、验证集加载；纯 Python 单调校准、三级边界、sklearn 可选分支与缺失回退；CLI 无验证集启发式路径与端到端带验证集路径。
- 历史剩余桩记录：上一阶段 `attribution.classify_mobility` / `decide_replicon` 仍为归属主逻辑桩，本轮进入 P1 后段处理；`seeds.recruit` / `readchannel` / `panel` 等按计划保留，不承诺清零。

## 18. 本轮备注（归属主逻辑补全）

- 本轮只补 `attribution.classify_mobility` 与 `attribution.decide_replicon` 两个归属判定函数及出口字段接线，不改画像、置信度标定与 report 渲染逻辑。
- 移动性口径：MGE hits 为空 → `fixed`；邻近可靠 MGE（距离 ≤ 1000，identity ≥ 0.70，coverage ≥ 0.60）且有邻近可靠移动结构域（evalue ≤ 1e-5，score ≥ 30）→ `high`；部分片段、结构域不完整或 MGE 与邻域信号矛盾（mge_score ≤ 0.20）→ `medium` 并在 `mobility_evidence` 标注冲突；远端弱命中 → `low`。
- 复制子口径：质粒标记支持度 ≥ 0.60 且邻近无染色体保守区 → `plasmid`；染色体标记支持度 ≥ 0.60 且 synteny composite ≥ 0.60 → `chromosome`；标记冲突、支持度差 < 0.10、synteny 不连续或无标记 → `uncertain`，冲突详情保留在 `RepliconCall.marker_summary`。
- 出口契约：`attribution_result.tsv` 新增 `mobility_level` / `mobility_evidence` / `replicon_type` / `replicon_confidence`；`result.json` 通过 `score_fields` 自动同步，不改 `report/` 代码。
- 验收记录：新增 3 项测试；`python -m pytest -q` → 323 passed，清理 `__pycache__` 与 `.pytest_cache` 后复测同数；45 模块导入；`raise NotImplementedError` 由 37 降为 35。

## 19. 本轮备注（P2 局部种子邻域组装）

- 本轮只补 assemble 局部组装链路与 pipeline 接线，不改 evidence 画像、score 标定/归属与 report 渲染；仅对召回 seed 位点做局部双向延伸，不做全局宏基因组组装。
- 已完成：`graph.py` 建图与 tip/bubble 修图、`pathex.py` 路径打分与选择、`walk.py` seed 延伸与邻域提取、`contigs.py` FASTA 与 `assembly_report.json` 质检写出；assemble 四模块不再含桩。
- 产物口径：局部 `contigs.fasta` 作为 search 的并行额外输入，原始 reads 仍保留，不替换任何上游 hit 或画像证据。
- 边界：空图/单 k-mer 图返回空图；不可解 bubble 保留原图并标歧义；seed 不在图中跳过并写 journal；延伸中断输出部分 contig 并标 `incomplete`。
- CLI / README：`pipeline` / `run` 新增 `--no-assemble`（默认开启），`assemble` 子命令支持 `--kmer-size` / `--min-coverage` / `--neighborhood-size`；术语 EXTARG / `extarg`，明确局部邻域组装。
- 验收记录：新增 `tests/test_assemble_pipeline.py` 并扩展 graph/pathex/walk/contigs/pipeline 测试；`python -m pytest -q` → **341 passed**；45 个模块（含 `extarg` 根包）导入通过；`raise NotImplementedError` 当前为 33，assemble 四模块已无桩；`assemble --help` / `run --help` 已核对；缓存清理后复测同数。

## 20. 历史快照口径（2026-11-30；最新见 §26）

- 2026-11-30 快照：阶段为 P2 assemble 完成 + 资产面板基线 + BacMet2 蛋白面板与 blastx 通路；当时验证口径 356 passed / 45 模块 / 27 桩。`EXTARG_SNAPSHOT.html` 已同步到 2026-12-03 的 381 passed / 47 模块 / HMMER 实跑与 Pfam 开发子集口径。
- 快照明确记录：局部 `contigs.fasta`、`assembly_report.json`、合并查询 `search_queries.fasta`；不写 `graph.gfa`，不做全局宏基因组组装。
- 快照新增资产口径：7 个面板通过 `normalize` / `validate`，ARG 面板 6059 条，MRG 面板 753 条，tax marker/taxonomy_map 由 RefSeq 16S（Archaea 1160 + Bacteria 26888）+ rankedlineage 生成共 28048 条；CARD 来源为 `verified`，BacMet2 EXP 与 NCBI tax 原始数据为 `downloaded` 且已接入对应面板；MGE/domain 面板当时仍为 `smoke-test`（历史口径，最新见 §24/§26）。
- 快照保留边界：seeds 旧接口、evidence 旧接口、sampling/blast 等历史桩不承诺清零；`--no-assemble` 回退原始 `queries.fasta`；`result.json` 通过 `score_fields` 复制 score 结论，不重新判定。
- 有实质改动的记录见 `EXTARG_CHANGELOG.md`；恢复会话时按 §4 核对一致性后再询问是否更新。

## 21. 本轮备注（资产面板与变更时间线）

- 本轮只改文档与资产构建脚本/测试，不改 EXTARG 核心算法、画像、归属判定与 report 渲染；不做全局组装，也不新增 `NotImplementedError`。
- `assets/sources.json`：CARD 原始文件改为 `nucleotide_fasta_protein_homolog_model.fasta`；新增 `aro_index.tsv` 作为 ARO→家族主映射、`aro_categories_index.tsv` 作为交叉校验；新增 `arg_panel.tsv`；taxonomy 配置逗号分隔符；来源增加 `provenance_status`。
- `scripts/build_assets.py`：实现 CARD homolog header 归一化（FASTA header token-safe，TSV 保留可读家族名）、TSV `key_fields`、可配置分隔符、manifest 来源去重与 provenance 状态输出。
- `tests/test_asset_build.py`：新增 3 项测试；配合上一会话 4 项，资产构建测试共 7 项（此前误记为 6 项）。
- `EXTARG_CHANGELOG.md`：新建变更时间线；`EXTARG_CONTEXT.md` §4/§5/§7.4 写入恢复核对与记录规则（后续缩窄为仅实质改动记录）；`EXTARG_SNAPSHOT.html` 同步到 2026-11-30。
- 验收：`python -m pytest -q` → **348 passed**（本轮资产骨架基线）；45 个模块导入通过；`raise NotImplementedError` 仍为 33（旧子串口径）；`normalize` / `validate` 通过 7 个面板；真实 `build-db` 与 `search` 冒烟成功。
- 待办：MGE/MRG/tax/domain 的真实来源、版本、许可、引用待补；基准集 truth/validation_set 未构建；domain 仍走 blastn representative homology，不是 HMM；未提交 git。

## 22. 本轮备注（BacMet2 原始来源登记）

- 本轮不改 EXTARG 核心算法、画像、归属判定与 report 渲染；MRG 面板仍保持 smoke-test，只登记 BacMet2 原始文件 provenance 与哈希。
- `assets/sources.json`：新增顶层 `sources`，登记 `BacMet2_EXP_database.fasta` 与 `BacMet2_EXP.753.mapping.txt`；SHA256 分别为 `e62756aafc1c653cdd1408fdbf558fd396ce1ef7ad99f2af50b0a6b67d00dd45` 与 `d7f18a9a2b9bb5ae12a906dd37bef43147158e8ec43ecbe300f2c6776f374f8e`，状态为 `downloaded`，`used_by` 为空。
- `scripts/build_assets.py`：manifest 纳入顶层来源；配置 SHA256 与实际文件不一致时报错；输出 `access_date` 并合并重复来源的 `used_by`。
- `tests/test_asset_build.py`：新增顶层来源入 manifest 与错误哈希拒绝两项测试；资产构建测试现为 9 项。
- 数据核对：BacMet2 EXP 为 753 条记录、mapping 754 行；5 个 BAC ID 各对应两个不同 gene/accession，后续转换不能用 BAC ID 单独去重；FASTA 为蛋白序列，不能直接用于现有 blastn 核苷酸库。
- 验收：`python -m pytest -q tests/test_asset_build.py` → 9 passed；`python scripts/build_assets.py --config assets/sources.json normalize` / `validate` → 7 个面板记录数不变；`python -m pytest -q` → **350 passed**。
- 待办：MRG 真实面板需选择 nucleotide panel（如 MEGARes BacMet 子集）或切换到 blastx/DIAMOND 蛋白通路；BacMet/MGE/ISfinder 等来源的许可与再分发条款未确认；基准集 truth/validation_set 未构建；未提交 git。

## 23. 本轮备注（BacMet2 蛋白面板与 MRG blastx）

- 本轮不改核心算法、画像、归属判定与 report 渲染；新增 MRG 蛋白比对通路，保留 `--mrg-mode blastn` 旧路径，CLI/pipeline 默认改为 `blastx`。
- `scripts/build_assets.py`：新增 `bacmet_exp` transform，按 `BAC ID + Accession` 连接 FASTA/mapping，显式生成 `mrg_type|BacMet2|name` header；未知机制写 `other`，不回退为 `efflux`；接受源数据已知别名 `opmD/nmpC→ompD/nmpC`、`copA→pcoA`，4 段无 gene header 以 mapping 为准。
- `assets/sources.json`：MRG panel 改由 BacMet2 EXP 753 条蛋白序列生成，`mrg_type` 允许 `other`，两个原始来源 SHA256 继续校验，manifest 中 `used_by` 合并为 `mrg`。
- `extarg/common/blast.py`：`BlastRunner` 新增 `blastx`；`makeblastdb` 支持 `dbtype=prot`；新增 `run_blastx`，outfmt 6 解析与 blastn 一致。
- `extarg/evidence/mrg.py`：`MRGType` 新增 `OTHER`；`search_mrg_panel` 按 `mrg_mode` 选择 blastn/blastx；blastx 命中的 query 坐标已是 contig 核苷酸坐标，负链由 `query_start > query_end` 判定。
- `extarg/cli.py` / `extarg/pipeline.py`：`build-db`、`search`、`run`、`pipeline` 支持 `--mrg-mode` 与 `--blastx`；MRG 专用参数不传给其他检索封装。
- `tests/test_search_chain.py`：`_patch_searches` 同时替换 MRG 的 `run_blastn` 与 `run_blastx`，避免默认 blastx 下五类 hits 链路测试调用真实外部程序。
- 类型分布（753 条）：`efflux` 246、`regulator` 128、`modifier` 97、`porin` 19、`other` 263；`other` 保留未明确机制的 BacMet 条目，避免错误机制归因。
- 验证：`normalize` / `validate` 通过 7 个面板，MRG 753 条；`pytest tests/test_blast_commands.py tests/test_mrg.py tests/test_asset_build.py` → 29 passed；`python -m pytest -q` → **355 passed**；真实 `build-db --mrg-mode blastx` 生成 `mrg.phr/.pin/.psq`，`search --mrg-mode blastx` 空命中与阳性命中均写出合法 `mrg_hits.tsv`，阳性命中 `BAC0001_abeM_Q5FAM9` identity/coverage 均为 1.0。
- 待办：BacMet 与 MGE/ISfinder 的许可及再分发条款未确认；MRG `other` 条目需人工审阅后再用于机制结论；truth/validation_set 未构建；未提交 git。


## 24. 本轮备注（Pfam-A HMM 保守结构域路线）

- 本轮将保守结构域证据从 blastn 代表序列切换为 Pfam-A HMM；默认 `domain_mode=hmm`，`--domain-mode blastn` 保留为 legacy marker 回退，不改变其它四类检索逻辑。
- 新增 `extarg/common/hmmer.py`：`HmmerRunner`、`HmmerDomainHit`、`Hmmer*Error`、`has_valid_index`、`run_hmmpress`、`parse_domtblout`、`run_hmmscan`；subprocess 列表参数、`shell=False`、失败写 journal、临时 domtblout 清理、支持 `--cut_ga` 与 `-E`。
- `extarg/evidence/domain.py`：新增标准遗传密码六框翻译、反向互补、ORF 切分（默认最短 20 aa）、domtblout envelope 坐标映射回 contig 1-based 闭区间、Pfam accession 去版本号、按 `(contig_id, domain_id, start, end)` 去重；`search_domain_hmm` 已实现，`search_domain_markers` 保留。
- `extarg/pipeline.py` / `extarg/cli.py`：`build-db` 将 `.hmm.gz` 解压或复制为 `<db>/domain.hmm` 并执行 `hmmpress`，校验 `.h3{f,i,m,p}`；`search` 使用 `<db>/domain.hmm` 调用 `hmmscan`。新增 `--domain-hmm`、`--domain-mode`、`--domain-min-orf-aa`、`--domain-hmm-cut-ga`、`--hmmpress`、`--hmmscan`、`--hmmpress-timeout`；`--domain-marker-fasta` 改为可选。`.hmm` 与四个索引必须同时保留，因此不提供删除 `.hmm` 的选项。
- `scripts/build_assets.py` / `assets/sources.json`：新增 `pfam_hmm_dat` transform 与 `domain_metadata` TSV panel（9 字段，key 为去版本 Pfam accession）；登记 Pfam 39.0 `.hmm.gz`/`.dat.gz`/`.version.gz` 顶层 source、SHA256、CC0 1.0 许可与 Mistry 2021 引用。domain marker panel（2 条 smoke-test）标注为 legacy blastn fallback。
- 真实 Pfam 39.0 数据：`Pfam-A.hmm.gz` 658,389,433 B，解压 3,647,010,479 B，53275 条 HMMER3 记录；`.dat.gz` 解压 8,477,136 B；`.hmm` 与 `.dat` 的 AC/ID/ACC/NAME 双向差集为 0。`domain_metadata.tsv` normalize/validate 通过，53275 条。
- 资产目录整理：删除根目录 88 字节占位 FASTA/TSV（`arg_panel_env.fasta`、`mge_panel.fasta`、`mrg_panel.fasta`、`tax_marker_panel.fasta`、`domain_marker_panel.fasta`、`domain_kmers.tsv`）；真实面板统一保留在 `assets/panels/`，根目录只保留 `sources.json`、`manifest.json`、`checksums.sha256`、`raw/` 与 `panels/`。`assets/` 仍被 `.gitignore` 忽略。
- 验收：`python -m pytest -q` → **375 passed**；`normalize` / `validate` 8 个面板通过，`domain_metadata.tsv` 53275 条；`python -m compileall -q extarg scripts tests` 通过。
- 边界（历史，已被 §25/§26 更新）：当时本机未安装 HMMER（`hmmpress`/`hmmscan` 不在 PATH，`pyhmmer` 未安装），Pfam HMM 建库/检索尚未做真实端到端实跑；HMM 索引与 `<db>/domain.hmm` 合计体积较大，发布策略待定。2026-12-03 已在 WSL 实跑全 Pfam 与开发子集。
- 关联：`EXTARG_CHANGELOG.md` 2026-12-02 条目、`assets/sources.json`、`assets/panels/domain_metadata.tsv`、`tests/test_hmmer.py`、`tests/test_domain_hmm.py`。
- 提交：`8db292c feat(domain): 接入Pfam-A HMM结构域通路，保留blastn回退`。

## 25. 本轮备注（真实 HMMER 冒烟与 domtblout 解析修正，2026-12-03）

- 环境：WSL2 Ubuntu-24.04 + apt 安装 HMMER（`hmmpress`/`hmmscan`/`hmmemit`/`hmmfetch`）与 BLAST+；Linux venv 位于 `~/venvs/extarg`。**不要把 venv 建在 `/mnt/d`（NTFS）**，否则 pip bootstrap 会残缺（缺 `pip` 脚本、`pip._vendor.pyparsing` 丢失），表现为 PEP 668 `externally-managed-environment`。
- 关键修复：HMMER `--domtblout` 实际为**空白分隔**（0 制表符、22 固定列 + 可含空格的 description），原 `hmmer._parse_domtblout_handle` 用 `csv.reader(delimiter="\t")` 会把每行当成 1 列丢弃，导致真实 `search_domain_hmm` 返回 `hits=0`。现改为 `line.strip().split(None, 22)` 保留多词描述，并移除 `csv` 导入。此前 375 测试全绿是因为夹具用制表符分隔，从未跑真实 HMMER。
- 回归测试：`tests/test_hmmer.py` 夹具改为空白分隔真实格式，新增 `test_parse_domtblout_real_whitespace_format`（覆盖多词描述与字段切分）。
- 冒烟证据：抽 3 条 Pfam HMM → `hmmpress` → `hmmemit -c` 造共识蛋白 → 反向翻译成 contig → `search_domain_hmm` 得到 3 hits（PF51254 1–423、PF26733 1–366、PF10417 1–123），坐标映射与 accession 去版本号正确。
- 验收：Windows `python -m pytest -q` → **376 passed**；WSL Ubuntu-24.04 `pytest -q` → **376 passed**；HMMER 真实工具链可用；46 模块、27 桩不变。
- 全库实测（2026-12-03，WSL ext4）：全 Pfam 53275 条 `hmmpress` 用时 2m21s，产物约 7.5GB（domain.hmm 3.4G + h3m 1.5G + h3p 1.7G + h3f 858M + h3i 5.1M）；全库 `hmmscan` 正对照 3 ORF 得 3 hits，**峰值 RSS 仅约 68MB**，单线程约 1m45s（约 35s/ORF）——内存不是瓶颈，**耗时/CPU 才是规模问题**。
- 管线端到端（2026-12-03，WSL ext4，候选 1）：`--db ~/extarg_db` 复用已 press 的 `domain.hmm`，`build-db` 自动跳过 domain 重建、仅建其余四库（6.9s）；`extarg search S1` 五类检索全跑（约 36.7s），`hits/domain_hits.tsv` 正确写出 3 条（PF51254 1–423、PF26733 1–366、PF10417 1–123），其余四类为空表仅表头。证明 CLI→参数→HMM→domtblout 解析→落表在全库条件下无隐藏边界 bug。运行目录 `~/extarg_run/S1`、库 `~/extarg_db`。
- 边界：尚未用全库对真实样本跑 evidence/score/report；大规模 hmmscan 仍需 `--cpu` 批量/pyhmmer 或课题组服务器；BLAST+/HMMER 仍是外部依赖。

## 26. 本轮备注（ARG/MGE/MRG 的 Pfam 开发子集，2026-12-03）

- 范围澄清：**只有 domain 证据通道使用 Pfam**；ARG/MGE/MRG/tax 各自走独立库（CARD/MGE/MRG 蛋白/16S marker），因此不存在“tax 的 Pfam 子集”。子集只替代 domain 通道，最终结果仍用全 Pfam。
- 选取规则：`extarg/common/pfam.py` 对 `assets/panels/domain_metadata.tsv`（Pfam 39.0，53275 条）按四类关键词正则高召回筛选并取并集、按去版本 accession 去重。类别：`MGE_mobility`（转座/整合/重组/接合/质粒等）、`ARG_enzyme`（β-内酰胺酶/氨基糖苷/乙酰转移酶/四环素/大环内酯等）、`MRG_transport`（外排/ABC/MFS/RND/孔蛋白/渗透酶等）、`MRG_regulator`（TetR/LysR/AraC/GntR/MarR/双组分等）。关键词只命中真实 Pfam 模型，相对全库仅可能漏检，不会引入伪造模型。
- 新增/改动：`extarg/common/pfam.py`（选取、HMM 记录流式抽取、`.hmm.gz` 透明读取、manifest 写出）、`scripts/build_pfam_subset.py`（CLI，生成子集并可选 `hmmpress`）、`tests/test_pfam_subset.py`（5 项：版本去重、分类选取、去重排序、plain/gzip 抽取、manifest）。
- 生成结果（WSL ext4）：`~/extarg_db/pfam_arg_mge.hmm` 选中 **725** 条（MGE 309、ARG 122、MRG 转运 256、调控 38）；`real 0m30.1s`（含 `hmmpress`）；文件 58M + 索引 h3f 13M / h3i 59K / h3m 24M / h3p 28M；清单 `~/extarg_db/pfam_arg_mge_accessions.tsv`（accession/name/category/description，可审计）。
- 验证：从全库抽 4 个跨类模型（PF00589 Phage_integrase、PF00144 Beta-lactamase、PF00664 ABC_membrane、PF00440 TetR_N）→ `hmmemit -c` 共识 → 反向翻译 → 对子集 `hmmscan`，4 个预期模型全部命中；额外 PF13354 为 β-内酰胺酶相关真实模型，属合理交叉命中。
- 验收：Windows `python -m pytest -q` → **381 passed**；WSL Ubuntu-24.04 → **381 passed**；47 模块、27 桩不变。
- 文档同步：`EXTARG_SNAPSHOT.html` 已同步到 2026-12-03 的 381 passed / 47 模块 / HMMER 实跑 / 725 条开发子集口径；新增 `EXTARG_VALIDATION.md` 固化环境、命令、原始结果、解释与可删除/可重建产物；§20 历史快照条目已指向本节。
- 边界：子集仅用于本地快速迭代，不用于最终结论；720 级别子集仍高于“单测级”，后续可再加更小的 smoke 子集；`assets/` 仍被 `.gitignore` 忽略，生成的 HMM/索引与清单位于 `~/extarg_db`。
