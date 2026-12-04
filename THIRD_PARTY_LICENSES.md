# 第三方数据与许可说明（THIRD-PARTY LICENSES / NOTICE）

EXTARG 源代码以仓库根目录的 `LICENSE`（MIT）授权发布。

**本仓库不随源码分发任何第三方序列数据库或归一化面板。** `assets/` 目录被
`.gitignore` 忽略，用户需通过 `scripts/build_assets.py fetch` 或官方渠道自行获取，
转换后的面板由用户本地生成。因此 EXTARG 的 MIT 许可不覆盖下列第三方数据；第三方数据
仍受其各自许可约束。请在再分发任何派生面板前，逐项确认下列条款。

## 数据来源与许可

| 数据来源 | 用途 | 许可 / 条款 | 再分发 |
|---|---|---|---|
| CARD 4.0.2 | ARG 面板（探针 + ARG 校验） | 仅限非商业科研使用；商业使用需另行授权 | 未确认，谨慎 |
| BacMet2 EXP 2.0 | MRG 蛋白面板（blastx） | 官方站点标注 Copyright © 2013–2018，保留所有权利；再分发条款未确认 | 未确认，谨慎 |
| TnCentral（非冗余 FASTA） | MGE 面板 | CC BY 4.0 | 允许（需署名） |
| ISfinder（可选，TnCentral+ISfinder 复合） | MGE 面板（可选） | 仅限非商业科研使用，禁止再分发 | **禁止** |
| NCBI RefSeq Targeted Loci 16S rRNA | 分类标记序列库 | NCBI 公共领域 / NCBI 免责声明 | 允许 |
| NCBI new_taxdump / rankedlineage / accession2taxid | 分类映射 | NCBI 公共领域 / NCBI 免责声明 | 允许 |
| Pfam 39.0（`Pfam-A.hmm`、`Pfam-A.hmm.dat`） | 蛋白保守结构域 | CC0 1.0 | 允许 |

## 引用

使用本工具或上述数据时，请同时引用对应数据源：

- CARD：Alcock et al., *Nucleic Acids Research* (2023), doi:10.1093/nar/gkac920。
- BacMet：Pal et al., *Nucleic Acids Research* (2014), doi:10.1093/nar/gkt1252。
- TnCentral：Ross et al., *Nucleic Acids Research* (2021)。
- Pfam：Mistry et al., *Nucleic Acids Research* (2021), doi:10.1093/nar/gkaa913。
- NCBI RefSeq / Taxonomy：见 NCBI 官方引用说明。

## 处理建议

1. 仅发布源代码、Dockerfile 与构建脚本，不发布 `assets/raw/` 或 `assets/panels/`。
2. 若确需随发行版附带面板，必须排除 BacMet2 与 ISfinder 派生内容，并对 CARD 派生物取得授权。
3. 派生面板的再分发性以 `assets/manifest.json` 中每个面板的
   `redistribution` 字段为准（`prohibited` 的面板不得再分发）。

本文件不构成法律意见；正式发布前请由项目负责人复核许可条款。
