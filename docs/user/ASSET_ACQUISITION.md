# 资产获取与校验

本文说明从克隆仓库到生成可用面板的完整步骤。`assets/` 下的原始数据与派生面板**不入库**
（见 `THIRD_PARTY_LICENSES.md`），但获取配置 `assets/sources.json` 随源码分发。

## 1. 自动获取

```bash
python scripts/build_assets.py fetch --config assets/sources.json
```

- 有 `url` 的来源会下载并校验配置中的 SHA256；已存在且哈希一致时跳过，`--force` 强制重下。
- 无 `url` 的来源不会下载，而是打印 `manual download required` 及官方页面。
- **只要仍有需手动下载的来源，退出码为 2**，这是预期行为。
- 全部就绪后可执行 `--normalize` 在下载校验通过后立即归一化。

## 2. 需手动获取的来源

| 来源 | 下载页 | 目标路径 | 版本 | 许可 |
|---|---|---|---|---|
| CARD | https://card.mcmaster.ca/download/ | `assets/raw/card/4.0.2/` | 4.0.2 | 非商业科研；商业需授权 |
| BacMet2 | http://bacmet.biomedicine.gu.se/download_temporary.html | `assets/raw/mrg/bacmet2.0/` | 2.0 (2018-03-11) | 版权保留；再分发未确认 |
| TnCentral | https://tncentral.ncc.unesp.br/download.html | `assets/raw/mge/tnc/` | 下载于 2026-12-01 | CC BY 4.0 |
| TnCentral+ISfinder（可选） | https://tncentral.ncc.unesp.br/download.html | `assets/raw/mge/tnc+isfinder/` | 下载于 2026-12-01 | ISfinder 非商业；**禁止再分发** |

### CARD 4.0.2

在官网注册并接受许可后下载 4.0.2 数据包，至少放置以下三个文件：

```text
assets/raw/card/4.0.2/nucleotide_fasta_protein_homolog_model.fasta
assets/raw/card/4.0.2/aro_index.tsv
assets/raw/card/4.0.2/aro_categories_index.tsv
```

CARD 不提供稳定的直链，因此 `sources.json` 中 `url` 为空，必须手动获取。
`validate` 会把实际 SHA256 写入 `assets/panels/asset_manifest.json` 与 `checksums.sha256`。

### BacMet2

从官方临时下载页获取以下两个文件：

```text
assets/raw/mrg/bacmet2.0/BacMet2_EXP_database.fasta
assets/raw/mrg/bacmet2.0/BacMet2_EXP.753.mapping.txt
```

已知 SHA256：

```text
e62756aafc1c653cdd1408fdbf558fd396ce1ef7ad99f2af50b0a6b67d00dd45  BacMet2_EXP_database.fasta
d7f18a9a2b9bb5ae12a906dd37bef43147158e8ec43ecbe300f2c6776f374f8e  BacMet2_EXP.753.mapping.txt
```

### TnCentral / ISfinder

TnCentral 单源（可再分发，CC BY 4.0）放置：

```text
assets/raw/mge/tnc/nc_tncentral.fa.zip
1304fd8cb390a7801a339e88b25210de85357ebe4372f710e75ac30867980102
```

TnCentral+ISfinder 复合包为**可选**输入，仅用于本地研究；因 ISfinder 禁止再分发，
对应的派生面板会标记 `redistribution=prohibited`，不得随仓库或 Release 分发：

```text
assets/raw/mge/tnc+isfinder/nc_tncentral_isfinder.fa.zip
607fb4bf2cb6573aeea92e35e42f1fa41605282ce0d8eece693883a71417ee8b
```

### Pfam 与 NCBI Taxonomy

以下来源有稳定直链，`fetch` 会自动下载并校验：

- Pfam：`Pfam-A.hmm.gz`、`Pfam-A.hmm.dat.gz`、`Pfam.version.gz`（CC0 1.0）
- NCBI：`new_taxdump.tar.gz`、`nucl_gb.accession2taxid.gz` 与 RefSeq 16S Targeted Loci

## 3. 归一化与校验

```bash
python scripts/build_assets.py normalize --config assets/sources.json
python scripts/build_assets.py validate --config assets/sources.json
```

期望面板记录数（参考）：

```text
arg_panel_env.fasta          6059
arg_panel.tsv                6059
mrg_panel.fasta               753
mge_panel.fasta              5553
tax_marker_panel.fasta      28048
taxonomy.tsv                28048
domain_metadata.tsv         53275
domain_marker_panel.fasta       2   # 冒烟/开发用，非全量 Pfam
```

`validate` 成功后生成 `assets/panels/asset_manifest.json` 与 `assets/panels/checksums.sha256`。

## 4. 许可与再分发边界

- CARD：非商业科研使用；商业用途需另行授权。
- BacMet2：版权保留，再分发条款未确认；派生的 MRG 面板默认不得再分发。
- TnCentral：CC BY 4.0，可再分发并需署名。
- ISfinder：仅限非商业科研，禁止再分发；含该源的复合面板必须标记为禁止再分发。
- Pfam：CC0 1.0。
- NCBI：公共领域（遵循 NCBI 免责声明）。

完整边界见 [`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md)。
