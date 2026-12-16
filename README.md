# 金属配位稳定常数数据库

**[在本地打开或迁移项目](LOCAL_MIGRATION.md)** · [V2 离线查询页](StabilityAtlas_v2/atlas.html) · [V2 数据与复现说明](StabilityAtlas_v2/) · [SQLite 压缩包](StabilityAtlas_v2/stability.sqlite.zip)

当前版本整合 SC-Database、NIST SRD 46 与 JESS v8.9。按配体组织数据，支持金属反查、双金属对照及游离配体质子化查询。查询页下载后可离线打开。

| 当前版本 | 内容 |
|---|---|
| [配体目录](StabilityAtlas_v2/01_ligands.csv) · [金属目录](StabilityAtlas_v2/03_metals.csv) | 6,736 个配体编号，179 个金属物种标记，77 种元素 |
| [配体检索表](StabilityAtlas_v2/02_by_ligand.csv) · [金属反查](StabilityAtlas_v2/04_by_metal.csv) | 同一批 133,496 个归组值，包含 K₁、后续逐级常数、累积常数及其他定义 |
| [保留原行版](StabilityAtlas_v2/19_all_values_by_identity.csv) · [来源编号](StabilityAtlas_v2/07_sources.csv) | 135,171 行，关联 151,627 个来源编号。1,670 个新增归组值的单位需进一步核对 |
| [游离配体质子化](StabilityAtlas_v2/06_protonation.csv) · [双金属对照](StabilityAtlas_v2/11_comparison_index.csv) | 23,847 条质子化数据，双金属差值仅供名义条件下对照 |
| [归并明细](StabilityAtlas_v2/13_merged_ligands.csv) · [待复核清单](StabilityAtlas_v2/20_review_by_identity.csv) | 将 780 个旧配体编号归入 348 组，保留异构体和身份不明候选的区分 |
| [V1 快照](StabilityAtlas/) · [JESS 结果、来源与许可](JESS/results/) | 配体归并前的三库基线、提取脚本和审计表 |

## SC-Database 水溶液稳定常数

| 数据入口 | 内容 |
|---|---|
| [金属主表](datasets/sc_database/metals_aqueous_I_le_1.csv) | 74 种金属的 62,137 条常数，名义离子强度 ≤ 1 |
| [K₁ 子表](datasets/sc_database/metals_K1_only.csv) | 30,865 条第一步形成常数 |
| [按元素下载](datasets/sc_database/by_element) · [覆盖统计](datasets/sc_database/coverage.csv) | 含各元素实验数、入选数和导出限制 |
| [数据说明与复现](datasets/sc_database) | 筛选条件、类金属表、实验审计和验证结果 |
| [原始 PDF](origin_pdf) · [来源及 SHA-256](origin_pdf/sources.csv) | 上游网页全部 86 份查询报告 |
| [原有 Yb³⁺ / Lu³⁺ 数据](datasets/README.md) · [Lu³⁺ 结构计算](lu_complexes/LOCAL_HANDOFF.md) | 保留原数据版本及模型交接记录 |

大文件可通过 GitHub 的 **Download raw file** 下载。Cu(II)、Ni、Zn 受上游单次导出 4,999 条实验的限制，详情见[来源说明](origin_pdf/README.md)。

## NIST SRD 46 与 SC 跨库对照

[数据说明、来源和验证](datasets/nist46/) · [NIST 主表](datasets/nist46/metals_aqueous_I_le_1.csv) · [Cu²⁺、Ni²⁺、Zn²⁺ 补充候选](datasets/nist46/Cu_Ni_Zn_candidates.csv)

- [合并去重表](datasets/nist46/combined_unique_values.csv)覆盖 76 种金属、88,252 条数值，其中 [K₁ 子表](datasets/nist46/combined_K1.csv)有 46,231 条。
- [跨库对照](datasets/nist46/comparison.csv)保留两库数值与配对条件。[大差异复核表](datasets/nist46/review_large_deltas.csv)列出名义条件可比且 log K 绝对差大于 0.5 的记录。
- NIST 来源为 [National Institute of Standards and Technology, SRD 46 v8.0](https://doi.org/10.18434/M32154)。本仓库于 2026-12-12 筛选并合并数据。补充候选无法直接换算成 SC 缺失实验数。
