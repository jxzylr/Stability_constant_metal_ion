# Stability_constant_metal_ion
Stability constant of some important metal ion in separation technology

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

- [合并去重表](datasets/nist46/combined_unique_values.csv)覆盖 76 种金属、88,264 条数值，其中 [K₁ 子表](datasets/nist46/combined_K1.csv)有 46,243 条。
- [跨库对照](datasets/nist46/comparison.csv)保留两库数值与配对条件。[大差异复核表](datasets/nist46/review_large_deltas.csv)列出名义条件可比且 log K 绝对差大于 0.5 的记录。
- NIST 来源为 [National Institute of Standards and Technology, SRD 46 v8.0](https://doi.org/10.18434/M32154)。本仓库于 2026-12-12 筛选并合并数据。补充候选无法直接换算成 SC 缺失实验数。
