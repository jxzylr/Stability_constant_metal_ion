# NIST SRD 46 水相稳定常数与 SC 跨库对照

本项目于 2026-12-12 从 NIST SRD 46 的 SQLite 转换版提取金属配合物形成常数，与[本仓库 SC 数据集](../sc_database/)匹配。原始数据归属及引用见文末。两个数据源的范围、评选规则和记录粒度不同。一个实验可以包含多个常数，一条评选值也可能综合多篇文献。

## 先看哪些表

| 文件 | 内容 |
|---|---|
| [Cu²⁺、Ni²⁺、Zn²⁺ 补充候选](Cu_Ni_Zn_candidates.csv) | 583 条，包含 SC 原始实验表匹配标记 |
| [全部补充候选](supplement_candidates.csv) | 1,830 条，涉及 1,047 个金属物种与配体组合 |
| [NIST 主表](metals_aqueous_I_le_1.csv) · [仅 K₁](metals_K1_only.csv) | 28,453 条入选常数，其中 16,759 条 K₁ |
| [NIST 分元素表](by_element/) · [物种统计](coverage.csv) | 70 种金属，115 种物种标记，2,953 个配体编号 |
| [合并去重表](combined_unique_values.csv) · [合并 K₁](combined_K1.csv) | 76 种金属，88,252 条数值，其中 46,231 条 K₁ |
| [配体对应表](ligand_crosswalk.csv) · [按离子统计](match_by_ion.csv) | 可检查每个配体的两库编号、名称、化学式及匹配依据 |
| [跨库数值比较](comparison.csv) · [大差异复核表](review_large_deltas.csv) | 同一 NIST 记录可对应多条 SC 记录 |
| [匹配状态](match_status.csv) · [NIST 全部 K 类记录](K_audit.csv) | 含未匹配、排除和待核查记录 |
| [参考文献索引](pair_bibliography.csv) | 按 NIST 的 ligand_id 和 metal_id 关联，保留原库 not_used 标记 |
| [类金属单表](metalloids_aqueous_I_le_1.csv) | 类金属与金属分开 |
| [筛选统计](summary.json) · [对照统计](comparison_summary.json) · [校验报告](validation.json) | 统计与复现核对 |

CSV 使用 UTF-8 BOM。GitHub 无法预览大表时可点 Download raw file。导入时将编号、化学式和带有特殊符号的字段设为文本。

## Cu、Ni、Zn 的补充范围

| 物种 | NIST 入选常数 | K₁ | SC 主表未匹配的候选常数 | 其中 SC 原始实验表也未匹配 | 对应原表未匹配配体数 |
|---|---:|---:|---:|---:|---:|
| Cu²⁺ | 3,578 | 2,049 | 398 | 395 | 191 |
| Ni²⁺ | 2,682 | 1,421 | 120 | 103 | 64 |
| Zn²⁺ | 2,083 | 1,249 | 65 | 45 | 37 |

只有配体已跨库对应、且 SC 筛选主表缺少该金属物种和该配体组合的记录才列为补充候选。sc_audit_match 为 yes 表示该组合在未筛选 SC 实验记录中出现过。no 表示按当前物种及配体编号未检出，其他别名或不同物种标记仍可能导致漏配。两库重叠程度未知，不能用候选常数行数抵扣 SC 网站未导出的 8,766 条实验。

例如，NIST 编号 108604 的 Cu²⁺–EDTA 在 25 ℃、I = 0.1 下 log K₁ = 18.78。NIST 配体编号 6277 对应 SC 编号 120。脚注仅标明 K⁺ 盐，故未推定具体阴离子。

## NIST 筛选口径

- 读取主表 verkn_ligand_metal，按 constanttypNr = 3（K）保留 60,540 条记录供审计。未叠加高度重复的历史表 verkn_ligand_metal_sic。record_id 对应主表主键。排除 H⁺、铵盐和非金属中心，类金属单列。金属物种保留含氧离子及有机金属基团，不能当作相同价态的裸离子。
- 要求 solvent 明确为 H2O，0 ≤ ionic_strength ≤ 1，且能识别配体、反应定义及无括号的数值。temperature_C 保留原温度。脚注明确 molal 时标记 mol/kg，其余单位保留 source_unspecified。electrolyte 只填写脚注明确指出的具体电解质。空值表示未明确指明，详见 footnote。source_error 原样保留，未换算误差。
- 只选能与所列反应模式匹配的二元形成常数。K1 对应 [ML]/[M][L]，Kn 为逐级，Bn 为累积。另保留部分质子化配体加成、质子耦合及多核反应。M 代表 metal_ion，L 按原库定义，parent 是母体标记，ligand_state 是反应中的配体形态。不同反应请查看 quotient 和 definition_id。单纯质子化、溶度积及不支持的定义留在审计表。括号值转待核查，不自行消去限定符。
- 转换版配体编号 6362、6364 的名称字段混入相邻记录，另有配体编号 6361、6363 无对应行。异常条目仅保留在审计表，分别标记为 corrupt_ligand_field 或 missing_ligand_or_definition。未推测修复名称或分子式。
- NIST 未提供可直接使用的配体 CAS 字段，未将 SC 登记号回填为 NIST 原始数据。配体、金属组合的参考文献可能有多篇，不能把其中某一篇指派给具体数值。

## 跨库匹配和去重

1. 按元素计数规范化分子式，保留母体 L 定义、名称和别名信息。采用唯一的名称、分子式和母体组合，另对照 24 个无机配位形态及 30 组人工核对的有机同义名。保留立体标记。仅分子式相同不足以确定同一配体。600 个 NIST 配体已建立对应，15,643 条 NIST 常数的配体仍未对应，保留独立编号。映射结果仍需按具体体系复查。
2. comparison.csv 要求金属物种、已匹配的配体、反应标记、温度及名义离子强度一致。计算 Δ = log K(NIST) − log K(SC)。共 11,126 个候选配对。same_medium 包括明确指定同一种背景盐或两边均为无指定盐的 I = 0 极限，且无单侧 mol/kg 标记。其他情况分别标记盐未知、盐不同或单位可疑。未知单位、实验方法和文献来源仍可能造成偏差。
3. 在 1,331 个 same_medium 配对中，绝对差中位数为 0.02。复核表按绝对差降序列出超过 0.5 的 146 组。0.5 仅为本项目复核阈值。未自动选取较优数据，也未对差异值求平均。
4. 合并表按以上可比条件及相同 log K 数值分组，包含库内和跨库重复值。盐未明确时仅折叠除主键外全部输出字段相同的 NIST 行。温度缺失、反应不同或介质不确定的跨库数据保持独立。结果用于数值检索，独立实验及文献数量应查源表。
5. 合并表 uid、名称、参考码等信息取组内首条，跨库时 SC 在前。source_uids 用竖线列出组内全部来源，count 为条数。SC 编号依次为 SC、元素、报告分段、实验编号、常数序号。NIST 编号为 NIST 及 record_id。ligand_key 使用统一后的配体标识。所有 90,590 条源记录均可回溯。

## 来源及复现

原始数据来自美国国家标准与技术研究院（NIST）。Donald R. Burgess (2004), *NIST SRD 46. Critically Selected Stability Constants of Metal Complexes, Version 8.0 for Windows*, National Institute of Standards and Technology, [DOI 10.18434/M32154](https://doi.org/10.18434/M32154)。采用 Naoyuki Hatada 的 [SQLite 转换版及使用说明](https://github.com/n-hatada/stability-constant-explorer/tree/5188495b1eae8331291e33dd5ec2c2010f8c1b59)。本项目对数据进行了筛选、化学标记整理、来源关联、跨库对照及数值去重，属于派生数据。上游转换或原库可能存在错误。自动校验检查来源与内部一致性，未逐篇核验原始实验。

在仓库根目录使用 Python 3.10+ 和标准库。脚本可自动下载固定版本的数据库并检查 SHA-256，或使用本地同版本文件。以下示例将数据库保存在系统临时目录。

```bash
python3 scripts/extract_nist.py /tmp/NIST_SRD_46_ported.db
python3 scripts/compare_nist_sc.py
python3 scripts/validate_nist.py /tmp/NIST_SRD_46_ported.db
```
