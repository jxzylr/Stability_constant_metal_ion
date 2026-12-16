# JESS v8.9 水溶液稳定常数及 SC、NIST 对照

数据快照，2026-12-14。原有的 SC、NIST 表保持不变。

## 使用入口

| 文件 | 行数 | 用途 |
|---|---:|---|
| [Cu²⁺、Ni²⁺、Zn²⁺ 优先核对清单](Cu_Ni_Zn_K1_referenced_W5plus.csv) | 185 | 119 个金属物种与配体组合，附文献、数值页和参考文献页 |
| [三种离子全部补充候选](Cu_Ni_Zn_candidates.csv) | 865 | 包括不同常数定义、条件和可靠性等级 |
| [全部金属补充候选](supplement_candidates.csv) | 4,581 | 已对应配体且原两库入选表中未匹配到的 1,390 个组合 |
| [三库合并表](combined_unique_values.csv) | 135,171 | 77 种元素，保留所有来源编号 |
| [三库 K₁](combined_K1.csv) | 66,434 | 合并表中标签为 K1 的记录 |
| [JESS 水相主表](metals_aqueous_I_le_1.csv) | 61,037 | 74 种元素、134 个金属物种标记、1,775 个配体符号 |
| [JESS K₁](metals_K1_only.csv) | 28,281 | 仅保留 M + L ⇌ ML |
| [JESS 有引文且 W ≥ 5 的 K₁](K1_referenced_W5plus.csv) | 14,533 | 建议优先核对的子集 |
| [分元素表](by_element/) · [覆盖统计](coverage.csv) | 74 个文件 | 各元素的记录数、K₁、配体数、金属物种 |
| [全量 log K 审计](logK_audit.csv.gz) · [反应表](reactions.csv.gz) | 231,755 · 81,597 | 按 reaction_id 关联，含筛选原因、原文、物理页码 |

CSV 使用 UTF-8 BOM。建议按文本导入编号、CAS、温度范围、物种符号和化学式。gz 文件可用 gzip 解压或由 pandas 直接读取。各子表有重叠。

## 原 PDF 导出受限的三种离子

| 离子 | JESS 补充候选 | SC 全部导出实验也未匹配 | 有文献且 W ≥ 5 的 K₁ 候选 |
|---|---:|---:|---:|
| Cu²⁺ | 721 | 682 | 149 |
| Ni²⁺ | 86 | 69 | 24 |
| Zn²⁺ | 58 | 44 | 12 |
| 合计 | 865 | 795 | 185 |

候选按金属物种与配体编号检索原有 SC 和 NIST 入选表得到。sc_audit_match 进一步检索 SC 的 experiment_audit.csv。no 表示在导出实验中也未匹配，yes 表示该组合存在于导出实验，not_linked_to_SC 表示仅对应 NIST 编号。三种离子分别合计 795、47、23 条。最后一列另按引用和权重筛选，包含三类状态。若只想先看在 SC 实验表中未匹配的优先 K₁，可在 185 条中筛选 no，得到 168 条。配体别名、数据库收录范围和筛选差异都会影响结果，无法据此推算 SC 尚未导出的实验数。

## 提取和限制

1. 以 JESS 反应号及表内序号生成 uid。全套反应表出现 435,814 行 lgK，同一行常见于多个卷。核对重复原文，去重后保留 231,755 行，记录首次出现的 pdf 和物理页 page。未将焓、熵或电势作为 log K。核对示例为 JESS:170:15，C10R.PDF 第 20 页，Cu²⁺ 与 EDTA⁴⁻，25 °C、0.1 mol/L KNO₃，log K₁ 为 18.87，W 为 6，参考文献号 145。
2. 依据物种表核对元素和电荷守恒。选取可解析的单一金属类型和单一配体类型的形成反应。分开记录逐级 K、累积 B、多核、质子化及伴随放出质子的反应。K1 仅用于直接形成 1∶1 配合物的第一步。未将累积常数换算成逐级常数。对于带质子反应，务必查看 equation。binding_formula 和 binding_cas 对应配位形式，parent 字段仅在原库可核对中性形式时给出。详见 [物种信息](ligands.csv)。
3. 按 JESS 说明，默认溶剂为水，温度单位 °C，离子强度默认为 mol/L，标记 /m 时为 mol/kg。仅接受数值明确且在 0 至 1 之间的离子强度，介质限无限稀释和脚本列出的明确电解质。两种单位各按其原数值筛选，不相互换算。排除权重 0、带 w 后缀及部分需复核的备注。介质未明、混合溶剂、氧化还原或相变等记录保留在审计表，status 仅列首个命中原因。温度范围照录，不参与数值匹配。
4. W 为 JESS 原有可靠性评估，5 表示单次测定平均水平，4 存疑，1 至 3 可能为估计或信息有限。入选表含 5,481 条无 ref_id 的编库数据，常由其他反应推算。新增元素锘 No 的三条 No²⁺ 均为 W=1 且未列文献。即使有文献也可能是评估值。建议按 [文献索引](references.csv) 回查 ref_id 和 technique。W ≥ 5 且有文献编号是本次优先复核标准，不保证独立测量或实验质量。

## 三库比对

- [配体映射](ligand_crosswalk.csv)以可验证的中性母体分子式、质子数定义和 CAS 或精确别名交叉核对。另核对了部分无机配位形式与常用同义名。接受 867 个一对一映射。其余 908 个含 43 个 CAS 冲突和 82 个歧义项，沿用 JESS 独立编号。仅分子式相同不足以合并。异构体、消旋体和配位位点仍需人工复查。
- 沿用原两库的名义条件规则。金属物种、配体编号、常数标签、数值温度、离子强度、电解质和单位类别相符且 log K 数值相等时归为一行。I=0 时将原表空介质或 none 与无限稀释对应。非零离子强度下不以未知电解质配对。mol/kg 单列，原库未标明单位的值沿用原项目做法归入非 mol/kg 组，属可能匹配。压力、测量方法和引文未参与分组，不能据此断定来自同一实验。
- 原 88,252 行保留，加上 46,919 个 JESS 单独成组的值。这一增量包括尚未确认配体对应关系的条目。不同数值保留原值，不取平均。source_uids 以竖线列出所有来源编号，count 为来源行数。合并行的化学式、文献等字段沿用首条来源，查 JESS 权重、单位、原文应通过 JESS 编号回连主表。
- [匹配状态](match_status.csv)中，13,164 条 JESS 记录与既有数值相等，6,540 条同条件有不同值且未找到相等值，23,455 条未找到相同条件，4,581 条属补充候选，13,297 条配体未映射。[同条件对照](comparison.csv.gz)有 31,035 对，绝对差中位数为 0.020。[大差异复核表](review_large_deltas.csv)列出绝对差超过 0.5 的 2,237 对。单条记录可对应多条对照记录。
- [提取统计](summary.json) · [比对统计](comparison_summary.json) · [自动校验](validation.json)。核对了文件散列、原文行和页码、K₁ 计量关系、已列引文编号、各子表以及 151,627 个入选来源编号的完整性。未逐篇回查实验论文。

## 来源、署名与使用条件

JESS Thermodynamic Database v8.9, 24-Jan-2023，Josep Bonet, Montserrat Filella, Peter M May, Ruth F May and Kevin Murray，under the auspices of Murdoch University and the University of Geneva。[原始 DOI](https://doi.org/10.5281/zenodo.7700024) · [此次使用的公开镜像及固定版本](https://github.com/YohannLeGuennec-UnivLorraine/logK25/tree/11c1164e9a23d7a29c88c5c553bdf5c9973e066a/External%20databases/JESS)。

本次从上述固定版本的公开镜像取得 262 份 PDF 并重新打包。Git 仓库仅收录派生数据及许可文件。镜像包内含介绍、使用说明、许可原件、129 份反应表、129 份物种表和 E.PDF。各文件的 SHA-256 见 [校验清单](scripts/sha256.json)。

JESS 权利保留。Fairwater Enterprises Pty Ltd 的[许可及免责声明原件](03-Licence%20copyright%20and%20disclaimer.pdf)随附。使用须适当署名，传播原文件须附完整免责声明。材料按原样提供，不作保证，使用风险由使用者承担。

SC 数据来自 [Equilibrium data 的 SC-Database 报告](https://equilibriumdata.github.io/sc-database.html)。NIST 来源为 Donald R. Burgess (2004), [NIST SRD 46 v8.0](https://doi.org/10.18434/M32154)，经 [Naoyuki Hatada 的 SQLite 转换](https://github.com/n-hatada/stability-constant-explorer/tree/5188495b1eae8331291e33dd5ec2c2010f8c1b59)。原两库数据与脚本固定于 [Stability_constant_metal_ion 的 2e95a13 版本](https://github.com/jxzylr/Stability_constant_metal_ion/tree/2e95a134c6c6cf0b9dc950067d8023bb9e4ca187)。本结果为派生数据。

## 复现

测试环境使用 Python 3.12 和 Poppler pdftotext 25.03.0。在仓库的 JESS 目录中执行，需准备 JESS-v8.9-mirror.zip，压缩包根目录直接包含 262 个 PDF 文件。脚本会重写 results 下的派生文件，原仓库只读。

```bash
repo=$(cd .. && pwd)
cache=$(mktemp -d)
python3 -B results/scripts/read_jess.py "$cache" JESS-v8.9-mirror.zip
python3 -B results/scripts/extract_jess.py "$cache"
python3 -B results/scripts/merge_jess.py "$repo"
python3 -B results/scripts/focus.py
python3 -B results/scripts/validate.py "$cache" "$repo"
```
