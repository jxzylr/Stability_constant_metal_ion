# Yb³⁺ / Lu³⁺ 水溶液稳定常数数据集

来源为本仓库 `origin_pdf/Yb.pdf`、`origin_pdf/Lu.pdf`，SC-Database 软件 5.81 / 数据版本 4.62。保留原文英文配体名称。CSV 为 UTF-8 BOM 编码，可用 Excel 打开。

## 文件

- `yb_lu_aqueous_I_le_1.csv`：合并主表，每行是一条实验条件下的一种常数。
- `yb3_aqueous_I_le_1.csv`、`lu3_aqueous_I_le_1.csv`：按金属拆分。
- `yb_lu_K1_only.csv`：仅主表的 K1，适合在同种常数之间比较；不合并不同温度/离子强度/文献的数值。
- `yb_lu_experiment_audit.csv`：全部 1,409 条实验的筛选依据与原文备注，包括没有可提取常数的实验。
- `yb_lu_excluded_or_review_constants.csv`：被排除或待核查的常数，含排除原因；不是满足条件的训练数据。
- `extraction_summary.json`、`validation_results.json`：提取统计与来源核对结果。

## 筛选规则与范围

1. 仅 Yb³⁺、Lu³⁺；Yb²⁺不纳入。原 PDF 分别有 791 和 618 条实验，完整读取，不抽样分页。
2. 排除 non-aq、alc/w、diox/w 等纯非水或水/有机混合溶剂。主表接受 NaClO4、NaCl、NaNO3、KCl、KNO3 的水溶液介质代码；none 且浓度为 0 按无背景电解质的水溶液极限处理，并在 aqueous_evidence 中标明这一解释。其他介质代码必须有明确水溶液或支持电解质的备注，否则放入待核查表。涉及有机溶剂而相别不明确的记录也放入待核查表。
3. 要求实验表 Conc 为单一明确数值且 ≤1，包含边界 1。var、dil、问号和缺失值不猜测。对于已知 1:1 背景电解质，采用所报浓度作为名义离子强度；这不等同于重新计算包含全部溶质的真实离子强度。原文明确使用 mol/kg 的记录保留单位，未换算为 mol/L。I=0 为原文的极限/外推值，不代表实际实验完全不含离子。
4. 通过液液萃取测得的**水相**形成常数不会仅因测量方法使用有机相而被删除；保留介质与完整备注供复核。明确标注非水相的记录不纳入。
5. 只提取“Lg K values”表格区及其续行。备注中的其他温度、外推条件或引用配体的常数不自动转成新数据行，以免把它们错误关联到当前温度和离子强度。完整备注已保留。
6. 主表保留可辨识的二元配体形成常数，包括逐级、累积、质子耦合和明确的多核配合物常数；排除溶解度积、电子氧化还原、其他配体参与的三元形成常数、单纯配合物质子化常数及定义无法可靠解析的常数。含三元数据的实验中，如果同时明确报告常规 K1/B2，仍可保留这些二元条目；原文标记 M 也保留。
7. 原文指出“Definitions wrong?”的实验转为待核查。原始文献并未逐篇重新评审；主表不代表所有数值的推荐可靠度。

## 关键字段

| 字段 | 含义 |
|---|---|
| metal_ion | Yb3+ 或 Lu3+ |
| ligand_name | PDF 配体简称；缺简称时采用描述中的名称 |
| chemical_formula | 原 PDF 配体标题中的化学式，**不一定是实际结合离子的化学式** |
| cas | 原 PDF 提供且通过 CAS 校验位检查的号码；缺失或校验错误时留空 |
| source_cas / cas_validation | 原始号码及校验结果；校验通过不能证明化学身份正确 |
| protonation_state | 相对原文 L 定义的结合形态，如 L、HL、H2L；不是某个 pH 下的溶液分布 |
| ligand_parent_notation | 原文母体标记，例如 H4L；未报告或非标准标记保留并提示 |
| proton_count_relative_to_L / proton_count_basis | 相对 L 的质子数及计数依据；累积显式配合物为整个配合物的总数，不能作为每个配体的质子数 |
| logk | 原文 Lg K 数值，即十进对数；不把 βn 当作 Kn，不做平均或换算 |
| constant_type / constant_label | 常数分类与原始标签，例如 K1、K2、B2、K(Yb+HL) |
| reaction_or_source_notation | 可确定的反应或原始定义；M 代表相应三价金属 |
| constant_basis | source_definition 或按总配体浓度定义的 conditional_total_ligand |
| ionic_strength / ionic_strength_unit | 筛选用的原文名义强度/浓度及单位；请同时阅读 source_concentration 和 aqueous_evidence |
| medium / temperature | 原文介质代码与温度；没有统一到 25 ℃ |
| source_pdf / pdf_page | PDF 文件及从 1 开始的物理页码 |
| experiment_no / database_record_id / reference_code | 实验、数据库记录和文献索引 |
| experiment_notes | 原文备注，可能包含其他条件、警告和定义 |

K1: M + L ⇌ ML；Kn: ML(n−1) + L ⇌ MLn；Bn: M + nL ⇌ MLn 的累积 βn。显式质子耦合反应另列，不能直接与 K1 比较。累积 MHxLy 仅确定整个配合物的质子计数；y>1 时不推断质子分配到哪个配体。

CAS 与化学式通常对应母体酸或原数据库登记物，不保证对应去质子化配位离子。没有通过“修正校验位”猜测 CAS，也没有联网补全未知号码。数值按原文保存，即使与其他文献不一致。原文配体定义缺失的 EGTA 等条目已在质子化状态中明确提示，使用时需复核。

## 复现

在仓库根目录执行：

```bash
python scripts/extract_yb_lu.py
python scripts/validate_yb_lu.py
```

仅依赖 Python 标准库和 `pdftotext`（Poppler）。提取脚本不修改原 PDF。来源核对可验证数值与页码的文本对应，不替代化学定义和原始文献的人工审核。
