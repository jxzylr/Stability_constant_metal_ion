# SC-Database 水溶液稳定常数

原始数据来自 [Equilibrium data](https://equilibriumdata.github.io/sc-database.html) 发布的 SC-Database 查询报告。[原始清单](../../origin_pdf/sources.csv)列出 86 份 PDF，对应 10,273 页、90 个独立实验列表、78,392 条实验。一次实验可能给出多种常数，也可能没有可筛选的常数。下表各行有重叠，不能相加。

| 文件 | 记录数 | 用途 |
|---|---:|---|
| [金属主表](metals_aqueous_I_le_1.csv) | 62,137 | 每行一个条件下的一条 log K，覆盖 74 种金属、114 个物种标记、3,907 个配体编号 |
| [K₁ 子表](metals_K1_only.csv) | 30,865 | 主表中原标签严格为 K1 的记录 |
| [类金属表](metalloids_aqueous_I_le_1.csv) | 135 | B、Si、Ge、As、Sb、Te 单独列出 |
| [按元素拆分](by_element) | 83 个文件 | 77 种金属和 6 种类金属，未入选的元素保留表头 |
| [实验审计](experiment_audit.csv) | 78,392 | 包含各实验的原文、条件、介质筛选结果和解析情况 |
| [未入选常数](excluded_or_review_constants.csv) | 81,525 | 已解析但被排除或需要复核的数值，含排除原因 |
| [逐文件统计](coverage.csv) | 86 | 每个 PDF 的页数、物种、实验数、入选数和已知限制 |

**覆盖范围。** 77 个金属报告共 77,562 条实验。Tc 的金属形态标注不足，Re 没有同时满足条件和常数定义的条目，No 的配位数据缺乏明确介质依据。三者均保留在审计表。其余报告包括 725 条类金属实验及 105 条非金属实验（Cl、Br、Se）。元素分组是本项目的数据组织方式，Po 归入金属。网站声明 Cu(II)、Ni、Zn 分别只导出 4,999 / 10,906、4,999 / 6,750、4,999 / 6,107 条实验。缺失部分无法从这些 PDF 恢复。

## 筛选及解释

1. 沿用[原 Yb³⁺ / Lu³⁺ 版本](../README.md)的水相、名义离子强度和二元形成常数筛选思路。识别 PDF 的 Lg K values 栏及其缩进续行。备注中的其他温度、其他配体或外推条件不会自动生成新记录。不同文献、温度、介质和价态不合并。
2. 采用 Conc 栏的单一数值，范围为 0 至 1（含边界）。认可 NaClO4、NaCl、NaNO3、KCl、KNO3 介质，none 且 0 按水相极限解释。oth/un、R4N.X 要求备注中有明确的 1∶1 背景电解质，具体见脚本的 SALT 表达式。排除明确非水相与有机混合相。浓度不明、介质不明、疑似有机溶剂或重水等记录转待核查。萃取法本身不构成排除理由。
3. ionic_strength 为报告中的名义强度或背景盐浓度，未重新计算全部溶质的贡献。原文单位与依据见 source_concentration、ionic_strength_unit、aqueous_evidence 和 experiment_notes。未将 mol/kg 换算成 mol/L。0 可表示外推值。
4. 保留逐级 Kn、累积 Bn 和可识别的显式形成反应，包括与质子耦合及多核物种有关的常数。K1 指 M + L ⇌ ML，Bn 指 M + nL ⇌ MLn。K1 子表中仍可能有条件常数，请按 constant_basis、配体定义及实验条件进一步筛选。排除电子转移、溶度积、三元常数、单独质子化、星号常数、不等号、存疑数值、同一实验内重复标签和定义不清的条目。
5. 审计表 status 表示实验层面的筛选结果。include 的实验仍可能没有通过常数层面筛选的记录。共解析 143,797 个候选数值。2,575 条实验没有解析出数值，2,646 条实验留有未完全解析的片段，两者可重叠。可按 parsed_constants、selected_constants、unparsed_fragments 定位，再查 raw_table、table_pages 和原 PDF。未解析的片段不会被计作已提取的常数。
6. 原有 1,197 行 Yb³⁺ / Lu³⁺ 数据及结构计算关联保持原样。新版支持省略前导零的浓度及更多明确指明的 1∶1 电解质，同时加强了溶剂和数值限定符检查。新版 Yb、Lu 分表分别有 690、544 条。两版含相同实验，请勿直接拼接。

## 如何追溯数据

- 使用 **source_pdf + section + experiment_no** 定位实验。审计表及未入选常数表将 source_pdf 写作 pdf。Cu 和 Co 各含三段从 1 重新编号的列表。加上 constant_no 可定位本次解析中具体的候选常数。
- pdf_page、experiment_page、ligand_page 分别指常数、实验行、配体标题所在的 PDF 物理页，从 1 开始。database_record_id、ligand_database_id、reference_code 对应数据库记录号、配体编号和文献索引。例：[Cu 报告第 2 页](../../origin_pdf/Cu.pdf#page=2)第 1 段实验 12 同时给出 K1、B2、B3 和 B4。
- source_metal 保留原始标记。metal_ion 将重复加号写作电荷，例如 Fe+++ → Fe3+、UO2++ → UO2(2+)、VO++ → VO(2+)。罗马数字仍表示氧化态。Ta(V) 和 OsO4(OH)2 来自原文明确备注。不能把物种标记一律解释为裸离子。
- chemical_formula、source_cas 指原文登记的配体母体。cas 仅在校验位正确时填写。protonation_state 相对于原文 L 定义，累积显式配合物的 proton_count_basis 为整个配合物计数。其余字段参见[字段说明](../README.md#关键字段)。

## 复现与核对

在仓库根目录使用 Python 3.10 或更新版本及 Poppler 的 pdftotext，依次运行以下命令。仓库已有原件时可离线完成。

```bash
python3 scripts/extract_sc.py
python3 scripts/validate_sc.py
```

[提取统计](summary.json)按物种、常数类型及排除原因汇总。[自动校验](validation.json)核对 SHA-256、各段连续实验编号、实验行、配体标题、常数原文及页码、数值、非空 CAS 校验位、主表唯一键与各拆分表。原数据库为未经逐条评价的汇编，文本对应检查无法确认文献可靠性或所有化学定义。用于建模前请复核目标体系。
