# 金属配位常数与游离配体质子化

数据快照，2026-12-14。SC、NIST、JESS 三库合并结果按配体组织，保留金属查询与双金属对照。本次未计算分子结构，也未自动推断新的配体同一性。

首次使用可直接打开同目录的 `atlas.html`。SQLite 文件请先按[本地迁移说明](../LOCAL_MIGRATION.md)恢复。

## 开始查询

下载 [atlas.html](atlas.html) 后在支持 DecompressionStream 的新版 Chrome、Edge 或 Firefox 打开，无须联网。浏览器禁用本地 HTML 时，可直接查看 CSV 或用 SQLite 查询。页面含金属配位数据和游离配体质子化数据，点击表格行查看反应及出处。筛选结果可导出为 CSV。名称、别名、编号、分子式及已知 CAS 均支持文本检索。输入 EDTA 会同时找到名称包含 EDTA 的衍生物，选择 SC:120 可限定为 EDTA。

- **按配体**默认显示 EDTA 在 88 种金属物种中的 1,328 条记录。选择全部配体即可检索整表。
- **按金属**默认显示 Cu²⁺。可用具体标签筛选 K2、B2 或 K(M+HL) 等。
- **双金属对照**默认显示 Lu³⁺ 和 Yb³⁺。可换任意两种物种，逐条查看 Δ = log K(A) − log K(B)。建议再选定标签和介质。变更配体或金属时，类别、标签和介质选项会按可用数据刷新。
- **游离配体质子化**按反应前后结合的 H 数列出游离配体的质子化数据，与金属配位表单独计数。

## 数据入口

| 文件 | 用途 |
|---|---|
| [01_ligands.csv](01_ligands.csv) | 7,168 个配体编号的目录，含物种列表、常数数量、别名、CAS 与关联依据 |
| [02_by_ligand.csv](02_by_ligand.csv) | 135,171 行，按配体、金属、常数标签、温度、离子强度排列 |
| [03_metals.csv](03_metals.csv) · [04_by_metal.csv](04_by_metal.csv) | 77 种元素、179 个物种标记的目录与同一批记录的金属优先排列 |
| [05_pairs.csv](05_pairs.csv) | 37,292 个配体和金属组合的记录数、标签清单 |
| [06_protonation.csv](06_protonation.csv) | 1,626 个配体编号的 23,847 条 JESS 正向质子化反应数据 |
| [07_sources.csv](07_sources.csv) · [08_references.csv](08_references.csv) | 151,627 个原始入选编号、来源反应定义、文献代码或引文 |
| [09_NIST_pair_refs.csv](09_NIST_pair_refs.csv) | NIST 原始配体与金属编号对应的文献，保留 source_not_used |
| [10_families.csv](10_families.csv) | 按反应类别统计。eligible 表示条件满足候选匹配要求，未必找到另一种金属 |
| [11_comparison_index.csv](11_comparison_index.csv) | 7,212 对金属物种，780,742 组候选对照，其中 250,052 组涉及 K₁ 之外的反应。每对金属只统计一个方向 |
| [Lu/Yb](Lu3+_Yb3+.csv) · [Cu/Ni](Cu2+_Ni2+.csv) · [Ni/Zn](Ni2+_Zn2+.csv) | 预导出的三组详细对照，分别为 990、7,950、6,963 行 |
| [stability.sqlite.zip](stability.sqlite.zip) | 核心数据库，附源表完整字段、映射表、可查询视图 |
| [validation.json](validation.json) · [inputs.json](inputs.json) | 校验结果、输入文件 SHA-256 |

两张主表内容重叠，不应合计。文件为 UTF-8 BOM，按文本导入编号、温度范围、反应式、CAS 和带符号的化学式。空白表示来源未提供或未确认。常数按十进对数记录，reported_logk 保留原精度。合并值的首条来源决定代表字段，原始行可通过 source_uids 的竖线分隔编号或 Evidence 表查回。

## 反应和编号

1. 已有三库合并结果全部保留。K1 对应 M + L ⇌ ML。K2 等逐级常数使用上一级配合物作反应物，B2 等累积常数使用游离 M 和 L。B2 与 K2 不合并。含氢配合物、负氢计量、多核、质子化配体加成、伴随质子转移和条件常数均保持原始标签及定义。B(MHL)、K(M+HL)、B(M(HL)2) 分别涉及不同反应物。类别用于导航，实际解释需查看 Evidence.definition 与源表。
2. SC 的 Ca²⁺ 与酪蛋白实验 2617（配体 SC:3527）有 9 条 K11–K19。原备注要求核对文献，现标为定义待核，保留数值并排除自动比较。氧化态、带电物种和含氧物种沿用原标记，避免将不同形式强行合并。charge 仅在符号可直接解析时提供。
3. ligand_id 复用三库对应表，依次优先采用 SC、NIST、JESS 编号。867 个 JESS 配体已与原两库关联，另 908 个保留独立编号。编号数可能高于实际独立结构数。formula 是主来源标记，SC 的登记号可能属于母体。JESS 的 binding_formula、binding_cas 对应配位形式，parent_formula、parent_cas 对应中性母体。查阅原始字段时使用 Raw_SC、Raw_NIST、Raw_JESS、JESS_Species、NIST_Links 和 JESS_Links。
4. 质子化表从 JESS 的全部 lgK 审计表另行筛选。仅接受已登记配体符号，反应需显式满足 HₐL + (b−a)H⁺ ⇌ HᵦL 且 b 大于 a。已核对原始行、页码、电荷和原子守恒。逐级结合一个 H⁺ 的记录 21,774 条，从游离 L 一次结合两个及以上 H⁺ 的累积记录 2,027 条，还有 46 条从已质子化形态起始的多步反应。沿用 JESS 水相、I ≤ 1、W > 0、介质和备注筛选规则。未将累积常数转换为逐级值，也未将质子化序号直接当作 pKa 序号。212 条未给文献编号，另 101 条涉及 9 个尚无可关联引文的编号，均保留原文和物理页。JESS 无引用数据可能由编库过程估算，W 为原库权重，低权重需复核。
5. SC 保留参考码及 PDF 页码。JESS 按 ref_id 关联原库引文。NIST 的文献按组合列出，可用 Evidence 中的 source_ligand 和 source_metal 对应 NIST_Citations 的 ligand_id 和 metal_id，不能据此给某个数值指定唯一文献。

## 双金属对照的边界

只匹配配体编号、完整通用常数标签、单值温度、离子强度、电解质和单位类别相符的两条记录。非零离子强度下需明确电解质。I = 0 时，空介质、none 和无限稀释可相互匹配。mol/kg 与其余分开，来源未注明单位时按原合并规则暂与非 mol/kg 组对照，标为单位待核。单位明确标记针对合并行的代表值。保留多种测定的所有组合，不取均值。专用反应式、条件常数、定义待核、温度范围、无法配对的介质留在主表。未逐项匹配压力、pH、活度模型、方法或文献。配体和反应定义仍需复核。

Lu³⁺ 和 Yb³⁺ 在 271 个配体编号下有 990 组候选，其中 590 组为 K₁、400 组为其他标签。365 组双方代表行的单位明确。组合数受重复测定影响，不能当作独立实验数。差值表示指定反应的 log K 差，不能直接当作实际分离因子。

## SQLite 查询

Comparison 视图允许指定 A 与 B 的方向。对全部金属对计数时限制 metal_A < metal_B，防止正反重复。示例查询如下。

```sql
SELECT * FROM ByLigand WHERE ligand_id='SC:120' AND constant_label='B2';
SELECT * FROM ByMetal WHERE metal_id='Lu3+' ORDER BY ligand_id,constant_label;
SELECT * FROM Comparison
 WHERE metal_A='Lu3+' AND metal_B='Yb3+' AND constant_label!='K1'
 ORDER BY ligand_id,constant_label;
SELECT e.*,b.citation FROM Evidence e LEFT JOIN Bibliography b USING(ref_key)
 WHERE e.uid=(SELECT uid FROM Evidence WHERE source_uid='JESS:170:15');
SELECT * FROM Protonation WHERE ligand_id='SC:120' ORDER BY h_after,h_before;
```

## 来源及复现

[SC-Database](https://equilibriumdata.github.io/sc-database.html) 以及 Donald R. Burgess (2004), [NIST SRD 46 v8.0](https://doi.org/10.18434/M32154)，经 [Naoyuki Hatada 的 SQLite 转换](https://github.com/n-hatada/stability-constant-explorer/tree/5188495b1eae8331291e33dd5ec2c2010f8c1b59)。使用 [项目原数据版本 2e95a13](https://github.com/jxzylr/Stability_constant_metal_ion/tree/2e95a134c6c6cf0b9dc950067d8023bb9e4ca187)。SC 的 Cu(II)、Ni、Zn 导出受限，三库未必穷尽已发表数据。

JESS Thermodynamic Database v8.9，Josep Bonet, Montserrat Filella, Peter M May, Ruth F May and Kevin Murray，under the auspices of Murdoch University and the University of Geneva。[DOI](https://doi.org/10.5281/zenodo.7700024) · [本次所用公开镜像](https://github.com/YohannLeGuennec-UnivLorraine/logK25/tree/11c1164e9a23d7a29c88c5c553bdf5c9973e066a/External%20databases/JESS)。JESS 权利保留，使用须适当署名，分发原文件须附完整免责声明。内容按原样提供，风险由使用者自行承担。见随包 [Fairwater Enterprises Pty Ltd 许可原件](03-Licence%20copyright%20and%20disclaimer.pdf)。

本地恢复参见[迁移说明](../LOCAL_MIGRATION.md)。复现使用 Python 3.12 标准库。从仓库根目录开始执行，使用全新的 local-build/v1 目录。build.py 会调用 finish.py，已有同名数据库时自动停止。proton_refs.csv 是随附引文索引，可用 proton_check.py 从 JESS 的 read_jess.py 产生的解析缓存重新验证并生成。

```bash
repo="$PWD"
jess="$repo/JESS/results"
mkdir -p local-build/v1
cp -R StabilityAtlas/scripts local-build/v1/
cd local-build/v1
python3 -B scripts/build.py "$repo" "$jess"
python3 -B scripts/web.py
python3 -B scripts/validate.py "$repo" "$jess"
# 可选，核查质子化来源时使用已生成的 parsed.json.gz 所在目录
python3 -B scripts/proton_check.py /tmp/jpd "$jess"
```
