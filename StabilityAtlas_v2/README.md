# 金属配位常数数据库 V2 · 配体身份与去重

数据快照，2026-12-14。保留 V1 原件及三库原始入选编号。未计算新结构，未改变水相及离子强度筛选范围。

首次使用可直接打开同目录的 `atlas.html`。SQLite 文件请先按[本地迁移说明](../LOCAL_MIGRATION.md)恢复。

## 按用途选择

- **查看配体**。用新版 Chrome、Edge 或 Firefox 打开 [atlas.html](atlas.html)。选择“仅看本轮归并的配体”，可查 348 组。输入 NIST:6342 或 JESS:EGTA-4，均可定位到 SC:349。选定后展开“查看本轮配体编号及归并依据”。点击数值可回查来源。可在“按金属”“双金属对照”和“游离配体质子化”页签切换。
- **后续整理实验条件**。优先使用 [19_all_values_by_identity.csv](19_all_values_by_identity.csv)。它将配体更新为新版编号，保留 V1 每一行、原编号、来源编号及旧单位，共 135,171 行。V1 已做过一次数值归组，回到各来源记录请用 SQLite 中的 Evidence 和 Raw_SC、Raw_NIST、Raw_JESS。
- **快速检索**。[配体目录](01_ligands.csv)、[配体主表](02_by_ligand.csv)、[金属目录](03_metals.csv)、[金属反查](04_by_metal.csv)和页面使用 133,496 行的名义条件归组版。主表和金属反查内容重叠。另有 [34,371 个配体与金属组合](05_pairs.csv) 和 [游离配体质子化](06_protonation.csv) 23,847 行。质子化独立计数，按结合前后氢计量数排列。
- **核对编号**。[旧编号到新编号](12_ligand_map.csv)覆盖 7,168 个旧编号。[原库编号表](15_source_ligands.csv)覆盖 8,635 个 SC、NIST、JESS 原始配体标识。所有表均使用 UTF-8 BOM，建议按文本导入编号、化学式及 CAS。
- **核对去重依据**。[归并汇总](13_merged_ligands.csv)、[接受的对应关系](17_accepted_links.csv)、[本轮归组的数值明细](16_collapsed_values.csv)。
- **继续复核**。从 [按新编号汇总的复核清单](20_review_by_identity.csv) 开始，查 [旧编号对详细依据](14_review_queue.csv) 及 [多个编号共用的 CAS](18_shared_CAS.csv)。队列包括有理由保持分开的异构体，不代表全部都是重复项。

## 归并依据和边界

1. 本轮在原三库关联基础上继续做身份统一。对齐母体原子计数、HₙL 定义和 JESS 物种电荷，分别保存母体和配位形式。对 8 个 SC 条目从原描述补回明确写出的基准标记，原始字段可查 V1_Ligands。JESS 缺少可核对母体时不推算身份。normalized_formula 只处理可解析的原子式，空白并不表示原始字段为空。
2. 核对完整名称、别名、标点、常用系统命名和已有 CAS 校验位。对位置、立体、简称有歧义的候选保留区分或另行核对。经核对的对应清单在 scripts/identity.py 内。仅有相同分子式、相同 CAS 或相同 log K 都不足以合并。名称归并仍是基于原库文本的判断，未验证全部异构体，未在线逐条查 CAS，也未重新裁定 V1 每一条旧对应。
3. 780 个旧编号归为 348 组，其中双编号 264 组、三编号 84 组。其余 6,388 个沿用原编号。优先选 SC、NIST、JESS 的现有标识，同一来源优先较小数字编号。配体主表中的 nist_id、jess_symbol 为代表字段，多个原始 ID 以 15 表为准。归并依据列若为同组证据链，可用 17 表按 canonical_a 查找同组其他直接证据。分组后 6,736 个编号仍可能包含未识别别名。
4. EGTA 的 SC、NIST、JESS 三个编号归为 SC:349，335 条旧记录对应 271 条检索值，覆盖 47 个金属物种。相反，SC:56 Gly-Ala 和 SC:972 Gly-beta-Ala 共用登记号但取代位置不同，保留分开。N,N 与 N,N′ 取代的 EDDA 也保持分开。CAS 校验位正确不能证明登记号归属正确。
5. 复核表按新版编号对汇总出 1,153 对。A 类 120 对涉及登记号共用、原有冲突或候选歧义，B 类 323 对具有共同名称线索，C 类 710 对仅由相同母体、配位基准和多个金属物种的重合数值提示。同类中优先显示涉及 Lu³⁺ / Yb³⁺ 的行数较多者。这一顺序用于安排核查，未据此给身份打分。14 表的 coincident_values 只表示金属、标签、温度、名义离子强度和数值的重合，未验证同一介质和文献。
6. 本轮只将原来分属不同配体编号且现已统一、金属、通用反应标签、数值温度、离子强度、介质、单位类别和 log K 数值一致的行归组。沿用 V1 名义条件口径，mol/kg 单列，来源不明确的单位暂归入其余组，I=0 时允许空值、none 与无限稀释对应。非零离子强度缺电解质、温度不定、条件常数或定义需核对的值均保留。3,345 条旧记录形成 1,670 个检索组，每组至少一条来源单位未完全注明。归组版减少 1,675 行，不代表确认了 1,675 次重复实验。组内不取平均，显示首条原值，并保留全部来源。
7. [常数分类](10_families.csv)涵盖逐级、累积、多核、含氢配合物、质子耦合等。K2 与 B2 不可互换。双金属视图按相同名义条件和通用标签逐条配对，差值为 A 减 B，不能直接当作分离因子。[对照目录](11_comparison_index.csv) 每对金属只计一个方向。[Lu/Yb](Lu3+_Yb3+.csv) 有 250 个配体编号、996 组对照，其中 404 组为非 K₁。另附 [Cu/Ni](Cu2+_Ni2+.csv) 和 [Ni/Zn](Ni2+_Zn2+.csv)。

## 来源与复现

[数据库压缩包](stability.sqlite.zip)中 V1_Constants、V1_Ligands 为原版快照。AllValuesByIdentity 对应 19 表，Constants 为新版归组表，ValueMap 将旧 uid 映射到归组 uid。NIST_Links、JESS_Links 原样保存旧版判断，最新映射以 SourceLigandMap 为准。[来源记录](07_sources.csv)用 source_uid 关联原始行。[参考文献](08_references.csv)包括 SC 代码和可关联的 JESS 引文。[NIST 文献](09_NIST_pair_refs.csv)仅适用于配体与金属组合，保留 source_not_used 标记。JESS 权重和引文缺失情况沿用原始数据。

来源为 [SC-Database](https://equilibriumdata.github.io/sc-database.html)、Donald R. Burgess (2004) [NIST SRD 46 v8.0](https://doi.org/10.18434/M32154) 及其 [SQLite 转换版](https://github.com/n-hatada/stability-constant-explorer/tree/5188495b1eae8331291e33dd5ec2c2010f8c1b59)，以及 [JESS Thermodynamic Database v8.9](https://doi.org/10.5281/zenodo.7700024)，Josep Bonet, Montserrat Filella, Peter M May, Ruth F May and Kevin Murray，under the auspices of Murdoch University and the University of Geneva。JESS 使用[公开镜像](https://github.com/YohannLeGuennec-UnivLorraine/logK25/tree/11c1164e9a23d7a29c88c5c553bdf5c9973e066a/External%20databases/JESS)，JESS 权利保留，须适当署名，传播原文件须附完整免责声明。资料按原样提供，使用风险自负。详见随附许可原件。

[校验结果](validation.json)包含 V1 的 SHA-256。本地恢复参见[迁移说明](../LOCAL_MIGRATION.md)。复现使用 Python 3.12 标准库。复现时先恢复 V1 数据库，在仓库根目录执行以下命令，使用全新的 local-build/v2 目录。原始输入以只读模式打开，已有同名数据库时脚本会停止。

```bash
mkdir -p local-build/v2
cp -R StabilityAtlas_v2/scripts local-build/v2/
cd local-build/v2
python3 -B scripts/upgrade.py ../../StabilityAtlas/stability.sqlite
python3 -B scripts/web.py
python3 -B scripts/check.py
python3 -B scripts/review.py
```
