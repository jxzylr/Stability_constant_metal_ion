# 在本地使用和继续维护金属稳定常数数据库

## 直接查询

只需查询时，下载 [V2 离线查询页](StabilityAtlas_v2/atlas.html)，保存为 HTML 后用新版 Chrome、Edge 或 Firefox 打开。数据嵌在页面里，查询和导出均在本机进行。若浏览器显示源代码，先下载文件再打开。无需配置 Python、数据库服务或 Git LFS。

## 本地继续维护

推荐用 Git 克隆以保留版本历史。在准备存放项目的目录运行以下命令。已有同名目录时，请选择一个空的父目录，以免和原工作混在一起。

```bash
git clone https://github.com/jxzylr/Stability_constant_metal_ion.git
cd Stability_constant_metal_ion
```

已经有本地克隆时，先用 `git status` 确认分支及未提交的工作。主分支干净且没有本地分叉时可用 `git pull --ff-only origin main` 更新。也可以在 GitHub 的 Code 菜单选择 Download ZIP，解压后进入含 README.md 的目录。ZIP 适合离线使用，不带 Git 历史。

## 恢复数据库

在仓库根目录运行恢复脚本。脚本用 Python 3.9 及以上版本的标准库，无需安装其他包。建议为整个项目预留至少 2 GB 空间。

**Windows PowerShell**

```powershell
py -3 scripts/restore_atlas.py
```

**macOS 或 Linux**

```bash
python3 scripts/restore_atlas.py
```

脚本依次对照各目录的 SHA-256 清单，恢复数据库并检查 SQLite 完整性、外键及表行数。看到 `PASS` 即可使用。只检查时添加 `--check-only`。脚本不会覆盖已有数据库。旧文件校验不符时，先另存本地工作，再在新目录恢复。也可直接双击解压 V2 目录下的 `stability.sqlite.zip`，把其中的 `stability.sqlite` 放在该目录下。

| 入口 | 用途 |
|---|---|
| [V2 离线页面](StabilityAtlas_v2/atlas.html) | 按配体、金属、双金属对照或游离配体质子化查询 |
| [V2 说明](StabilityAtlas_v2/README.md) · [SQLite 压缩包](StabilityAtlas_v2/stability.sqlite.zip) | 主库，解压为 `StabilityAtlas_v2/stability.sqlite` |
| [19 表](StabilityAtlas_v2/19_all_values_by_identity.csv) | 统一编号后的 135,171 行，保留先前的温度、单位、来源和原始编号 |
| [20 表](StabilityAtlas_v2/20_review_by_identity.csv) | 待核对的配体对，按优先级排序 |
| [V1 基线](StabilityAtlas/README.md) · [JESS 提取结果](JESS/results/README.md) | 复核旧配体编号和三库原始对应关系 |
| [SC 数据](datasets/sc_database/) · [NIST 数据](datasets/nist46/) | 上游筛选表及来源 |
| [Lu 配合物](lu_complexes/LOCAL_HANDOFF.md) | 结构计算项目的独立交接说明 |

## 继续研究时的注意事项

V2 主库的 Ligands、Constants、Evidence 和 Protonation 应分别有 6,736、133,496、151,627 和 23,847 行。1,670 个新增归组值含单位未完全明确的来源，后续清洗实验条件建议读取 AllValuesByIdentity 或 19 表。Evidence.source_uid 可回查 Raw_SC、Raw_NIST、Raw_JESS。可在 DB Browser for SQLite 等工具中打开主库。

将自己的改动保存在 `local-build/` 下的副本中，正式快照可用于校验和回退。离线 HTML 是快照，编辑 SQLite 后如需同步页面，可在副本目录中保留 scripts 子目录及同级 stability.sqlite，运行该副本的 scripts/web.py。恢复后的数据库、临时输出和 JESS 原始镜像包均已加入 Git 忽略规则。

JESS 的 262 份原始 PDF 来自[固定版本的公开镜像](https://github.com/YohannLeGuennec-UnivLorraine/logK25/tree/11c1164e9a23d7a29c88c5c553bdf5c9973e066a/External%20databases/JESS)。仓库提供提取结果、脚本、哈希清单及许可说明。只有从 PDF 重新提取才需另备原始资料，放在 `JESS/JESS-v8.9-mirror.zip`，并遵守[许可及免责声明](JESS/results/03-Licence%20copyright%20and%20disclaimer.pdf)。日常查询、数据分析和 V2 恢复均不依赖该包。
