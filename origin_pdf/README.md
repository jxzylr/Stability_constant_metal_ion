# SC-Database 原始查询报告

[Equilibrium data 的 SC-Database 页面](https://equilibriumdata.github.io/sc-database.html)收录了 L. Pettit / Academic Software 的 SC-Database 查询结果。该库源于 IUPAC 支持的稳定常数汇编，未经逐条评价。这里按[页面源码快照](https://github.com/equilibriumdata/equilibriumdata.github.io/blob/903530f2a347717d0d783d21086830f5f1da9043/sc-database.md)保存全部 86 份原始报告，未改动 PDF 内容。[来源清单](sources.csv)记录网页链接、固定版本链接、字节数和 SHA-256。原始资料的权利归相应权利人，本仓库不另行授予许可。

网页还列有类金属和非金属，不能将 86 个元素理解为 86 种金属离子。一个文件可包含多种价态或多个独立编号的实验列表。

网站明确指出单次导出上限为 4,999 条。Cu(II)、Ni、Zn 各仅导出 4,999 条，数据库中对应总数分别为 10,906、6,750、6,107。Cu 文件另含 Cu(I) 和 Cu(III)。本站所列 PDF 无法覆盖上述未导出的实验。

在仓库根目录运行 `python3 scripts/sc_sources.py` 可从固定版本下载和比对文件。也可在命令后附加该版本上游仓库的本地目录。发现同名文件内容不同会停止，避免覆盖原件。
