# Lu³⁺ 水合配合物本地交接

云端计算已于 2026-12-03 按要求停止。378 个模型中，307 个已完成，4 个中断，38 个尚未开始，29 个失败。307 个完成模型共保留 6,780 个通过筛选的构象，按模型与第一层水数分别选得 313 个最低能 XYZ。不同组成的总能量应分组比较。

## 在本地查看结果

解压仓库 ZIP 或克隆仓库后，打开本目录的 lowest_structures.csv。每行给出配体名称、模型编号、直接配位水数、能量（Eh）和相对此目录的 XYZ 路径。XYZ 可直接用 Avogadro 等软件打开。

- job_status.csv 记录停算时的模型状态。complete 为完成，interrupted 为中断，seed_ready 为待算，failed 为失败。
- coverage.csv 按实验将 Lu³⁺ 配体、logK 和实验编号映射到模型。完整实验条件、配体化学式及 PDF 页码见 ../datasets/lu3_aqueous_I_le_1.csv，原文见 ../origin_pdf/Lu.pdf。
- jobs/模型编号/seed.xyz 和 model.json 分别保存起始结构、电荷与原子索引。完成模型的 ranking.csv、summary.json 和 lowest_nwater_*.xyz 分别保存逐帧优化结果、能量汇总与最低能坐标。crest_conformers.xyz 是 CREST 输出的构象集合，最终删水重优化坐标见 lowest_nwater_*.xyz。
- failure.txt 和可用的 crest.log 保存失败信息。中断任务的临时动力学轨迹未归档，本地可按模型重新运行。

## 可选的本地续算

仅查看数据和结构时，解压即可。续算使用 Linux 或 WSL，需 Python 3、NumPy、CREST 3.0.2 和 xTB 6.7.1。将 crest 和 xtb 放入 PATH，或设置 CREST_BIN、XTB_BIN 为对应可执行文件的绝对路径。已有起始结构可直接使用。重新生成起始结构另需 SciPy 和 RDKit。

在 lu_complexes 目录执行以下命令，可根据交接表续算 4 个中断模型和 38 个待算模型。--workers 可按本地资源调整。先保存原始交接表，再刷新运行状态。

```bash
cp job_status.csv cloud_stop_status.csv
python - <<'PY'
import csv, subprocess, sys
with open('cloud_stop_status.csv', newline='') as f:
    jobs = [r['job'] for r in csv.DictReader(f) if r['status'] in ('interrupted', 'seed_ready')]
if jobs:
    subprocess.run([sys.executable, 'run.py', '--workers', '4', *jobs], check=True)
PY
python status.py
```

脚本将单模型错误记录到任务目录，因此请在运行后查看 job_status.csv 与 failure.txt 判断是否成功。计算设置、配位水判据和假设见本目录 README.md。
