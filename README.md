# MicroBiome-Builder (uberty)

将 **CarveMe**（蛋白 FASTA → 基因组尺度代谢模型 GEMs，SBML/XML）与 **SMETANA**（群落代谢互作分析，MIP/MRO）串联起来的桌面端自动化分析工具。

## 一、项目目录结构

```text
MicroBiome-Builder(uberty)/
├── main.py                  # GUI 入口：CustomTkinter 界面 + 后台线程调度
├── core.py                  # 核心流水线：CarveMe / 组合生成 / SMETANA / 多进程 / 导出
├── requirements.txt         # Python 依赖清单
├── README.md                # 本文件：环境配置与使用说明
├── start.bat                # 免安装包的双击启动脚本
├── build_package.py         # 一键生成"解压即用"文件夹包
├── tools/
│   └── diamond/
│       └── diamond.exe      # 随包携带的 DIAMOND 可执行文件
└── workspace/               # 运行时自动生成，无需手动创建
    ├── fasta/               # 输入 FASTA 的归档目录（预留）
    ├── models/              # CarveMe 生成的 .xml 模型
    ├── smetana_runs/        # 每个组合的原始 TSV 与 stdout/stderr 日志
    ├── results/
    │   ├── ranking.csv      # 按 MIP 降序排列的完整结果
    │   └── failed_combinations.csv  # 失败组合清单
    └── logs/
        └── pipeline.log     # 全流程日志（含所有被跳过项的原因）
```

模块职责：`main.py` 只负责界面与线程通信；`core.py` 只负责计算，不依赖任何 GUI 组件。二者通过 `queue.Queue` 传递进度与结果，因此不阻塞界面。

## 二、环境配置指南

### 2.1 创建 Python 环境

需要 Python 3.9+（推荐 3.10/3.11，与 conda 的 bioconda 包兼容性较好）。

```bash
conda create -n microbiome-builder python=3.10 -y
conda activate microbiome-builder
pip install -r requirements.txt
```

### 2.2 安装 DIAMOND（CarveMe 的序列比对依赖）

**Windows 用户请直接看下面的「手动安装」**：bioconda 官方只支持 Linux 和 macOS，diamond 在 bioconda 上没有 `win-64` 构建包，因此在 Windows 上执行 `conda install -c bioconda diamond -y` 必然报 `PackagesNotFoundError`。

Linux / macOS 用户：

```bash
conda install -c bioconda diamond -y
diamond --version
```

Windows 手动安装（推荐）：

1. 从 `https://github.com/bbuchfink/diamond/releases` 下载 Windows 版 zip，解压到例如 `D:\tools\diamond`，确认目录里有 `diamond.exe`。
2. 临时生效：`$env:Path = "D:\tools\diamond;$env:Path"`，然后 `diamond --version` 验证。
3. 本项目已把 `diamond.exe` 放在 `tools/diamond`，程序固定从这里读取，界面上不再需要配置目录。

- CarveMe 新版默认会调用 PATH 中的 `diamond`，无需额外参数。
- 如果确实想在 Windows 上用 bioconda 生态，只能走 WSL2 + Linux conda 环境，对本项目而言没有必要。

### 2.3 求解器：固定使用 SCIP

CarveMe 重建模型和 SMETANA 计算都依赖 MILP 求解器。**本项目已固定使用开源免费的 SCIP**，GUI 中不再提供求解器选择，也不需要任何许可证。

```bash
conda install -c conda-forge pyscipopt -y
```

- SCIP 完全免费、可随免安装包一起分发，这是选择它的主要原因。
- 缺点是速度较慢，单个模型可能需要十几分钟。
- 如果想换成 CPLEX / Gurobi 以获得更快速度，需要各自的学术许可证，并且许可证**不能随包分发**，最终用户须自行申请。这类商业求解器不在当前 GUI 的支持范围内。

### 2.4 验证安装

```bash
carve --help
smetana --help
diamond --version
python -c "import pyscipopt; print('SCIP OK')"
```

### 2.5 常见问题

- **SMETANA 报模型格式错误**：在 GUI 的「SBML flavor」中尝试 `fbc2`（CarveMe 默认）或 `cobra`；若使用过 CarveMe 的 `--cobra` 参数，可尝试 `ucsd`。
- **某个菌株建模失败**：程序会跳过它并写入 `workspace/logs/pipeline.log` 与 `failed_combinations.csv`。FASTA 必须是**按基因分割的蛋白序列**，未注释的原始基因组不支持。
- **组合数量爆炸**：C(N,K) 增长很快（例如 N=20, K=10 为 184756 组）。建议先用小规模数据验证，再逐步增加；可通过「进程数」限制并行度。
- **GUI 无响应**：所有计算都在后台线程 + 子进程中执行，若长时间不动请查看日志目录确认当前卡在哪个组合。

## 三、使用流程

1. 启动：`python main.py`
2. 点击「添加 FASTA」，选择 N 个菌株的蛋白 FASTA 文件（`.faa` / `.fasta` / `.fa`）。
3. 设置 K（每个群落的菌株数）、展示数量 X、进程数（0 = 自动）。求解器固定为 SCIP，无需选择。
4. 点击「开始分析」，观察进度条与日志。
5. 完成后表格按 MIP 从高到低显示前 X 个组合；点击「导出 CSV」保存结果。

核心命令对应关系：

```bash
# CarveMe：蛋白 FASTA -> SBML 模型
carve strain.faa -o strain.xml --solver scip

# SMETANA：全局模式计算 MIP/MRO，输出 <prefix>_global.tsv
smetana -g -o combo_00001 strain1.xml strain2.xml --solver scip
```

`_global.tsv` 中 `community=all` 行的 `mip` 列即群落 MIP 分数；程序会自动解析该列，并按 MIP 降序排名。

## 四、命令行调用核心类（可选）

```python
from core import Pipeline

pipeline = Pipeline(work_dir="workspace")  # 默认求解器为 scip
ranking = pipeline.run_pipeline(["s1.faa", "s2.faa", "s3.faa"], k=2)
print(ranking.head(10))
pipeline.export_csv(ranking, "results.csv")
```

## 五、生成免安装文件夹包（解压即用）

目标产物是一个文件夹：里面自带 Python 解释器、所有依赖、diamond.exe 和启动脚本。最终用户**不需要安装 Python**，解压后双击 `start.bat` 即可打开 GUI。

### 5.1 在开发机上打包

```powershell
pip install conda-pack
cd "D:\project\pycharm\MicroBiome-Builder(uberty)"
python build_package.py
```

`build_package.py` 使用 conda-pack 的 Python API，不要求 base 环境可写。

脚本会依次完成：

1. `conda pack -n microbiome-builder` 导出整个环境；
2. 解压到 `dist/MicroBiome-Builder/`；
3. 执行 `conda-unpack.bat` 修复环境内的绝对路径（conda-pack 必需步骤）；
4. 复制 `main.py`、`core.py`、`tools/diamond/diamond.exe`、`start.bat` 等文件；
5. 生成 `dist/MicroBiome-Builder-package.zip`。

### 5.2 最终用户如何使用

1. 把 `MicroBiome-Builder-package.zip` 发给对方。
2. 对方解压到一个**不含空格和中文的路径**（例如 `D:\MicroBiome-Builder`）。
3. 双击文件夹里的 `start.bat`，GUI 启动。

DIAMOND 目录、工作目录、外部命令和求解器全部固定在程序目录下，界面上无需配置。求解器固定为 SCIP，不需要许可证。

### 5.3 限制

- 只能在**与打包机相同的操作系统和位数**上运行（Windows 64 位包不能给 Mac/Linux 用），其他平台需要各自打包。
- 解压后体积约 1~3 GB，属于正常现象。
- CPLEX / Gurobi 的许可证依法不能随包分发，因此本包只提供 SCIP。
- 如果 `start.bat` 闪退，请在 PowerShell 中进入该文件夹执行 `.\python.exe main.py` 查看具体报错。
