# MicroBiome-Builder (uberty)

将 **CarveMe**（蛋白 FASTA → 基因组尺度代谢模型 GEMs，SBML/XML）与 **SMETANA**（群落代谢互作分析，MIP/MRO）串联起来的桌面端自动化分析工具。

## 一、项目目录结构

```text
MicroBiome-Builder(uberty)/
├── main.py                  # GUI 入口：CustomTkinter 界面 + 后台线程调度
├── core.py                  # 核心流水线：CarveMe / 组合生成 / SMETANA / 多进程 / 导出
├── requirements.txt         # Python 依赖清单
├── README.md                # 本文件：环境配置与使用说明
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

```bash
conda install -c bioconda diamond -y
diamond --version
```

- Windows 下如果没有 conda，可从 DIAMOND 的 GitHub Releases 下载 `diamond.exe`，把所在目录加入 `PATH`；也可以在 GUI 的「DIAMOND目录」输入框中直接填写该目录，程序会把它前置到子进程 `PATH`。
- CarveMe 新版默认会调用 PATH 中的 `diamond`，无需额外参数。

### 2.3 安装优化求解器（关键步骤）

CarveMe 重建模型和 SMETANA 计算都依赖 MILP 求解器，三选一：

| 方案 | 安装方式 | 说明 |
|---|---|---|
| IBM CPLEX（推荐，最快） | 获取学术许可证后 `pip install cplex` | GUI 中 CarveMe / SMETANA 求解器都填 `cplex` |
| Gurobi（推荐，最快） | `conda install -c gurobi gurobi -y` + `pip install gurobipy`，并配置 `gurobi.lic` | 两个求解器都填 `gurobi` |
| SCIP（开源免费，较慢） | `conda install -c conda-forge pyscipopt -y` | CarveMe 填 `scip`（单次可能 10 分钟以上） |

注意：
- **SMETANA 官方 CLI 只声明支持 `cplex` / `gurobi`**（`--solver` 选项）。如果只能用 SCIP 跑 CarveMe，SMETANA 仍需 CPLEX 或 Gurobi 之一；部分新版本 `reframed` 可能已支持 `scip`，可在 SMETANA 求解器中输入 `scip` 自行验证。
- CPLEX / Gurobi 的 demo 版许可证不可用，必须是完整版学术授权。
- CarveMe 与 SMETANA 的求解器在 GUI 中是**分开配置**的，请按各自可用性填写。

### 2.4 验证安装

```bash
carve --help
smetana --help
diamond --version
python -c "import cplex; print('cplex OK')"       # 或 gurobipy / pyscipopt
```

### 2.5 常见问题

- **SMETANA 报模型格式错误**：在 GUI 的「SBML flavor」中尝试 `fbc2`（CarveMe 默认）或 `cobra`；若使用过 CarveMe 的 `--cobra` 参数，可尝试 `ucsd`。
- **某个菌株建模失败**：程序会跳过它并写入 `workspace/logs/pipeline.log` 与 `failed_combinations.csv`。FASTA 必须是**按基因分割的蛋白序列**，未注释的原始基因组不支持。
- **组合数量爆炸**：C(N,K) 增长很快（例如 N=20, K=10 为 184756 组）。建议先用小规模数据验证，再逐步增加；可通过「进程数」限制并行度。
- **GUI 无响应**：所有计算都在后台线程 + 子进程中执行，若长时间不动请查看日志目录确认当前卡在哪个组合。

## 三、使用流程

1. 启动：`python main.py`
2. 点击「添加 FASTA」，选择 N 个菌株的蛋白 FASTA 文件（`.faa` / `.fasta` / `.fa`）。
3. 设置 K（每个群落的菌株数）、展示数量 X、进程数（0 = 自动）和求解器。
4. 点击「开始分析」，观察进度条与日志。
5. 完成后表格按 MIP 从高到低显示前 X 个组合；点击「导出 CSV」保存结果。

核心命令对应关系：

```bash
# CarveMe：蛋白 FASTA -> SBML 模型
carve strain.faa -o strain.xml --solver cplex

# SMETANA：全局模式计算 MIP/MRO，输出 <prefix>_global.tsv
smetana -g -o combo_00001 strain1.xml strain2.xml --solver cplex
```

`_global.tsv` 中 `community=all` 行的 `mip` 列即群落 MIP 分数；程序会自动解析该列，并按 MIP 降序排名。

## 四、命令行调用核心类（可选）

```python
from core import Pipeline

pipeline = Pipeline(work_dir="workspace", carve_solver="cplex", smetana_solver="cplex")
ranking = pipeline.run_pipeline(["s1.faa", "s2.faa", "s3.faa"], k=2)
print(ranking.head(10))
pipeline.export_csv(ranking, "results.csv")
```
