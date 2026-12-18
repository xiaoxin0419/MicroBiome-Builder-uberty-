# -*- coding: utf-8 -*-
"""
core.py —— MicroBiome-Builder(uberty) 的核心分析流水线

职责：
    1. 调用 CarveMe，把每个菌株的蛋白 FASTA 重构为 SBML(.xml) 代谢模型；
    2. 用 itertools.combinations 生成 C(N, K) 个群落组合；
    3. 调用 SMETANA 全局模式(-g)计算每个群落的 MIP / MRO；
    4. 用 ProcessPoolExecutor 多进程并行执行 SMETANA，加速计算；
    5. 任何单个 FASTA 或单个组合失败都只记录日志并跳过，不让程序崩溃。

关键实现约定（来自两个工具的官方 CLI）：
    CarveMe : carve <input.faa> -o <model.xml> [--solver cplex|gurobi|scip]
    SMETANA : smetana -g -o <prefix> <model1.xml> <model2.xml> ...
    全局模式输出文件为 <prefix>_global.tsv，表头形如：
        community    medium    size    mip    mro
    其中 community == "all" 的行代表整个群落，mip 列即我们要的 MIP 分数。
"""

from __future__ import annotations

import itertools
import logging
import multiprocessing
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import pandas as pd

# ---------------------------------------------------------------- 日志
LOGGER = logging.getLogger("MicroBiomeBuilder")
LOGGER.setLevel(logging.INFO)
if not LOGGER.handlers:  # 防止重复导入时重复添加 handler
    _console = logging.StreamHandler(sys.stdout)
    _console.setFormatter(
        logging.Formatter("[%(asctime)s] %(levelname)s %(message)s", "%H:%M:%S")
    )
    LOGGER.addHandler(_console)

# 进度回调签名：(已完成数量, 总数量, 描述文本)
ProgressCallback = Callable[[int, int, str], None]


def _no_progress(done: int, total: int, message: str) -> None:
    """当用户不关心进度时使用的空回调。"""
    return None


# ---------------------------------------------------------------- 数据结构
@dataclass
class CommunityResult:
    """单个群落组合的计算结果。"""

    combo_id: int                          # 组合编号，从 0 开始
    species: List[str] = field(default_factory=list)  # 该组合包含的菌株名
    mip: Optional[float] = None            # 代谢互作潜力（核心指标）
    mro: Optional[float] = None            # 代谢资源重叠（附带输出）
    medium: str = ""                       # SMETANA 使用的培养基
    status: str = "failed"                 # ok / failed
    error: str = ""                        # 失败原因
    elapsed_sec: float = 0.0               # 耗时（秒）

    def to_dict(self) -> Dict[str, Any]:
        """转换为可写入 DataFrame / 可被 pickle 传递的普通字典。"""
        data = asdict(self)
        data["species"] = ";".join(self.species)
        return data


# ---------------------------------------------------------------- 子进程任务
def _run_smetana_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    """
    真正跑 SMETANA 的子进程函数。

    必须放在模块顶层（不能是类方法），因为 Windows 的 spawn 启动方式
    要求传给子进程的对象可被 pickle，模块级函数的引用才是稳定的。

    task 中只放字符串 / 数字 / 列表等简单类型，避免传递 logger、GUI 对象。
    """
    combo_id: int = task["combo_id"]
    species_names: List[str] = list(task["species_names"])
    output_dir = Path(task["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    # 每个组合使用独立前缀，避免多进程之间写同一个结果文件互相覆盖
    prefix = output_dir / ("combo_%05d" % combo_id)
    stdout_text = ""
    stderr_text = ""
    started = time.time()
    result = CommunityResult(combo_id=combo_id, species=species_names)

    # ---------- 组装 SMETANA 命令 ----------
    # smetana_prefix 可能是 ["smetana"]，也可能是
    # [python.exe, ".../Scripts/smetana"]（Windows 上无 .exe 后缀时）
    command_prefix = task.get("smetana_prefix") or [task["smetana_exe"]]
    cmd: List[str] = list(command_prefix) + ["-g", "-o", str(prefix)]
    if task.get("flavor"):
        cmd += ["--flavor", str(task["flavor"])]
    if task.get("solver"):
        cmd += ["--solver", str(task["solver"])]
    if task.get("media"):
        cmd += ["-m", str(task["media"])]
    if task.get("mediadb"):
        cmd += ["--mediadb", str(task["mediadb"])]
    if task.get("extra_args"):
        cmd += [str(a) for a in task["extra_args"]]
    # 位置参数：本组合的所有模型文件
    cmd += [str(p) for p in task["model_paths"]]

    # ---------- 子进程环境变量：可把自定义 DIAMOND 目录加到 PATH ----------
    env = os.environ.copy()
    if task.get("extra_path"):
        env["PATH"] = str(task["extra_path"]) + os.pathsep + env.get("PATH", "")

    try:
        completed = subprocess.run(
            cmd,
            cwd=str(output_dir),
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=task.get("timeout"),
        )
        stdout_text = completed.stdout or ""
        stderr_text = completed.stderr or ""
        if completed.returncode != 0:
            raise RuntimeError(
                "SMETANA 退出码 %d，stderr 末尾：%s"
                % (completed.returncode, stderr_text[-1200:])
            )

        # ---------- 定位并解析输出 ----------
        global_tsv = Path(str(prefix) + "_global.tsv")
        if not global_tsv.exists():
            # 兼容不同版本可能带 medium 后缀的文件名，如 combo_00001_M9_global.tsv
            candidates = sorted(output_dir.glob(prefix.name + "*global*.tsv"))
            if not candidates:
                raise FileNotFoundError("未找到 SMETANA 全局结果文件：%s" % global_tsv)
            global_tsv = candidates[0]

        table = pd.read_csv(global_tsv, sep="\t")
        mip, mro, medium = _parse_global_tsv(table)
        result.mip = mip
        result.mro = mro
        result.medium = medium
        result.status = "ok"

    except Exception as exc:  # 单个组合失败不能影响其它组合
        result.status = "failed"
        result.error = ("%s: %s" % (type(exc).__name__, exc))[:2000]
    finally:
        result.elapsed_sec = round(time.time() - started, 2)
        # 保留每个组合的命令行与原始输出，方便事后排查
        try:
            (output_dir / ("combo_%05d.log" % combo_id)).write_text(
                "COMMAND: %s\n\n--- STDOUT ---\n%s\n\n--- STDERR ---\n%s\n"
                % (" ".join(cmd), stdout_text, stderr_text),
                encoding="utf-8",
            )
        except OSError:
            pass  # 日志写失败也不能让整个任务失败

    return result.to_dict()


def _parse_global_tsv(table: pd.DataFrame) -> Tuple[float, float, str]:
    """
    从 SMETANA 全局模式 TSV 中提取 (mip, mro, medium)。

    做两处兼容：
      1. 列名统一转小写，避免不同版本大小写不一致；
      2. 优先取 community == 'all' 的行（整个群落的分数），
         若没有该行则退化为第一行。
    """
    if table.empty:
        raise ValueError("SMETANA 结果表为空")

    frame = table.copy()
    frame.columns = [str(c).strip().lower() for c in frame.columns]

    if "community" in frame.columns:
        matched = frame[
            frame["community"].astype(str).str.strip().str.lower() == "all"
        ]
        row = matched.iloc[0] if not matched.empty else frame.iloc[0]
    else:
        row = frame.iloc[0]

    def find_column(hint: str) -> Optional[str]:
        # 先精确匹配，再做包含匹配
        for col in frame.columns:
            if col == hint:
                return col
        for col in frame.columns:
            if hint in col:
                return col
        return None

    mip_col = find_column("mip")
    if mip_col is None:
        raise ValueError("SMETANA 输出中未找到 mip 列，实际列：%s" % list(frame.columns))

    mip = float(row[mip_col])
    mro_col = find_column("mro")
    mro = float(row[mro_col]) if mro_col is not None else float("nan")
    medium = str(row["medium"]) if "medium" in frame.columns else ""
    return mip, mro, medium


# ---------------------------------------------------------------- 主流水线类
class Pipeline:
    """
    串联 CarveMe → 组合生成 → SMETANA → 结果排序的完整流水线。

    典型用法（在后台线程中调用，避免阻塞 GUI）：
        pipeline = Pipeline(work_dir="./workspace", solver="cplex")
        df = pipeline.run_pipeline(fasta_files, k=5, progress=callback)
    """

    def __init__(
        self,
        work_dir: str | Path = "workspace",
        *,
        carve_exe: str = "carve",
        smetana_exe: str = "smetana",
        carve_solver: str = "scip",
        smetana_solver: str = "scip",
        diamond_dir: str | Path | None = None,
        flavor: str = "",
        media: str = "",
        mediadb: str | Path | None = None,
        gapfill: str = "",
        max_workers: int = 0,
        timeout: int | None = 3600,
        extra_carve_args: Sequence[str] = (),
        extra_smetana_args: Sequence[str] = (),
        log_file: str | Path | None = None,
    ) -> None:
        self.work_dir = Path(work_dir).expanduser().resolve()
        # 统一管理工作目录下的子目录
        self.fasta_dir = self.work_dir / "fasta"
        self.model_dir = self.work_dir / "models"
        self.result_dir = self.work_dir / "results"
        self.smetana_run_dir = self.work_dir / "smetana_runs"
        self.log_dir = self.work_dir / "logs"

        for directory in (
            self.work_dir,
            self.fasta_dir,
            self.model_dir,
            self.result_dir,
            self.smetana_run_dir,
            self.log_dir,
        ):
            directory.mkdir(parents=True, exist_ok=True)

        # 把本次运行的日志同时写入文件
        self._attach_file_handler(Path(log_file) if log_file else self.log_dir / "pipeline.log")

        self.carve_exe = carve_exe
        self.smetana_exe = smetana_exe
        self.carve_solver = carve_solver
        self.smetana_solver = smetana_solver
        self.diamond_dir = Path(diamond_dir).expanduser() if diamond_dir else None
        self.flavor = flavor.strip()
        self.media = media.strip()
        self.mediadb = Path(mediadb).expanduser() if mediadb else None
        self.gapfill = gapfill.strip()
        self.max_workers = int(max_workers)
        self.timeout = timeout
        self.extra_carve_args = list(extra_carve_args)
        self.extra_smetana_args = list(extra_smetana_args)

        # 记录所有被跳过的项目，便于用户知道哪些数据出了问题
        self.errors: List[Dict[str, str]] = []

    # ------------------------------------------------------------ 环境检查
    def _attach_file_handler(self, path: Path) -> None:
        """给全局 logger 添加一个文件输出 handler（同一路径只添加一次）。"""
        path.parent.mkdir(parents=True, exist_ok=True)
        abs_path = str(path.resolve())
        for handler in LOGGER.handlers:
            if isinstance(handler, logging.FileHandler) and handler.baseFilename == abs_path:
                return
        handler = logging.FileHandler(abs_path, encoding="utf-8")
        handler.setFormatter(
            logging.Formatter(
                "%(asctime)s [%(levelname)s] %(message)s", "%Y-%m-%d %H:%M:%S"
            )
        )
        LOGGER.addHandler(handler)

    def _environment(self) -> Dict[str, str]:
        """构造子进程环境变量：把自定义 DIAMOND 目录前置到 PATH。"""
        env = os.environ.copy()
        if self.diamond_dir is not None:
            env["PATH"] = str(self.diamond_dir) + os.pathsep + env.get("PATH", "")
        return env

    @staticmethod
    def _resolve_executable(command: str) -> Optional[List[str]]:
        """
        把命令解析为可直接交给 subprocess 的列表，兼容 Windows 上的特殊情况。

        背景：部分 Python 包（例如 smetana 1.2.x）在 Windows 上只安装了一个
        没有 .exe 后缀的脚本 Scripts/smetana。shutil.which() 和 PowerShell 都
        找不到它，但其实它就是一个 Python 脚本，可以直接用当前解释器执行。

        :return: 命令前缀列表，例如 ["carve"] 或
                 [r"C:\\...\\python.exe", r"C:\\...\\Scripts\\smetana"]；
                 完全找不到时返回 None。
        """
        found = shutil.which(command)
        if found:
            return [found]

        # 在 Python 环境的脚本目录中查找：优先 .exe/.cmd，其次无后缀脚本
        script_dirs = [
            Path(sys.executable).parent,
            Path(sys.prefix) / "Scripts",
            Path(sys.prefix) / "bin",
        ]
        seen = set()
        for directory in script_dirs:
            for suffix in (".exe", ".cmd", ""):
                candidate = directory / (command + suffix)
                key = str(candidate).lower()
                if key in seen:
                    continue
                seen.add(key)
                if not candidate.is_file():
                    continue
                if suffix:  # 可直接执行的可执行文件 / 批处理
                    return [str(candidate)]
                # 无后缀文件：当作 Python 脚本，用当前解释器执行
                LOGGER.info("找到无扩展名脚本，改用 Python 执行：%s", candidate)
                return [sys.executable, str(candidate)]
        return None

    def check_environment(self) -> Dict[str, bool]:
        """
        检查外部命令是否可用，返回值可直接展示在 GUI 上。

        求解器是否有许可证无法通过 which 判断，这里只检查命令行工具；
        真正的失败会在 subprocess 阶段被捕获并记录。
        """
        diamond_available = shutil.which("diamond") is not None
        if self.diamond_dir is not None:
            diamond_available = (
                self.diamond_dir / ("diamond.exe" if os.name == "nt" else "diamond")
            ).exists() or diamond_available

        status = {
            "carve": self._resolve_executable(self.carve_exe) is not None,
            "smetana": self._resolve_executable(self.smetana_exe) is not None,
            "diamond": diamond_available,
        }
        for name, ok in status.items():
            LOGGER.info("环境检查 %s: %s", name, "OK" if ok else "未找到")
        return status

    # ------------------------------------------------------------ 第一步：CarveMe
    def run_carveme(self, fasta_file: str | Path, overwrite: bool = False) -> Path:
        """
        调用 CarveMe 重构单个菌株的代谢模型。

        :param fasta_file: 蛋白 FASTA 路径（按基因分割的 .faa / .fasta）
        :param overwrite: 模型已存在时是否重新构建
        :return: 生成的 .xml 模型路径
        :raises RuntimeError: 命令失败或输出文件不存在时抛出
        """
        fasta = Path(fasta_file).expanduser().resolve()
        # 同名不同目录的 FASTA 可能冲突，这里用 stem 作为模型名并在必要时加后缀
        model_path = self.model_dir / (fasta.stem + ".xml")
        if model_path.exists() and not overwrite:
            LOGGER.info("模型已存在，跳过 CarveMe：%s", model_path.name)
            return model_path

        carve_prefix = self._resolve_executable(self.carve_exe) or [self.carve_exe]
        cmd = carve_prefix + [
            str(fasta),
            "-o",
            str(model_path),
            "--solver",
            self.carve_solver,
        ]
        if self.gapfill:
            cmd += ["--gapfill", self.gapfill]
        cmd += self.extra_carve_args

        LOGGER.info("CarveMe 开始：%s", fasta.name)
        completed = subprocess.run(
            cmd,
            cwd=str(self.work_dir),
            env=self._environment(),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=self.timeout,
        )
        if completed.returncode != 0:
            raise RuntimeError(
                "CarveMe 退出码 %d：%s"
                % (completed.returncode, (completed.stderr or "")[-1200:])
            )
        if not model_path.exists() or model_path.stat().st_size == 0:
            raise RuntimeError("CarveMe 未生成有效模型文件：%s" % model_path)
        LOGGER.info("CarveMe 完成：%s", model_path.name)
        return model_path

    def build_all_models(
        self,
        fasta_files: Sequence[str | Path],
        progress: ProgressCallback = _no_progress,
    ) -> Dict[str, Path]:
        """
        批量构建模型。某个 FASTA 失败时记入 errors 并跳过，继续处理剩下的菌株。

        :return: {菌株名: 模型路径} 的字典
        """
        name_to_model: Dict[str, Path] = {}
        total = len(fasta_files)
        for index, fasta in enumerate(fasta_files, start=1):
            name = Path(fasta).stem
            try:
                name_to_model[name] = self.run_carveme(fasta)
            except Exception as exc:  # 单菌株失败不影响整体
                LOGGER.exception("CarveMe 构建失败，已跳过：%s", name)
                self.errors.append(
                    {"stage": "carveme", "item": name, "error": str(exc)[:1500]}
                )
            progress(index, total, "CarveMe 建模 %d/%d：%s" % (index, total, name))
        return name_to_model

    # ------------------------------------------------------------ 第二步：组合
    @staticmethod
    def generate_combinations(
        species_names: Sequence[str], k: int
    ) -> List[Tuple[str, ...]]:
        """
        生成所有 C(N, K) 个群落组合。

        :param species_names: 已完成建模的菌株名列表
        :param k: 每个群落的菌株数量
        :return: 组合元组列表，例如 [('A','B'), ('A','C'), ...]
        """
        names = list(species_names)
        if k < 1 or k > len(names):
            raise ValueError(
                "K 必须在 1 ~ %d 之间（当前可用菌株数 %d），实际收到 K=%d"
                % (len(names), len(names), k)
            )
        return list(itertools.combinations(names, k))

    # ------------------------------------------------------------ 第三步：任务构造
    def _make_task(
        self,
        combo_id: int,
        combo: Sequence[str],
        name_to_model: Dict[str, Path],
    ) -> Dict[str, Any]:
        """把 Python 对象转换为可 pickle 的纯数据任务字典。"""
        return {
            "combo_id": combo_id,
            "species_names": list(combo),
            "model_paths": [str(name_to_model[name]) for name in combo],
            "output_dir": str(self.smetana_run_dir),
            "smetana_exe": self.smetana_exe,
            "smetana_prefix": self._resolve_executable(self.smetana_exe) or [self.smetana_exe],
            "solver": self.smetana_solver,
            "flavor": self.flavor,
            "media": self.media,
            "mediadb": str(self.mediadb) if self.mediadb else "",
            "extra_args": list(self.extra_smetana_args),
            "extra_path": str(self.diamond_dir) if self.diamond_dir else "",
            "timeout": self.timeout,
        }

    # ------------------------------------------------------------ 第四步：并行计算
    def run_smetana_parallel(
        self,
        combinations: Sequence[Sequence[str]],
        name_to_model: Dict[str, Path],
        progress: ProgressCallback = _no_progress,
    ) -> List[Dict[str, Any]]:
        """
        使用多进程并行计算所有群落的 MIP。

        采用 spawn 上下文以兼容 Windows；executor.submit 返回的 future 用
        as_completed 收集，因此每完成一个组合就能立刻刷新进度条。
        """
        tasks = [
            self._make_task(index, combo, name_to_model)
            for index, combo in enumerate(combinations)
        ]
        total = len(tasks)
        if total == 0:
            return []
        workers = self.max_workers if self.max_workers > 0 else min(os.cpu_count() or 1, total)
        workers = max(1, min(workers, total))
        LOGGER.info("启动 SMETANA 多进程计算：%d 个组合，%d 个进程", total, workers)

        results: List[Dict[str, Any]] = []
        # Windows 上必须用 spawn，且主入口要有 if __name__ == "__main__" 保护
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=context) as executor:
            future_to_id = {
                executor.submit(_run_smetana_worker, task): task["combo_id"]
                for task in tasks
            }
            for done, future in enumerate(as_completed(future_to_id), start=1):
                combo_id = future_to_id[future]
                try:
                    result = future.result()
                except Exception as exc:  # 进程级异常也要兜底
                    LOGGER.exception("组合 #%d 子进程异常，已跳过", combo_id)
                    result = CommunityResult(
                        combo_id=combo_id,
                        species=list(tasks[combo_id]["species_names"]),
                        status="failed",
                        error=("%s: %s" % (type(exc).__name__, exc))[:1500],
                    ).to_dict()
                    self.errors.append(
                        {"stage": "smetana", "item": str(combo_id), "error": result["error"]}
                    )
                else:
                    if result.get("status") != "ok":
                        LOGGER.warning(
                            "组合 #%d 计算失败，已跳过：%s", combo_id, result.get("error")
                        )
                        self.errors.append(
                            {
                                "stage": "smetana",
                                "item": str(combo_id),
                                "error": result.get("error", ""),
                            }
                        )
                results.append(result)
                progress(done, total, "SMETANA 计算 %d/%d" % (done, total))

        return results

    # ------------------------------------------------------------ 第四步b：串行备用
    def run_smetana_serial(
        self,
        combinations: Sequence[Sequence[str]],
        name_to_model: Dict[str, Path],
        progress: ProgressCallback = _no_progress,
    ) -> List[Dict[str, Any]]:
        """调试用：不启用多进程，逐个组合计算（方便查看报错）。"""
        results: List[Dict[str, Any]] = []
        total = len(combinations)
        for index, combo in enumerate(combinations):
            result = _run_smetana_worker(
                self._make_task(index, combo, name_to_model)
            )
            results.append(result)
            if result.get("status") != "ok":
                LOGGER.warning("组合 #%d 失败：%s", index, result.get("error"))
            progress(index + 1, total, "SMETANA 串行 %d/%d" % (index + 1, total))
        return results

    # ------------------------------------------------------------ 第五步：汇总导出
    def summarize(
        self, results: Sequence[Dict[str, Any]]
    ) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """
        把原始结果整理为「成功排名表」和「失败清单表」，并写入 results 目录。

        成功排名按 MIP 降序排列，第一列加入 rank 字段。
        """
        success = [r for r in results if r.get("status") == "ok"]
        failed = [r for r in results if r.get("status") != "ok"]

        ranking = pd.DataFrame(success)
        if not ranking.empty:
            ranking = ranking.sort_values("mip", ascending=False).reset_index(drop=True)
            ranking.insert(0, "rank", range(1, len(ranking) + 1))
        else:
            ranking = pd.DataFrame(
                columns=["rank", "combo_id", "species", "mip", "mro", "medium", "status"]
            )

        ranking.to_csv(
            self.result_dir / "ranking.csv", index=False, encoding="utf-8-sig"
        )
        pd.DataFrame(failed).to_csv(
            self.result_dir / "failed_combinations.csv", index=False, encoding="utf-8-sig"
        )
        LOGGER.info(
            "汇总完成：成功 %d 个组合，失败 %d 个组合", len(success), len(failed)
        )
        return ranking, pd.DataFrame(failed)

    def export_csv(self, dataframe: pd.DataFrame, target: str | Path) -> Path:
        """把结果表导出为用户指定路径的 CSV（带 BOM，Excel 直接打开不乱码）。"""
        path = Path(target).expanduser()
        path.parent.mkdir(parents=True, exist_ok=True)
        dataframe.to_csv(path, index=False, encoding="utf-8-sig")
        return path

    # ------------------------------------------------------------ 一键全流程
    def run_pipeline(
        self,
        fasta_files: Sequence[str | Path],
        k: int,
        progress: ProgressCallback = _no_progress,
        use_multiprocessing: bool = True,
    ) -> pd.DataFrame:
        """
        完整流程：CarveMe → 组合 → SMETANA → 排序 → 保存 ranking.csv。

        进度条按 40%（建模）+ 60%（SMETANA）分配权重。

        :return: 按 MIP 降序排列的完整结果 DataFrame（GUI 可再取前 X 行展示）
        """
        self.errors.clear()

        # ---------- 阶段 1：CarveMe 建模 ----------
        def modeling_progress(done: int, total: int, message: str) -> None:
            progress(int(done / max(total, 1) * 40), 100, message)

        name_to_model = self.build_all_models(fasta_files, progress=modeling_progress)
        if not name_to_model:
            raise RuntimeError("没有任何 FASTA 成功建模，请检查 CarveMe、求解器和 DIAMOND 配置")

        # ---------- 阶段 2：生成组合 ----------
        combinations = self.generate_combinations(list(name_to_model.keys()), k)
        LOGGER.info(
            "共 %d 个菌株，K=%d，生成 %d 个群落组合",
            len(name_to_model), k, len(combinations),
        )

        # ---------- 阶段 3：SMETANA 计算 ----------
        def smetana_progress(done: int, total: int, message: str) -> None:
            progress(40 + int(done / max(total, 1) * 60), 100, message)

        if use_multiprocessing:
            results = self.run_smetana_parallel(
                combinations, name_to_model, progress=smetana_progress
            )
        else:
            results = self.run_smetana_serial(
                combinations, name_to_model, progress=smetana_progress
            )

        # ---------- 阶段 4：排序与导出 ----------
        ranking, _ = self.summarize(results)
        progress(100, 100, "分析完成")
        return ranking
