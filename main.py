# -*- coding: utf-8 -*-
"""
main.py —— MicroBiome-Builder(uberty) 的桌面 GUI 入口

设计要点：
    1. CustomTkinter 负责现代化外观，ttk.Treeview 负责结果表格；
    2. 所有耗时操作（core.Pipeline）都放到后台 threading.Thread 中执行，
       防止 GUI 卡死；
    3. 后台线程不直接操作任何 Tk 控件，而是通过 queue.Queue 把消息交给
       主线程，主线程用 after() 定时轮询并刷新界面（Tk 不是线程安全的）；
    4. SMETANA 的多进程并行由 core.Pipeline 内部的 ProcessPoolExecutor 完成。

启动：python main.py
"""

from __future__ import annotations

import queue
import threading
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import customtkinter as ctk
import pandas as pd
import tkinter as tk
import tkinter.filedialog as filedialog
import tkinter.messagebox as messagebox
import tkinter.ttk as ttk

from core import Pipeline

APP_TITLE = "MicroBiome-Builder (uberty)"


class App(ctk.CTk):
    """主窗口：文件选择 + 参数配置 + 进度显示 + 结果排名表。"""

    def __init__(self) -> None:
        super().__init__()

        # ---------- 窗口基础设置 ----------
        ctk.set_appearance_mode("System")   # 跟随系统深色 / 浅色主题
        ctk.set_default_color_theme("blue")
        self.title(APP_TITLE)
        self.geometry("1180x780")
        self.minsize(1000, 680)

        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=0)
        self.rowconfigure(2, weight=0)
        self.rowconfigure(3, weight=1)   # 结果表格占据主要空间
        self.rowconfigure(4, weight=0)

        # ---------- 内部状态 ----------
        self.fasta_files: List[str] = []          # 用户选择的 FASTA 文件
        self._last_ranking: Optional[pd.DataFrame] = None  # 最近一次完整排名
        self._worker: Optional[threading.Thread] = None
        self._message_queue: queue.Queue = queue.Queue()   # 线程 -> 主线程通信

        self._build_ui()
        # 启动主线程消息轮询（100ms 一次）
        self.after(100, self._drain_messages)

    # ================================================================ 界面搭建
    def _build_ui(self) -> None:
        """搭建全部控件。"""
        # ---------- 标题 ----------
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.grid(row=0, column=0, sticky="ew", padx=16, pady=(12, 4))
        ctk.CTkLabel(
            header,
            text=f"{APP_TITLE}  ·  菌株群落 MIP 自动排名",
            font=ctk.CTkFont(size=18, weight="bold"),
        ).pack(side="left")
        ctk.CTkLabel(
            header,
            text="CarveMe → 组合生成 → SMETANA(多进程) → CSV",
            font=ctk.CTkFont(size=12),
            text_color="gray60",
        ).pack(side="right")

        # ---------- 上部：文件区 + 参数区 ----------
        top = ctk.CTkFrame(self, fg_color="transparent")
        top.grid(row=1, column=0, sticky="ew", padx=16, pady=6)
        top.columnconfigure(0, weight=3)
        top.columnconfigure(1, weight=2)

        self._build_file_panel(top)
        self._build_param_panel(top)

        # ---------- 控制区 ----------
        self._build_control_panel()

        # ---------- 结果表格 ----------
        self._build_result_panel()

        # ---------- 日志区 ----------
        log_frame = ctk.CTkFrame(self)
        log_frame.grid(row=4, column=0, sticky="ew", padx=16, pady=(6, 12))
        ctk.CTkLabel(log_frame, text="运行日志", font=ctk.CTkFont(weight="bold")).pack(
            anchor="w", padx=10, pady=(6, 2)
        )
        self.log_box = ctk.CTkTextbox(log_frame, height=90, wrap="word")
        self.log_box.pack(fill="x", padx=10, pady=(0, 8))
        self.log_box.configure(state="disabled")

    def _build_file_panel(self, parent: ctk.CTkFrame) -> None:
        """左侧：FASTA 文件列表及增删按钮。"""
        frame = ctk.CTkFrame(parent)
        frame.grid(row=0, column=0, sticky="nsew", padx=(0, 6))
        frame.columnconfigure(0, weight=1)

        ctk.CTkLabel(
            frame,
            text="输入 FASTA（蛋白序列，需按基因分割）",
            font=ctk.CTkFont(weight="bold"),
        ).grid(row=0, column=0, sticky="w", padx=10, pady=(8, 4))

        list_frame = ctk.CTkFrame(frame, fg_color="transparent")
        list_frame.grid(row=1, column=0, sticky="nsew", padx=10, pady=4)
        list_frame.columnconfigure(0, weight=1)
        list_frame.rowconfigure(0, weight=1)

        # 使用原生 Listbox 以便按行选中删除；颜色跟随当前主题
        dark = ctk.get_appearance_mode().lower() == "dark"
        list_bg = "#2b2b2b" if dark else "white"
        list_fg = "#eeeeee" if dark else "#222222"
        self.file_list = tk.Listbox(
            list_frame,
            height=8,
            bg=list_bg,
            fg=list_fg,
            selectbackground="#1f6aa5",
            selectforeground="white",
            activestyle="none",
            exportselection=False,
        )
        scrollbar = tk.Scrollbar(
            list_frame, orient="vertical", command=self.file_list.yview
        )
        self.file_list.configure(yscrollcommand=scrollbar.set)
        self.file_list.grid(row=0, column=0, sticky="nsew")
        scrollbar.grid(row=0, column=1, sticky="ns")

        btn_frame = ctk.CTkFrame(frame, fg_color="transparent")
        btn_frame.grid(row=2, column=0, sticky="ew", padx=10, pady=(2, 10))
        ctk.CTkButton(
            btn_frame, text="添加 FASTA", command=self._on_add_files, width=110
        ).pack(side="left", padx=(0, 6))
        ctk.CTkButton(
            btn_frame, text="移除选中", command=self._on_remove_selected, width=90
        ).pack(side="left", padx=6)
        ctk.CTkButton(
            btn_frame, text="清空", command=self._on_clear_files, width=60, fg_color="gray50"
        ).pack(side="left", padx=6)

    def _build_param_panel(self, parent: ctk.CTkFrame) -> None:
        """右侧：K 值、进程数、求解器等参数。"""
        frame = ctk.CTkFrame(parent)
        frame.grid(row=0, column=1, sticky="nsew", padx=(6, 0))
        for col in (1, 4):
            frame.columnconfigure(col, weight=1)

        ctk.CTkLabel(
            frame, text="分析参数", font=ctk.CTkFont(weight="bold")
        ).grid(row=0, column=0, columnspan=5, sticky="w", padx=10, pady=(8, 6))

        # 每个字段占 3 列：[标签, 输入框, 浏览按钮(可选)]，一行放两个字段
        self.var_k = self._add_entry(frame, 1, 0, "K 值", "5")
        self.var_top = self._add_entry(frame, 1, 3, "展示前 X", "20")
        self.var_workers = self._add_entry(frame, 2, 0, "进程数(0=自动)", "0")
        self.var_carve_solver = self._add_combo(
            frame, 2, 3, "CarveMe求解器", ["cplex", "gurobi", "scip"], "cplex"
        )
        self.var_smetana_solver = self._add_combo(
            frame, 3, 0, "SMETANA求解器", ["cplex", "gurobi", "scip"], "cplex"
        )
        self.var_flavor = self._add_combo(
            frame, 3, 3, "SBML flavor", ["", "fbc2", "cobra", "ucsd"], ""
        )
        self.var_carve_cmd = self._add_entry(frame, 4, 0, "CarveMe命令", "carve")
        self.var_smetana_cmd = self._add_entry(frame, 4, 3, "SMETANA命令", "smetana")
        self.var_diamond_dir = self._add_entry(
            frame, 5, 0, "DIAMOND目录", "", browse=True
        )
        self.var_work_dir = self._add_entry(
            frame, 5, 3, "工作目录", str(Path.cwd() / "workspace"), browse=True
        )

        self.var_export_all = ctk.BooleanVar(value=False)
        ctk.CTkCheckBox(
            frame,
            text="导出 CSV 时包含全部组合（默认仅导出展示的前 X 名）",
            variable=self.var_export_all,
        ).grid(row=6, column=0, columnspan=6, sticky="w", padx=10, pady=(8, 10))

    def _add_entry(
        self,
        parent: ctk.CTkFrame,
        row: int,
        col: int,
        label: str,
        default: str,
        browse: bool = False,
    ) -> ctk.StringVar:
        """通用「标签 + 输入框」控件工厂。"""
        ctk.CTkLabel(parent, text=label).grid(
            row=row, column=col, sticky="w", padx=(10, 4), pady=5
        )
        variable = ctk.StringVar(value=str(default))
        ctk.CTkEntry(parent, textvariable=variable).grid(
            row=row, column=col + 1, sticky="ew", padx=(0, 4), pady=5
        )
        if browse:
            ctk.CTkButton(
                parent,
                text="...",
                width=28,
                command=lambda v=variable: self._browse_directory(v),
            ).grid(row=row, column=col + 2, padx=(0, 8), pady=5)
        return variable

    def _add_combo(
        self,
        parent: ctk.CTkFrame,
        row: int,
        col: int,
        label: str,
        values: List[str],
        default: str,
    ) -> ctk.StringVar:
        """通用「标签 + 下拉框」控件工厂。"""
        ctk.CTkLabel(parent, text=label).grid(
            row=row, column=col, sticky="w", padx=(10, 4), pady=5
        )
        variable = ctk.StringVar(value=default)
        ctk.CTkComboBox(parent, values=values, variable=variable, width=120).grid(
            row=row, column=col + 1, sticky="ew", padx=(0, 8), pady=5
        )
        return variable

    def _build_control_panel(self) -> None:
        """控制区：开始按钮、进度条、状态文字、导出按钮。"""
        panel = ctk.CTkFrame(self)
        panel.grid(row=2, column=0, sticky="ew", padx=16, pady=10)
        panel.columnconfigure(1, weight=1)

        self.start_button = ctk.CTkButton(
            panel, text="开始分析", width=120, command=self._on_start
        )
        self.start_button.grid(row=0, column=0, padx=(10, 12), pady=10)

        self.progress_bar = ctk.CTkProgressBar(panel, mode="determinate")
        self.progress_bar.set(0)
        self.progress_bar.grid(row=0, column=1, sticky="ew", padx=8, pady=10)

        self.status_var = ctk.StringVar(value="就绪")
        ctk.CTkLabel(panel, textvariable=self.status_var, width=210, anchor="w").grid(
            row=0, column=2, padx=8, pady=10
        )

        self.export_button = ctk.CTkButton(
            panel,
            text="导出 CSV",
            width=100,
            command=self._on_export,
            state="disabled",
        )
        self.export_button.grid(row=0, column=3, padx=(8, 10), pady=10)

    def _build_result_panel(self) -> None:
        """结果区：ttk.Treeview 表格展示 MIP 排名。"""
        panel = ctk.CTkFrame(self)
        panel.grid(row=3, column=0, sticky="nsew", padx=16, pady=(0, 6))
        panel.columnconfigure(0, weight=1)
        panel.rowconfigure(1, weight=1)

        ctk.CTkLabel(
            panel, text="最佳菌株组合（按 MIP 降序）", font=ctk.CTkFont(weight="bold")
        ).grid(row=0, column=0, sticky="w", padx=10, pady=(8, 4))

        columns = ("rank", "species", "mip", "mro", "medium", "seconds")
        self.tree = ttk.Treeview(panel, columns=columns, show="headings", height=12)
        headings = {
            "rank": "#",
            "species": "菌株组合",
            "mip": "MIP",
            "mro": "MRO",
            "medium": "培养基",
            "seconds": "耗时(s)",
        }
        widths = {"rank": 50, "species": 420, "mip": 90, "mro": 90, "medium": 100, "seconds": 90}
        for key in columns:
            self.tree.heading(key, text=headings[key])
            self.tree.column(key, width=widths[key], anchor="center" if key != "species" else "w")

        tree_scroll = ttk.Scrollbar(
            panel, orient="vertical", command=self.tree.yview
        )
        self.tree.configure(yscrollcommand=tree_scroll.set)
        self.tree.grid(row=1, column=0, sticky="nsew", padx=(10, 0), pady=(0, 10))
        tree_scroll.grid(row=1, column=1, sticky="ns", padx=(0, 10), pady=(0, 10))

    # ================================================================ 文件操作
    def _browse_directory(self, variable: ctk.StringVar) -> None:
        """选择目录并写回对应的输入框。"""
        chosen = filedialog.askdirectory(parent=self, title="选择目录")
        if chosen:
            variable.set(chosen)

    def _on_add_files(self) -> None:
        """多选 FASTA 文件，去重后加入列表。"""
        paths = filedialog.askopenfilenames(
            parent=self,
            title="选择蛋白 FASTA 文件",
            filetypes=[("FASTA 文件", "*.faa *.fasta *.fa *.fna"), ("所有文件", "*.*")],
        )
        if not paths:
            return
        existing = set(self.fasta_files)
        for path in paths:
            if path not in existing:
                self.fasta_files.append(path)
                existing.add(path)
        self._refresh_file_list()

    def _on_remove_selected(self) -> None:
        """删除列表中被选中的文件。"""
        for index in reversed(self.file_list.curselection()):
            self.fasta_files.pop(index)
        self._refresh_file_list()

    def _on_clear_files(self) -> None:
        """清空文件列表。"""
        self.fasta_files.clear()
        self._refresh_file_list()

    def _refresh_file_list(self) -> None:
        """重绘文件列表。"""
        self.file_list.delete(0, "end")
        for path in self.fasta_files:
            self.file_list.insert("end", Path(path).name)
        self.status_var.set(f"已选择 {len(self.fasta_files)} 个 FASTA 文件")

    # ================================================================ 启动与后台线程
    def _read_int(self, variable: ctk.StringVar, name: str, minimum: int = 0) -> int:
        """安全读取整数输入，失败时抛出 ValueError 交给消息框处理。"""
        try:
            value = int(str(variable.get()).strip())
        except ValueError:
            raise ValueError(f"{name} 必须是整数") from None
        if value < minimum:
            raise ValueError(f"{name} 不能小于 {minimum}")
        return value

    def _on_start(self) -> None:
        """点击「开始分析」：校验参数并启动后台线程。"""
        if self._worker is not None and self._worker.is_alive():
            messagebox.showinfo(APP_TITLE, "分析正在进行中，请等待完成。", parent=self)
            return
        if len(self.fasta_files) < 2:
            messagebox.showerror(APP_TITLE, "请至少选择 2 个 FASTA 文件。", parent=self)
            return

        try:
            k = self._read_int(self.var_k, "K 值", minimum=1)
            top_n = self._read_int(self.var_top, "展示数量 X", minimum=1)
            workers = self._read_int(self.var_workers, "进程数", minimum=0)
        except ValueError as exc:
            messagebox.showerror(APP_TITLE, str(exc), parent=self)
            return
        if k > len(self.fasta_files):
            messagebox.showerror(
                APP_TITLE,
                f"K={k} 超过菌株总数 {len(self.fasta_files)}，请调整 K 值。",
                parent=self,
            )
            return

        # 汇总为普通字典传给后台线程（线程之间不共享 Tk 控件）
        settings: Dict[str, Any] = {
            "work_dir": self.var_work_dir.get().strip() or str(Path.cwd() / "workspace"),
            "carve_exe": self.var_carve_cmd.get().strip() or "carve",
            "smetana_exe": self.var_smetana_cmd.get().strip() or "smetana",
            "carve_solver": self.var_carve_solver.get().strip(),
            "smetana_solver": self.var_smetana_solver.get().strip(),
            "flavor": self.var_flavor.get().strip(),
            "diamond_dir": self.var_diamond_dir.get().strip(),
            "max_workers": workers,
        }

        # 重置界面状态
        self._last_ranking = None
        self.export_button.configure(state="disabled")
        for item in self.tree.get_children():
            self.tree.delete(item)
        self.log_box.configure(state="normal")
        self.log_box.delete("1.0", "end")
        self.log_box.configure(state="disabled")
        self.progress_bar.set(0)
        self.start_button.configure(state="disabled", text="分析中...")
        self.status_var.set("正在初始化...")

        self._worker = threading.Thread(
            target=self._background_worker,
            args=(list(self.fasta_files), k, top_n, settings),
            daemon=True,
        )
        self._worker.start()

    def _background_worker(
        self,
        fasta_files: List[str],
        k: int,
        top_n: int,
        settings: Dict[str, Any],
    ) -> None:
        """
        后台线程：构造 Pipeline 并运行完整流程。

        禁止在此函数内直接操作任何 Tk 控件，只能通过 _message_queue 发消息。
        """
        def report_progress(done: int, total: int, message: str) -> None:
            self._message_queue.put(("progress", (done, total, message)))
            self._message_queue.put(("log", message))

        try:
            pipeline = Pipeline(
                work_dir=settings["work_dir"],
                carve_exe=settings["carve_exe"],
                smetana_exe=settings["smetana_exe"],
                carve_solver=settings["carve_solver"],
                smetana_solver=settings["smetana_solver"],
                flavor=settings["flavor"],
                diamond_dir=settings["diamond_dir"] or None,
                max_workers=settings["max_workers"],
            )
            env = pipeline.check_environment()
            self._message_queue.put(
                ("log", "环境检查：%s" % ", ".join(f"{k_}={v_}" for k_, v_ in env.items()))
            )
            if not env["carve"] or not env["smetana"]:
                raise RuntimeError(
                    "找不到 carve 或 smetana 命令。请安装 CarveMe / SMETANA，"
                    "或在参数中填写可执行文件的完整路径。"
                )

            ranking = pipeline.run_pipeline(fasta_files, k, progress=report_progress)
            if pipeline.errors:
                self._message_queue.put(
                    ("log", "有 %d 个项目失败并已跳过，详见 logs/pipeline.log" % len(pipeline.errors))
                )
            self._message_queue.put(("result", (ranking, top_n, len(pipeline.errors))))

        except Exception as exc:
            self._message_queue.put(
                ("error", f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}")
            )

    # ================================================================ 线程消息处理
    def _drain_messages(self) -> None:
        """
        主线程定时轮询消息队列并刷新 UI。

        这是 Tkinter 多线程编程的标准模式：所有控件操作都发生在主线程。
        """
        try:
            while True:
                kind, payload = self._message_queue.get_nowait()
                if kind == "progress":
                    done, total, message = payload
                    self.progress_bar.set(done / max(total, 1))
                    self.status_var.set(message)
                elif kind == "log":
                    self._append_log(str(payload))
                elif kind == "result":
                    ranking, top_n, error_count = payload
                    self._show_result(ranking, top_n, error_count)
                elif kind == "error":
                    self._append_log(str(payload))
                    self.status_var.set("分析失败")
                    self.start_button.configure(state="normal", text="开始分析")
                    messagebox.showerror(
                        APP_TITLE,
                        "分析失败：\n" + str(payload)[:800],
                        parent=self,
                    )
        except queue.Empty:
            pass
        finally:
            # 即使某条消息处理异常，也必须继续轮询，否则界面会永久失去响应
            self.after(100, self._drain_messages)

    def _append_log(self, text: str) -> None:
        """向日志框追加一行（临时解除只读状态）。"""
        self.log_box.configure(state="normal")
        self.log_box.insert("end", text + "\n")
        self.log_box.see("end")
        self.log_box.configure(state="disabled")

    def _show_result(
        self, ranking: pd.DataFrame, top_n: int, error_count: int
    ) -> None:
        """把结果填充到表格，并恢复开始 / 导出按钮。"""
        self._last_ranking = ranking
        for item in self.tree.get_children():
            self.tree.delete(item)

        if ranking.empty:
            self._append_log("警告：没有任何组合计算成功，请检查 SMETANA 日志。")
            self.status_var.set("无有效结果")
        else:
            for _, row in ranking.head(top_n).iterrows():
                self.tree.insert(
                    "",
                    "end",
                    values=(
                        int(row["rank"]),
                        row.get("species", ""),
                        self._format_float(row.get("mip")),
                        self._format_float(row.get("mro")),
                        row.get("medium", ""),
                        self._format_float(row.get("elapsed_sec")),
                    ),
                )
            best = ranking.iloc[0]
            self.status_var.set(
                "完成：%d 个有效组合，最高 MIP=%s（失败 %d 个）"
                % (
                    len(ranking),
                    self._format_float(best.get("mip")),
                    error_count,
                )
            )

        self.progress_bar.set(1.0)
        self.start_button.configure(state="normal", text="开始分析")
        self.export_button.configure(state="normal")

    @staticmethod
    def _format_float(value: Any) -> str:
        """把浮点数列格式化为 4 位小数；空值显示为 '-'。"""
        try:
            if pd.isna(value):
                return "-"
            return f"{float(value):.4f}"
        except (TypeError, ValueError):
            return "-"

    # ================================================================ 导出 CSV
    def _on_export(self) -> None:
        """把当前排名导出为 CSV。"""
        if self._last_ranking is None or self._last_ranking.empty:
            messagebox.showinfo(APP_TITLE, "当前没有可导出的结果。", parent=self)
            return

        try:
            top_n = self._read_int(self.var_top, "展示数量 X", minimum=1)
        except ValueError as exc:
            messagebox.showerror(APP_TITLE, str(exc), parent=self)
            return
        data = (
            self._last_ranking
            if self.var_export_all.get()
            else self._last_ranking.head(top_n)
        )
        path = filedialog.asksaveasfilename(
            parent=self,
            title="导出排名 CSV",
            defaultextension=".csv",
            initialfile="mip_ranking.csv",
            filetypes=[("CSV 文件", "*.csv"), ("所有文件", "*.*")],
        )
        if not path:
            return
        try:
            data.to_csv(path, index=False, encoding="utf-8-sig")
            self._append_log(f"已导出 CSV：{path}")
            self.status_var.set(f"已导出：{Path(path).name}")
        except Exception as exc:
            messagebox.showerror(APP_TITLE, f"导出失败：{exc}", parent=self)


def main() -> None:
    """程序入口。必须保留 __main__ 保护，Windows 多进程 spawn 依赖它。"""
    app = App()
    app.mainloop()


if __name__ == "__main__":
    main()
