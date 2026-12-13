from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QPlainTextEdit,
    QSplitter,
    QStatusBar,
    QVBoxLayout,
    QWidget,
)

from .paths import default_build_root, example_cases, load_case, repo_root, resolve_under, software_root
from .solver_runner import run_solver_stage


class Worker(QThread):
    finished_ok = Signal(object)
    failed = Signal(str)

    def __init__(self, case: dict, stage: str, build_root: Path):
        super().__init__()
        self.case = case
        self.stage = stage
        self.build_root = build_root

    def run(self):
        try:
            result = run_solver_stage(self.case, self.stage, build_root=self.build_root, timeout_s=1800.0)
            self.finished_ok.emit(result)
        except Exception as exc:  # noqa: BLE001
            self.failed.emit(str(exc))


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("OPHELIE Desktop (Windows SYCL CPU 开发版)")
        self.resize(1100, 720)

        self.build_root = default_build_root()
        self.case_path: Path | None = None
        self.case: dict | None = None
        self.worker: Worker | None = None

        root = QWidget()
        self.setCentralWidget(root)
        layout = QHBoxLayout(root)

        left = QVBoxLayout()
        left.addWidget(QLabel("示例项目"))
        self.example_list = QListWidget()
        for p in example_cases():
            self.example_list.addItem(str(p.parent.name))
        self.example_list.currentRowChanged.connect(self._on_example_selected)
        left.addWidget(self.example_list)

        self.stir_checkbox = QCheckBox("启用机械搅拌")
        self.stir_checkbox.toggled.connect(self._on_stir_toggled)
        left.addWidget(self.stir_checkbox)

        self.mode_label = QLabel("模式：—")
        left.addWidget(self.mode_label)

        self.build_label = QLabel(f"构建根目录：\n{self.build_root}")
        self.build_label.setWordWrap(True)
        left.addWidget(self.build_label)

        btn_row = QVBoxLayout()
        self.btn_open = QPushButton("打开 case.json…")
        self.btn_open.clicked.connect(self._open_case)
        self.btn_check = QPushButton("检查输入")
        self.btn_check.clicked.connect(self._check_inputs)
        self.btn_relax = QPushButton("生成粒子（relax 冒烟）")
        self.btn_relax.clicked.connect(lambda: self._start_stage("relax"))
        self.btn_run = QPushButton("运行求解（冒烟）")
        self.btn_run.clicked.connect(lambda: self._start_stage("run"))
        self.btn_open_out = QPushButton("打开结果目录")
        self.btn_open_out.clicked.connect(self._open_output_dir)
        for b in (self.btn_open, self.btn_check, self.btn_relax, self.btn_run, self.btn_open_out):
            btn_row.addWidget(b)
        left.addLayout(btn_row)
        left.addStretch(1)

        right = QVBoxLayout()
        right.addWidget(QLabel("装配 / 参数 / 日志"))
        self.info = QPlainTextEdit()
        self.info.setReadOnly(True)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        split = QSplitter(Qt.Orientation.Vertical)
        w1, w2 = QWidget(), QWidget()
        l1, l2 = QVBoxLayout(w1), QVBoxLayout(w2)
        l1.addWidget(self.info)
        l2.addWidget(self.log)
        split.addWidget(w1)
        split.addWidget(w2)
        split.setSizes([320, 360])
        right.addWidget(split)

        layout.addLayout(left, 1)
        layout.addLayout(right, 3)

        self.setStatusBar(QStatusBar())
        self.statusBar().showMessage("就绪。请选择示例或打开 case.json")

        if self.example_list.count() > 0:
            self.example_list.setCurrentRow(0)

    def _append_log(self, text: str):
        self.log.appendPlainText(text)

    def _set_busy(self, busy: bool):
        for w in (self.btn_open, self.btn_check, self.btn_relax, self.btn_run, self.example_list, self.stir_checkbox):
            w.setEnabled(not busy)

    def _on_example_selected(self, row: int):
        if row < 0:
            return
        name = self.example_list.item(row).text()
        path = software_root() / "examples" / name / "case.json"
        self._load_case(path)

    def _open_case(self):
        path, _ = QFileDialog.getOpenFileName(self, "打开 case.json", str(software_root() / "examples"), "JSON (*.json)")
        if path:
            self._load_case(Path(path))

    def _load_case(self, path: Path):
        self.case_path = path
        self.case = load_case(path)
        enabled = bool(self.case.get("stirring", {}).get("enabled", False))
        self.stir_checkbox.blockSignals(True)
        self.stir_checkbox.setChecked(enabled)
        self.stir_checkbox.blockSignals(False)
        self._refresh_info()
        self.statusBar().showMessage(f"已加载 {path}")

    def _on_stir_toggled(self, checked: bool):
        if not self.case:
            return
        # Switching example project is preferred; local toggle only updates display/run gate.
        self.case.setdefault("stirring", {})["enabled"] = bool(checked)
        if checked:
            self.case["mechanics_mode"] = "elastic_driven"
        else:
            self.case["mechanics_mode"] = "none"
        self._refresh_info()
        self._append_log(
            "已切换搅拌开关。注意：有桨/无桨粒子缓存不可混用；正式切换应打开对应示例项目。"
        )

    def _refresh_info(self):
        if not self.case:
            return
        mode = "机械搅拌" if self.case.get("stirring", {}).get("enabled") else "自然对流"
        mech = self.case.get("mechanics_mode", "none")
        self.mode_label.setText(f"模式：{mode} / {mech}")
        notes = self.case.get("labels", {}).get("notes", [])
        geom = self.case.get("geometry", {})
        roles = geom.get("roles", {})
        text = {
            "display_name": self.case.get("display_name"),
            "preset_id": self.case.get("preset_id"),
            "purpose": self.case.get("purpose"),
            "stirring_enabled": self.case.get("stirring", {}).get("enabled"),
            "mechanics_mode": mech,
            "backend": self.case.get("backend"),
            "geometry_roles": roles,
            "warnings": notes,
            "build_root": str(self.build_root),
            "case_path": str(self.case_path),
        }
        self.info.setPlainText(json.dumps(text, ensure_ascii=False, indent=2))

    def _check_inputs(self):
        if not self.case:
            QMessageBox.warning(self, "检查", "未加载项目")
            return
        problems = []
        geom = self.case.get("geometry", {})
        data_dir = resolve_under(repo_root(), geom.get("data_dir_rel", ""))
        if not data_dir.exists():
            # also try build tree copy
            alt = resolve_under(self.build_root, Path(self.case["solver"]["relax_exe_rel"]).parent.as_posix() + "/data")
            if alt.exists():
                data_dir = alt
            else:
                problems.append(f"缺少几何目录: {data_dir}")
        for role, name in (geom.get("roles") or {}).items():
            if not (data_dir / name).exists():
                problems.append(f"缺少 STL [{role}]: {data_dir / name}")
        for key in ("relax_exe_rel", "run_exe_rel"):
            exe = resolve_under(self.build_root, self.case["solver"][key])
            if not exe.exists():
                problems.append(f"缺少可执行文件: {exe}")
        if self.case.get("stirring", {}).get("enabled") and self.case.get("mechanics_mode") != "elastic_driven":
            problems.append("搅拌已启用但 mechanics_mode 不是 elastic_driven")
        if problems:
            msg = "检查未通过：\n- " + "\n- ".join(problems)
            self._append_log(msg)
            QMessageBox.warning(self, "检查输入", msg)
        else:
            self._append_log("检查通过：几何 STL 与求解器 exe 均存在。")
            QMessageBox.information(self, "检查输入", "检查通过")

    def _start_stage(self, stage: str):
        if not self.case:
            QMessageBox.warning(self, "运行", "未加载项目")
            return
        if self.worker and self.worker.isRunning():
            QMessageBox.warning(self, "运行", "已有任务在执行")
            return
        self._set_busy(True)
        self.statusBar().showMessage(f"正在执行 {stage} …")
        self._append_log(f"==== start {stage} ====")
        self.worker = Worker(self.case, stage, self.build_root)
        self.worker.finished_ok.connect(self._on_finished)
        self.worker.failed.connect(self._on_failed)
        self.worker.start()

    def _on_finished(self, result):
        self._set_busy(False)
        self._append_log(f"exit={result.exit_code} elapsed={result.elapsed_s:.1f}s")
        self._append_log(result.message)
        self._append_log(f"log: {result.log_path}")
        try:
            tail = Path(result.log_path).read_text(encoding="utf-8", errors="replace")[-4000:]
            self._append_log(tail)
        except OSError:
            pass
        self.statusBar().showMessage("完成" if result.ok else "失败")
        if result.ok:
            QMessageBox.information(self, "完成", f"{result.message}\n\n日志：{result.log_path}")
        else:
            QMessageBox.warning(self, "失败", f"{result.message}\n\n日志：{result.log_path}")

    def _on_failed(self, msg: str):
        self._set_busy(False)
        self.statusBar().showMessage("失败")
        self._append_log(msg)
        QMessageBox.critical(self, "异常", msg)

    def _open_output_dir(self):
        if not self.case:
            return
        if self.case.get("stirring", {}).get("enabled"):
            path = self.build_root / "windows_runs" / "desktop_F0_smoke"
            if not path.exists():
                path = self.build_root / "windows_runs" / "F0_smoke"
        else:
            path = resolve_under(self.build_root, Path(self.case["solver"]["run_exe_rel"]).parent.as_posix()) / "output"
        path.mkdir(parents=True, exist_ok=True)
        if sys.platform.startswith("win"):
            os.startfile(path)  # type: ignore[attr-defined]
        else:
            subprocess.Popen(["xdg-open", str(path)])
