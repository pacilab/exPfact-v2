"""
Regularization Annealing Dialog for ExPfact Suite GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Allows the user to configure a multi-stage harmonic annealing pipeline
    for use with python/regularizationAnnealing.py. Each stage has its own
    harmonic penalty, perturbation std, replicate count, and top-% for
    averaging. The last stage always has harm=0. Reads input files,
    temperature, pH, optimizer, and bounds from the parent ExpfactTab so
    those don't need to be re-entered here.

Inputs:
    Per-stage parameters entered in the dialog's table, plus the parent
    ExpfactTab's current input file/parameter selections.

Outputs:
    Writes the assembled stage configuration to a JSON file under the
    results directory (settings.results_dir) for the annealing pipeline to
    consume.
"""

import json
from pathlib import Path

from PyQt6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout,
    QLabel, QSpinBox, QDoubleSpinBox,
    QPushButton, QDialogButtonBox, QTableWidget,
    QHeaderView, QFrame,
)
from PyQt6.QtCore import Qt

from settings_manager import settings


# ── Default values ────────────────────────────────────────────────────────────

_DEFAULT_HARM = [1e-6, 1e-8, 1e-10, 1e-12, 1e-14]   # indexed by stage position (0-based)
_DEFAULT_STD  = [None, 1.5, 1.5, 2.0, 2.5]
_DEFAULT_REP  = 100
_DEFAULT_TOP  = 50.0
_DEFAULT_RAND = 10000


def _default_harm(stage_idx: int, n_stages: int) -> float:
    """Return a sensible default harmonic value for stage_idx (0-based)."""
    if stage_idx == n_stages - 1:
        return 0.0
    if stage_idx < len(_DEFAULT_HARM):
        return _DEFAULT_HARM[stage_idx]
    return 0.0


def _default_std(stage_idx: int) -> float | None:
    """Return default perturbation std for stage_idx (0-based). None = random start."""
    if stage_idx == 0:
        return None
    if stage_idx < len(_DEFAULT_STD):
        return _DEFAULT_STD[stage_idx]
    return 2.5


# ── Dialog ────────────────────────────────────────────────────────────────────

class RegularizationAnnealingDialog(QDialog):
    """
    Dialog for configuring and launching the regularization annealing pipeline.

    Reads input files, temperature, pH, optimizer, and bounds from the
    parent ExpfactTab, so those don't need to be re-entered here.

    Parameters
    ----------
    parent : ExpfactTab
        The ExPfact fitting tab that owns this dialog.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self._tab = parent          # ExpfactTab reference
        self._stage_widgets = []    # list of dicts: {harm, std, rep, top}
        self._setup_ui()
        self._rebuild_table(3)      # default 3 stages

    # ── UI setup ──────────────────────────────────────────────────────────────

    def _setup_ui(self):
        self.setWindowTitle("Regularization Annealing")
        self.setMinimumSize(620, 420)
        self.resize(700, 500)

        layout = QVBoxLayout(self)

        # Info label
        info = QLabel(
            "<b>Regularization Annealing</b><br>"
            "Configure N stages of decreasing harmonic penalty. "
            "Each stage uses the previous stage's average as its warm start. "
            "<b>The last stage always has harm = 0 (pure data fit).</b>"
        )
        info.setWordWrap(True)
        layout.addWidget(info)

        # Separator
        line = QFrame()
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFrameShadow(QFrame.Shadow.Sunken)
        layout.addWidget(line)

        # ── N stages row ──────────────────────────────────────────────────────
        n_row = QHBoxLayout()
        n_row.addWidget(QLabel("Number of stages:"))
        self._n_spin = QSpinBox()
        self._n_spin.setRange(2, 8)
        self._n_spin.setValue(3)
        self._n_spin.setFixedWidth(60)
        n_row.addWidget(self._n_spin)
        update_btn = QPushButton("Update")
        update_btn.setFixedWidth(70)
        update_btn.clicked.connect(lambda: self._rebuild_table(self._n_spin.value()))
        n_row.addWidget(update_btn)
        n_row.addStretch()
        layout.addLayout(n_row)

        # ── Stage 1 random search steps ───────────────────────────────────────
        rand_row = QHBoxLayout()
        rand_row.addWidget(QLabel("Stage 1 — random search steps:"))
        self._rand_spin = QSpinBox()
        self._rand_spin.setRange(100, 100_000)
        self._rand_spin.setSingleStep(1000)
        self._rand_spin.setValue(_DEFAULT_RAND)
        self._rand_spin.setFixedWidth(90)
        rand_row.addWidget(self._rand_spin)
        rand_row.addStretch()
        layout.addLayout(rand_row)

        # ── Stages table ──────────────────────────────────────────────────────
        self._table = QTableWidget()
        self._table.setColumnCount(5)
        self._table.setHorizontalHeaderLabels(
            ["Stage", "Harm Term", "Std", "Replicates", "Top %"]
        )
        self._table.verticalHeader().setVisible(False)
        self._table.setSelectionMode(QTableWidget.SelectionMode.NoSelection)
        hdr = self._table.horizontalHeader()
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        hdr.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        hdr.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        hdr.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        hdr.setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        layout.addWidget(self._table)

        # ── Buttons ───────────────────────────────────────────────────────────
        btn_box = QDialogButtonBox()
        self._save_btn = btn_box.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        self._save_btn.clicked.connect(self._on_save)
        cancel_btn = btn_box.addButton("Cancel", QDialogButtonBox.ButtonRole.RejectRole)
        cancel_btn.clicked.connect(self.reject)
        layout.addWidget(btn_box)

    # ── Table management ──────────────────────────────────────────────────────

    def _save_current_values(self) -> list[dict]:
        """Snapshot current table widget values before a rebuild."""
        values = []
        for w in self._stage_widgets:
            values.append({
                "harm": w["harm"].value(),
                "std":  w["std"].value()  if w["std"].isEnabled() else None,
                "rep":  w["rep"].value(),
                "top":  w["top"].value(),
            })
        return values

    def _rebuild_table(self, n_stages: int):
        """Rebuild the stage table for n_stages rows, preserving existing values."""
        saved = self._save_current_values()

        self._table.setRowCount(n_stages)
        self._stage_widgets = []

        for i in range(n_stages):
            is_first = (i == 0)
            is_last  = (i == n_stages - 1)

            # ── Col 0: Stage label ────────────────────────────────────────────
            from PyQt6.QtWidgets import QTableWidgetItem
            label = "Stage 1 (random)" if is_first else (
                    f"Stage {i+1} (no harm)" if is_last else f"Stage {i+1}")
            item = QTableWidgetItem(label)
            item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self._table.setItem(i, 0, item)

            # ── Col 1: Harm ───────────────────────────────────────────────────
            harm_spin = QDoubleSpinBox()
            harm_spin.setDecimals(10)
            harm_spin.setSingleStep(1e-7)
            harm_spin.setRange(0.0, 100.0)
            was_last_stage = (i == len(saved) - 1)
            if i < len(saved) and saved[i]["harm"] is not None and not (was_last_stage and not is_last):
                harm_spin.setValue(saved[i]["harm"])
            else:
                harm_spin.setValue(_default_harm(i, n_stages))
            if is_last:
                harm_spin.setValue(0.0)
                harm_spin.setEnabled(False)
                harm_spin.setToolTip("Last stage always has harm = 0 (pure data fit)")
            self._table.setCellWidget(i, 1, harm_spin)

            # ── Col 2: Std ────────────────────────────────────────────────────
            std_spin = QDoubleSpinBox()
            std_spin.setDecimals(2)
            std_spin.setSingleStep(0.5)
            std_spin.setRange(0.0, 20.0)
            if is_first:
                std_spin.setValue(0.0)
                std_spin.setEnabled(False)
                std_spin.setToolTip("Stage 1 uses random search — no perturbation std")
            else:
                if i < len(saved) and saved[i]["std"] is not None:
                    std_spin.setValue(saved[i]["std"])
                else:
                    std_spin.setValue(_default_std(i) or 1.0)
            self._table.setCellWidget(i, 2, std_spin)

            # ── Col 3: Replicates ─────────────────────────────────────────────
            rep_spin = QSpinBox()
            rep_spin.setRange(1, 10_000)
            rep_spin.setSingleStep(50)
            rep_spin.setValue(saved[i]["rep"] if i < len(saved) else _DEFAULT_REP)
            self._table.setCellWidget(i, 3, rep_spin)

            # ── Col 4: Top % ──────────────────────────────────────────────────
            top_spin = QDoubleSpinBox()
            top_spin.setDecimals(1)
            top_spin.setSingleStep(5.0)
            top_spin.setRange(1.0, 100.0)
            top_spin.setValue(saved[i]["top"] if i < len(saved) else _DEFAULT_TOP)
            self._table.setCellWidget(i, 4, top_spin)

            self._stage_widgets.append({
                "harm": harm_spin,
                "std":  std_spin,
                "rep":  rep_spin,
                "top":  top_spin,
            })

        self._table.resizeRowsToContents()

    # ── Save ──────────────────────────────────────────────────────────────────

    def _collect_stages(self) -> list[dict]:
        """Extract stage configurations from the table widgets."""
        stages = []
        for i, w in enumerate(self._stage_widgets):
            is_first = (i == 0)
            stages.append({
                "harm": w["harm"].value(),
                "std":  None if is_first else w["std"].value(),
                "rand": self._rand_spin.value() if is_first else 0,
                "rep":  w["rep"].value(),
                "top":  w["top"].value(),
            })
        return stages

    def _on_save(self):
        """Write stages JSON and store path on parent tab. Does not launch anything."""
        tab = self._tab
        base_dir = Path(settings.results_dir)
        base_dir.mkdir(parents=True, exist_ok=True)

        cfg = {
            "base_dir": str(base_dir),
            "stages":   self._collect_stages(),
        }

        config_path = base_dir / "reg_annealing_config.json"
        with open(config_path, "w") as f:
            json.dump(cfg, f, indent=2)

        # Store path on the tab so _run_expfact_fitting can pick it up
        tab._anneal_config_path = str(config_path)
        self.accept()
