"""
ExPfact Suite GUI - ExPfact Fitting Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface and logic for the 'ExPfact Fitting' tab. It
    allows users to set up and run the main exPfact.py script by providing
    input files, setting general parameters, and configuring the
    optimization backend (Scipy or PyTorch).

Inputs:
    User-selected input files (.dexp, .ass, .seq, .kint, etc.) and fitting
    parameters entered in the tab's forms.

Outputs:
    Launches python/exPfact.py as a subprocess via the main window's
    _run_script(), and displays/edits deuterium uptake (dexp) data in a
    spreadsheet-like dialog.
"""
import os
import json
from pathlib import Path
import numpy as np
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLabel, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QCheckBox, QComboBox,
    QGroupBox, QRadioButton, QMessageBox, QFileDialog, QDialog,
    QTableWidget, QTableWidgetItem, QHeaderView, QDialogButtonBox,
    QAbstractItemView, QStyledItemDelegate, QStyle, QScrollArea
)
from PyQt6.QtCore import pyqtSignal, Qt
from PyQt6.QtGui import QColor, QBrush, QPalette
from settings_manager import settings


class _DexpCellDelegate(QStyledItemDelegate):
    """Force-paint per-cell background colors.

    Some app-wide Qt stylesheets (e.g. qdarktheme) override item view
    background painting, which can hide QTableWidgetItem backgrounds.
    This delegate explicitly fills the cell background using the
    BackgroundRole brush.
    """

    def paint(self, painter, option, index):  # type: ignore[override]
        bg = index.data(Qt.ItemDataRole.BackgroundRole)
        if isinstance(bg, QBrush):
            painter.save()
            painter.fillRect(option.rect, bg)
            painter.restore()

            text = index.data(Qt.ItemDataRole.DisplayRole)
            if text is None:
                text = ""

            painter.save()
            if option.state & QStyle.StateFlag.State_Selected:
                painter.setPen(option.palette.color(QPalette.ColorRole.HighlightedText))
            else:
                painter.setPen(option.palette.color(QPalette.ColorRole.Text))
            rect = option.rect.adjusted(4, 0, -4, 0)
            painter.drawText(rect, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, str(text))
            painter.restore()
            return

        super().paint(painter, option, index)


class DexpFillDialog(QDialog):
    """Spreadsheet-like dialog for inspecting and filling missing dexp values."""

    def __init__(
        self,
        *,
        dexp: np.ndarray,
        times: np.ndarray,
        source_path: str,
        output_dir: str,
        seq_file: str = "",
        ass_file: str = "",
        temperature: float = 300.0,
        pH: float = 7.0,
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.setWindowTitle("Dexp Viewer / NaN Filling")
        self.resize(1000, 650)

        self._source_path = source_path
        self._output_dir = output_dir
        self._init_seq_file = seq_file
        self._init_ass_file = ass_file
        self._init_temperature = temperature
        self._init_pH = pH

        # Data are peptide x timepoint
        self._times = np.asarray(times, dtype=float)
        self._original = np.asarray(dexp, dtype=float)
        self._current = self._original.copy()

        self._orig_nan_mask = np.isnan(self._original)
        self._auto_fill_mask = np.zeros_like(self._original, dtype=bool)
        self._manual_mask = np.zeros_like(self._original, dtype=bool)

        self._last_method = "none"  # none|pchip|kinetic|manual
        self._suppress_item_changed = False

        # Subtle overlay colors (with alpha) so text stays readable,
        # especially under dark themes / stylesheets.
        self._nan_brush = QBrush(QColor(220, 80, 80, 90))
        self._filled_brush = QBrush(QColor(220, 180, 60, 90))
        self._manual_brush = QBrush(QColor(60, 140, 220, 90))
        self._time_brush = QBrush(QColor(255, 255, 255, 25))

        self._setup_ui()
        self._populate_table()

    def _setup_ui(self) -> None:
        layout = QVBoxLayout(self)

        info = QLabel(
            "This table shows time points (rows) vs peptides (columns). "
            "NaN cells are missing measurements. You can fill them using "
            "PCHIP interpolation or a 1-phase kinetic fit. Manual editing is always available.\n\n"
            "Color legend: red=missing (NaN), yellow=auto-filled, blue=manually edited."
        )
        info.setWordWrap(True)
        layout.addWidget(info)

        controls = QGroupBox("Filling Options")
        controls_layout = QHBoxLayout(controls)

        self.rb_pchip = QRadioButton("Interpolation (PCHIP)")
        self.rb_kinetic = QRadioButton("Kinetic fit (1-phase)")
        self.rb_pchip.setChecked(True)

        self.cb_unlock_measured = QCheckBox("Allow editing measured cells")
        self.cb_unlock_measured.setChecked(False)
        self.cb_unlock_measured.toggled.connect(self._update_editability)

        self.btn_apply = QPushButton("Fill NaN Cells")
        self.btn_apply.clicked.connect(self._apply_fill)

        self.btn_reset = QPushButton("Revert to Original")
        self.btn_reset.clicked.connect(self._reset_to_original)

        controls_layout.addWidget(self.rb_pchip)
        controls_layout.addWidget(self.rb_kinetic)
        controls_layout.addWidget(self.cb_unlock_measured)
        controls_layout.addStretch()
        controls_layout.addWidget(self.btn_apply)
        controls_layout.addWidget(self.btn_reset)
        layout.addWidget(controls)

        # Kinetic parameters panel — visible only when kinetic fill is selected
        self._kinetic_panel = QGroupBox("Kinetic Fit Parameters")
        kp_form = QFormLayout(self._kinetic_panel)

        self._kin_seq_edit = QLineEdit(self._init_seq_file)
        self._kin_seq_edit.setPlaceholderText("Path to sequence file (.seq)")
        kin_seq_row = QHBoxLayout()
        kin_seq_row.addWidget(self._kin_seq_edit)
        kin_seq_browse = QPushButton("Browse…")
        kin_seq_browse.clicked.connect(lambda: self._browse_kin_file(self._kin_seq_edit, "Sequence File"))
        kin_seq_row.addWidget(kin_seq_browse)
        kp_form.addRow("Sequence file:", kin_seq_row)

        self._kin_ass_edit = QLineEdit(self._init_ass_file)
        self._kin_ass_edit.setPlaceholderText("Path to assignments file")
        kin_ass_row = QHBoxLayout()
        kin_ass_row.addWidget(self._kin_ass_edit)
        kin_ass_browse = QPushButton("Browse…")
        kin_ass_browse.clicked.connect(lambda: self._browse_kin_file(self._kin_ass_edit, "Assignments File"))
        kin_ass_row.addWidget(kin_ass_browse)
        kp_form.addRow("Assignments file:", kin_ass_row)

        self._kin_temp_spin = QDoubleSpinBox()
        self._kin_temp_spin.setRange(0.0, 500.0)
        self._kin_temp_spin.setDecimals(1)
        self._kin_temp_spin.setSuffix(" K")
        self._kin_temp_spin.setValue(self._init_temperature)

        self._kin_ph_spin = QDoubleSpinBox()
        self._kin_ph_spin.setRange(0.0, 14.0)
        self._kin_ph_spin.setDecimals(2)
        self._kin_ph_spin.setValue(self._init_pH)

        kin_params_row = QHBoxLayout()
        kin_params_row.addWidget(QLabel("Temperature:"))
        kin_params_row.addWidget(self._kin_temp_spin)
        kin_params_row.addSpacing(20)
        kin_params_row.addWidget(QLabel("pH:"))
        kin_params_row.addWidget(self._kin_ph_spin)
        kin_params_row.addStretch()
        kp_form.addRow(kin_params_row)

        self._kin_status_label = QLabel()
        self._kin_status_label.setWordWrap(True)
        kp_form.addRow(self._kin_status_label)

        # Update status when any field changes
        self._kin_seq_edit.textChanged.connect(self._update_kin_status)
        self._kin_ass_edit.textChanged.connect(self._update_kin_status)

        self._kinetic_panel.setVisible(False)
        self.rb_kinetic.toggled.connect(self._kinetic_panel.setVisible)
        self.rb_kinetic.toggled.connect(lambda _: self._update_kin_status())
        layout.addWidget(self._kinetic_panel)
        self._update_kin_status()

        self.table = QTableWidget()
        self.table.setItemDelegate(_DexpCellDelegate(self.table))
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked | QAbstractItemView.EditTrigger.EditKeyPressed)
        self.table.itemChanged.connect(self._on_item_changed)
        layout.addWidget(self.table)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _populate_table(self) -> None:
        n_pep, n_time = self._current.shape
        self.table.setRowCount(n_time)
        self.table.setColumnCount(n_pep + 1)
        self.table.setHorizontalHeaderLabels(["time"] + [str(i + 1) for i in range(n_pep)])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        # Disable alternating row colors so the NaN/fill/manual colors are obvious.
        self.table.setAlternatingRowColors(False)

        self._suppress_item_changed = True
        try:
            for r in range(n_time):
                # time column
                t_item = QTableWidgetItem(f"{self._times[r]:.6g}")
                t_item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
                t_item.setBackground(self._time_brush)
                self.table.setItem(r, 0, t_item)

            for c in range(n_pep):
                for r in range(n_time):
                    val = self._current[c, r]
                    item = QTableWidgetItem("NaN" if np.isnan(val) else f"{val:.6g}")

                    # Default: editable if original was NaN. If user unlocks measured
                    # cells, we'll update editability via _update_editability().
                    if self._orig_nan_mask[c, r]:
                        item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable)
                    else:
                        item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)

                    self.table.setItem(r, c + 1, item)

            self._update_editability()
            self._refresh_cell_colours()
        finally:
            self._suppress_item_changed = False

    def _update_editability(self) -> None:
        """Update which cells are editable based on unlock checkbox."""
        unlock = self.cb_unlock_measured.isChecked()
        n_pep, n_time = self._current.shape
        self.table.blockSignals(True)
        try:
            for c in range(n_pep):
                for r in range(n_time):
                    item = self.table.item(r, c + 1)
                    if item is None:
                        continue

                    editable = unlock or self._orig_nan_mask[c, r]
                    flags = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                    if editable:
                        flags |= Qt.ItemFlag.ItemIsEditable
                    item.setFlags(flags)
        finally:
            self.table.blockSignals(False)

    def _refresh_cell_colours(self) -> None:
        # Changing item background updates item data and can emit itemChanged.
        # Block signals to avoid recursive calls into _on_item_changed().
        prev_suppress = self._suppress_item_changed
        self._suppress_item_changed = True
        self.table.blockSignals(True)
        try:
            n_pep, n_time = self._current.shape
            for c in range(n_pep):
                for r in range(n_time):
                    item = self.table.item(r, c + 1)
                    if item is None:
                        continue
                    if self._manual_mask[c, r]:
                        item.setBackground(self._manual_brush)
                    elif self._auto_fill_mask[c, r]:
                        item.setBackground(self._filled_brush)
                    elif self._orig_nan_mask[c, r] and np.isnan(self._original[c, r]):
                        # original NaN (still missing)
                        item.setBackground(self._nan_brush)
                    else:
                        item.setBackground(QBrush())
        finally:
            self.table.blockSignals(False)
            self._suppress_item_changed = prev_suppress

    def _browse_kin_file(self, edit: QLineEdit, caption: str) -> None:
        path, _ = QFileDialog.getOpenFileName(self, caption, "", "All Files (*)")
        if path:
            edit.setText(path)

    def _update_kin_status(self) -> None:
        """Update the status label in the kinetic panel."""
        seq_ok = bool(self._kin_seq_edit.text().strip())
        ass_ok = bool(self._kin_ass_edit.text().strip())
        if seq_ok and ass_ok:
            self._kin_status_label.setStyleSheet("color: green;")
            self._kin_status_label.setText(
                "kint constraints active: A \u2264 1.0, k \u2264 kint_peptide_avg"
            )
        else:
            missing = []
            if not seq_ok:
                missing.append("Sequence file")
            if not ass_ok:
                missing.append("Assignments file")
            self._kin_status_label.setStyleSheet("color: darkorange;")
            self._kin_status_label.setText(
                f"Missing: {', '.join(missing)}. k will be fitted freely (A \u2264 1.0 still enforced)."
            )

    def _apply_fill(self) -> None:
        # Only operate on cells that are still NaN
        still_nan = np.isnan(self._current)
        if not still_nan.any():
            QMessageBox.information(self, "Nothing to Fill", "No NaN values remain to fill.")
            return

        # Ensure python/ is importable
        import sys
        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

        if self.rb_pchip.isChecked():
            from read import interpolate_dexp
            filled, mask = interpolate_dexp(self._current, self._times)
            method = "pchip"
        else:
            # Compute kint from the dialog's own fields (filled by the user).
            kint_arr = None
            assignments_arr = None
            seq_file = self._kin_seq_edit.text().strip()
            ass_file = self._kin_ass_edit.text().strip()
            temperature = self._kin_temp_spin.value()
            pH = self._kin_ph_spin.value()
            if seq_file and ass_file and temperature > 0:
                try:
                    from kint import calculate_kint_for_sequence
                    from read import read_assignments, read_seq
                    sequence = read_seq(seq_file)
                    assignments_arr = read_assignments(ass_file)
                    kint_arr, _ = calculate_kint_for_sequence(
                        1, len(sequence), sequence, temperature, pH,
                        reference=settings.kint_reference,
                    )
                except Exception as e:
                    QMessageBox.warning(
                        self, "kint Computation Failed",
                        f"Could not compute intrinsic rates — k will be fitted freely.\n\n{e}"
                    )
            from read import fill_dexp_kinetic_1phase
            filled, mask = fill_dexp_kinetic_1phase(
                self._current, self._times,
                kint=kint_arr,
                assignments=assignments_arr,
            )
            method = "kinetic"

        # Update only previously-NaN cells
        newly_filled = still_nan & ~np.isnan(filled)
        self._current[newly_filled] = filled[newly_filled]
        self._auto_fill_mask[newly_filled] = True
        self._last_method = method

        # Update table text for filled cells
        self._suppress_item_changed = True
        try:
            n_pep, n_time = self._current.shape
            for c in range(n_pep):
                for r in range(n_time):
                    if not newly_filled[c, r]:
                        continue
                    item = self.table.item(r, c + 1)
                    if item is None:
                        continue
                    item.setText(f"{self._current[c, r]:.6g}")
        finally:
            self._suppress_item_changed = False

        self._refresh_cell_colours()

    def _reset_to_original(self) -> None:
        """Revert all fills/edits back to the original dexp values."""
        self._current = self._original.copy()
        self._auto_fill_mask[:, :] = False
        self._manual_mask[:, :] = False
        self._last_method = "none"

        n_pep, n_time = self._current.shape
        self._suppress_item_changed = True
        self.table.blockSignals(True)
        try:
            for c in range(n_pep):
                for r in range(n_time):
                    item = self.table.item(r, c + 1)
                    if item is None:
                        continue
                    val = self._current[c, r]
                    item.setText("NaN" if np.isnan(val) else f"{val:.6g}")
        finally:
            self.table.blockSignals(False)
            self._suppress_item_changed = False

        self._update_editability()
        self._refresh_cell_colours()

    def _on_item_changed(self, item: QTableWidgetItem) -> None:
        if self._suppress_item_changed:
            return
        r = item.row()
        c_table = item.column()
        if c_table == 0:
            return
        c = c_table - 1

        # Only allow edits on measured cells if explicitly unlocked.
        if (not self._orig_nan_mask[c, r]) and (not self.cb_unlock_measured.isChecked()):
            self._suppress_item_changed = True
            try:
                item.setText(f"{self._current[c, r]:.6g}")
            finally:
                self._suppress_item_changed = False
            return

        text = item.text().strip()
        if text.lower() in ("nan", ""):
            self._current[c, r] = np.nan
            self._manual_mask[c, r] = False
            self._auto_fill_mask[c, r] = False
            self._refresh_cell_colours()
            return

        try:
            val = float(text)
        except ValueError:
            QMessageBox.warning(self, "Invalid Value", f"Could not parse '{text}' as a number.")
            self._suppress_item_changed = True
            try:
                old = self._current[c, r]
                item.setText("NaN" if np.isnan(old) else f"{old:.6g}")
            finally:
                self._suppress_item_changed = False
            return

        self._current[c, r] = val
        self._manual_mask[c, r] = True
        self._auto_fill_mask[c, r] = False
        self._last_method = "manual"
        self._refresh_cell_colours()

    def save_to_file(self) -> str:
        """Save current dexp (with edits) to output_dir and return file path."""
        out_dir = Path(self._output_dir) if self._output_dir else Path.cwd()
        out_dir.mkdir(parents=True, exist_ok=True)

        src_stem = Path(self._source_path).stem
        if self._last_method == "pchip":
            name = f"{src_stem}_interpolated.Dexp"
        elif self._last_method == "kinetic":
            name = f"{src_stem}_kinfit.Dexp"
        else:
            name = f"{src_stem}_manual.Dexp"

        out_path = out_dir / name
        output = np.vstack([self._times, self._current])
        np.savetxt(out_path, output.T, fmt="%.6f")
        return str(out_path)



class ExpfactTab(QWidget):
    """
    A QWidget that provides the user interface for running exPfact.py.
    """
    prefixChanged = pyqtSignal(str)

    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.excluded_peptide_indices: list[int] = []  # Peptide indices to exclude
        self._suppress_dexp_check = False
        self._setup_ui()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(0, 0, 0, 0) # Remove margins so scroll area fills the tab

        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_area.setFrameShape(QScrollArea.Shape.NoFrame)

        scroll_content = QWidget()
        content_layout = QVBoxLayout(scroll_content)

        input_group = self._create_input_group()
        general_group = self._create_general_group()
        self.bx_group = self._create_bx_group()
        self.init_group = self._create_init_group()
        optimizer_group = self._create_optimizer_group()

        run_button = QPushButton("Run ExPfact Fitting")
        run_button.setObjectName("run_button_expfact")
        run_button.clicked.connect(self._run_expfact_fitting)

        content_layout.addWidget(input_group)
        content_layout.addWidget(general_group)
        content_layout.addWidget(self.bx_group)
        content_layout.addWidget(self.init_group)
        content_layout.addWidget(optimizer_group)
        content_layout.addWidget(run_button)
        content_layout.addStretch()

        scroll_area.setWidget(scroll_content)
        main_layout.addWidget(scroll_area)

    def _create_input_group(self):
        """Creates the 'Input Files' group box."""
        group = QGroupBox("Input Files")
        form = QFormLayout(group)

        load_settings_btn = QPushButton("Load Settings File...")
        load_settings_btn.clicked.connect(self._load_settings_file)
        form.addRow(load_settings_btn)

        # --- Mode toggle ---
        mode_widget = QWidget()
        mode_layout = QHBoxLayout(mode_widget)
        mode_layout.setContentsMargins(0, 0, 0, 0)
        self.dynamix_mode_radio = QRadioButton("DynamX CSV")
        self.legacy_mode_radio = QRadioButton("Legacy (.dexp + .ass)")
        self.dynamix_mode_radio.setChecked(True)
        mode_layout.addWidget(self.dynamix_mode_radio)
        mode_layout.addWidget(self.legacy_mode_radio)
        mode_layout.addStretch()
        form.addRow("Input Mode:", mode_widget)

        # --- Legacy panel ---
        self._legacy_input_panel = QWidget()
        legacy_form = QFormLayout(self._legacy_input_panel)
        legacy_form.setContentsMargins(0, 0, 0, 0)

        self.expfact_dexp_edit = QLineEdit()
        hb_dexp = QHBoxLayout()
        hb_dexp.setContentsMargins(0, 0, 0, 0)
        hb_dexp.addWidget(self.expfact_dexp_edit)
        browse_dexp_btn = QPushButton("Browse...")
        browse_dexp_btn.clicked.connect(self._browse_dexp_file)
        hb_dexp.addWidget(browse_dexp_btn)
        legacy_form.addRow("Dexp File (--dexp):", hb_dexp)
        self.expfact_dexp_edit.editingFinished.connect(self._on_dexp_path_changed)

        self.expfact_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.setContentsMargins(0, 0, 0, 0)
        hb_ass.addWidget(self.expfact_ass_edit)
        browse_ass_btn = QPushButton("Browse...")
        browse_ass_btn.clicked.connect(lambda: self.main_window._browse_file(self.expfact_ass_edit, "Assignments File"))
        hb_ass.addWidget(browse_ass_btn)
        legacy_form.addRow("Assignments File (--ass):", hb_ass)

        form.addRow(self._legacy_input_panel)
        self._legacy_input_panel.setVisible(False)

        # --- DynamX panel ---
        self._dynamix_input_panel = QWidget()
        dyn_form = QFormLayout(self._dynamix_input_panel)
        dyn_form.setContentsMargins(0, 0, 0, 0)

        self.dynamix_csv_edit = QLineEdit()
        hb_csv = QHBoxLayout()
        hb_csv.setContentsMargins(0, 0, 0, 0)
        hb_csv.addWidget(self.dynamix_csv_edit)
        browse_csv_btn = QPushButton("Browse...")
        browse_csv_btn.clicked.connect(self._browse_dynamix_file)
        hb_csv.addWidget(browse_csv_btn)
        dyn_form.addRow("DynamX CSV (--dynamix):", hb_csv)

        self.dynamix_format_combo = QComboBox()
        self.dynamix_format_combo.addItems(["Cluster", "State"])
        dyn_form.addRow("Format:", self.dynamix_format_combo)

        self.dynamix_state_combo = QComboBox()
        self.dynamix_state_combo.setMinimumWidth(200)
        self.dynamix_state_combo.setToolTip("Experimental condition to fit. Populated automatically when a CSV file is loaded.")
        dyn_form.addRow("Experimental State (--state):", self.dynamix_state_combo)

        self.dynamix_norm_combo = QComboBox()
        self.dynamix_norm_combo.addItems([
            "1 \u2013 Theoretical MaxUptake \u00d7 D2O%",
            "2 \u2013 Fully Deuterated Reference",
            "3 \u2013 No Normalization (raw Da)",
        ])
        self.dynamix_norm_combo.currentIndexChanged.connect(self._on_dynamix_norm_changed)
        dyn_form.addRow("Normalization (--norm_method):", self.dynamix_norm_combo)

        self._dynamix_d2o_widget = QWidget()
        d2o_layout = QHBoxLayout(self._dynamix_d2o_widget)
        d2o_layout.setContentsMargins(0, 0, 0, 0)
        self.dynamix_d2o_spin = QDoubleSpinBox()
        self.dynamix_d2o_spin.setRange(0.0, 100.0)
        self.dynamix_d2o_spin.setValue(90.0)
        self.dynamix_d2o_spin.setDecimals(1)
        self.dynamix_d2o_spin.setSuffix(" %")
        d2o_layout.addWidget(self.dynamix_d2o_spin)
        d2o_layout.addStretch()
        dyn_form.addRow("D2O% (--d2o_perc):", self._dynamix_d2o_widget)

        self.dynamix_time_unit_combo = QComboBox()
        self.dynamix_time_unit_combo.addItems(["min", "sec", "hr"])
        dyn_form.addRow("Input Time Unit:", self.dynamix_time_unit_combo)

        form.addRow(self._dynamix_input_panel)
        self._dynamix_input_panel.setVisible(True)

        # Connect mode toggles
        self.legacy_mode_radio.toggled.connect(self._toggle_input_mode)

        # --- Sequence (always visible, needed in both modes) ---
        self.expfact_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.setContentsMargins(0, 0, 0, 0)
        hb_seq.addWidget(self.expfact_seq_edit)
        browse_seq_btn = QPushButton("Browse...")
        browse_seq_btn.clicked.connect(lambda: self.main_window._browse_file(self.expfact_seq_edit, "Sequence File"))
        hb_seq.addWidget(browse_seq_btn)
        form.addRow("Sequence File (--seq):", hb_seq)

        # --- Optional fit weights (always visible, needed in both modes) ---
        self.expfact_weights_cb = QCheckBox("Enable Fit Weights File")
        self.expfact_weights_edit = QLineEdit()
        self.expfact_weights_edit.setEnabled(False)
        self.expfact_weights_edit.setToolTip(
            "Optional. A file in .dexp format (same shape as the uptake data) "
            "giving a per-peptide/timepoint weight for the fit."
        )
        weights_browse_btn = QPushButton("Browse...")
        weights_browse_btn.setEnabled(False)
        self.expfact_weights_cb.toggled.connect(self.expfact_weights_edit.setEnabled)
        self.expfact_weights_cb.toggled.connect(weights_browse_btn.setEnabled)
        weights_browse_btn.clicked.connect(lambda: self.main_window._browse_file(self.expfact_weights_edit, "Weights File"))
        hb_weights = QHBoxLayout()
        hb_weights.setContentsMargins(0, 0, 0, 0)
        hb_weights.addWidget(self.expfact_weights_edit)
        hb_weights.addWidget(weights_browse_btn)
        form.addRow(self.expfact_weights_cb, hb_weights)

        # Align label columns across nested form layouts for a clean, professional UI
        max_label_width = 180
        for lay in [form, legacy_form, dyn_form]:
            for row in range(lay.rowCount()):
                item = lay.itemAt(row, QFormLayout.ItemRole.LabelRole)
                if item and item.widget():
                    max_label_width = max(max_label_width, item.widget().sizeHint().width())

        for lay in [form, legacy_form, dyn_form]:
            for row in range(lay.rowCount()):
                item = lay.itemAt(row, QFormLayout.ItemRole.LabelRole)
                if item and item.widget():
                    item.widget().setMinimumWidth(max_label_width)

        return group

    def _toggle_input_mode(self, legacy_checked: bool) -> None:
        """Show legacy or DynamX input panel based on mode selection."""
        self._legacy_input_panel.setVisible(legacy_checked)
        self._dynamix_input_panel.setVisible(not legacy_checked)

    def _browse_dynamix_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select DynamX CSV", "",
            "CSV Files (*.csv);;All Files (*)",
        )
        if not file_path:
            return
        self.dynamix_csv_edit.setText(file_path)
        self._load_dynamix_states(file_path)

    def _load_dynamix_states(self, csv_path: str) -> None:
        """Populate the experimental state dropdown from a DynamX CSV file."""
        self._ensure_python_dir_on_path()
        try:
            from read import get_dynamix_states
            states = get_dynamix_states(csv_path)
            self.dynamix_state_combo.clear()
            self.dynamix_state_combo.addItems(states)
        except Exception as e:
            QMessageBox.warning(self, "Error Reading DynamX File", f"Could not read states:\n{e}")

    def _on_dynamix_norm_changed(self, idx: int) -> None:
        """Show D2O% field only when normalization method 1 is selected."""
        self._dynamix_d2o_widget.setVisible(idx == 0)

    def _ensure_python_dir_on_path(self) -> None:
        import sys
        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

    def _browse_dexp_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Dexp File",
            "",
            "Dexp Files (*.dexp *.Dexp);;All Files (*)",
        )
        if not file_path:
            return
        self._suppress_dexp_check = True
        try:
            self.expfact_dexp_edit.setText(file_path)
        finally:
            self._suppress_dexp_check = False
        self._on_dexp_path_changed()

    def _on_dexp_path_changed(self) -> None:
        """Read dexp immediately; if NaNs exist, prompt for filling."""
        if self._suppress_dexp_check:
            return

        dexp_path = self.expfact_dexp_edit.text().strip()
        if not dexp_path:
            return
        if not os.path.isfile(dexp_path):
            return

        self._ensure_python_dir_on_path()
        from read import read_dexp

        try:
            dexp, times = read_dexp(dexp_path)
        except Exception as e:
            QMessageBox.warning(self, "Error Reading Dexp", f"Could not read dexp file:\n{e}")
            return

        nan_count = int(np.isnan(dexp).sum())
        if nan_count == 0:
            return

        total = int(dexp.size)
        used = total - nan_count

        msg = QMessageBox(self)
        msg.setIcon(QMessageBox.Icon.Warning)
        msg.setWindowTitle("NaN Values Detected")
        msg.setText(
            "Your dexp file contains NaN values (missing peptide/time measurements).\n\n"
            f"If you DO NOT fill them, ExPfact can still run and will ignore missing entries, "
            f"using {used} points instead of {total}.\n\n"
            "Do you want to fill the NaN values now?"
        )

        btn_fill = msg.addButton("Fill...", QMessageBox.ButtonRole.AcceptRole)
        btn_continue = msg.addButton("Continue", QMessageBox.ButtonRole.RejectRole)
        msg.addButton("Cancel", QMessageBox.ButtonRole.DestructiveRole)
        msg.setDefaultButton(btn_fill)
        msg.exec()

        clicked = msg.clickedButton()
        if clicked is btn_continue:
            return
        if clicked is btn_fill:
            self._open_dexp_fill_dialog(dexp_path=dexp_path, dexp=dexp, times=times)
        else:
            # Cancel: leave path as-is
            return

    def _open_dexp_fill_dialog(self, *, dexp_path: str, dexp: np.ndarray, times: np.ndarray) -> None:
        """Open spreadsheet-like dialog to fill NaNs and optionally replace file."""
        # Determine output directory from output prefix
        out_prefix = self.expfact_out_edit.text().strip()
        if out_prefix:
            out_prefix_path = Path(out_prefix)
            if not out_prefix_path.is_absolute():
                out_prefix_path = Path.cwd() / out_prefix_path
            output_dir = str(out_prefix_path.parent)
        else:
            output_dir = str(Path.cwd())

        # Pass current form values so the dialog pre-populates its kinetic fields.
        dialog = DexpFillDialog(
            dexp=dexp,
            times=times,
            source_path=dexp_path,
            output_dir=output_dir,
            seq_file=self.expfact_seq_edit.text().strip(),
            ass_file=self.expfact_ass_edit.text().strip(),
            temperature=self.expfact_temp_spin.value(),
            pH=self.expfact_ph_spin.value(),
            parent=self,
        )

        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        # Sync kinetic field values back to the main form.
        seq_val = dialog._kin_seq_edit.text().strip()
        ass_val = dialog._kin_ass_edit.text().strip()
        if seq_val:
            self.expfact_seq_edit.setText(seq_val)
        if ass_val:
            self.expfact_ass_edit.setText(ass_val)
        self.expfact_temp_spin.setValue(dialog._kin_temp_spin.value())
        self.expfact_ph_spin.setValue(dialog._kin_ph_spin.value())

        if getattr(dialog, "_last_method", "none") == "none":
            resp = QMessageBox.question(
                self,
                "No Filling Applied",
                "You did not apply any filling method.\n\n"
                "Do you still want to save a copy and switch ExPfact to use it?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if resp != QMessageBox.StandardButton.Yes:
                return

        # Warn if NaNs remain
        remaining_nan = int(np.isnan(dialog._current).sum())
        if remaining_nan > 0:
            resp = QMessageBox.question(
                self,
                "NaNs Remaining",
                f"There are still {remaining_nan} NaN values.\n\n"
                "ExPfact can still run (it will ignore them), but the file will contain NaNs.\n\n"
                "Save and use this file anyway?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if resp != QMessageBox.StandardButton.Yes:
                return

        try:
            saved_path = dialog.save_to_file()
        except Exception as e:
            QMessageBox.warning(self, "Save Failed", f"Could not save filled dexp file:\n{e}")
            return

        # Replace the dexp path with the saved file (without re-triggering prompt)
        self._suppress_dexp_check = True
        try:
            self.expfact_dexp_edit.setText(saved_path)
        finally:
            self._suppress_dexp_check = False

        QMessageBox.information(self, "Saved", f"Filled dexp saved and selected:\n{saved_path}")

    def _create_general_group(self):
        """Creates the 'General Settings' group box."""
        group = QGroupBox("General Settings")
        form = QFormLayout(group)
        self.expfact_temp_spin = QDoubleSpinBox()
        self.expfact_temp_spin.setRange(0, 500)
        self.expfact_temp_spin.setValue(300)
        self.expfact_ph_spin = QDoubleSpinBox()
        self.expfact_ph_spin.setRange(0, 14)
        self.expfact_ph_spin.setValue(7.0)
        self.expfact_ph_spin.setToolTip(
            "Used as-is -- no D2O/pD correction applied internally. "
            "If your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), "
            "apply it before entering this value."
        )
        self.expfact_penalty_spin = QDoubleSpinBox()
        self.expfact_penalty_spin.setDecimals(10)
        self.expfact_penalty_spin.setSingleStep(1e-9)
        self.expfact_penalty_spin.setValue(0)
        self.expfact_rep_spin = QSpinBox()
        self.expfact_rep_spin.setRange(1, 5000)
        self.expfact_rep_spin.setValue(1)

        max_cores = os.cpu_count() or 1
        default_cores = max(1, int(max_cores * 0.25))
        self.expfact_ncores_spin = QSpinBox()
        self.expfact_ncores_spin.setRange(1, max_cores)
        self.expfact_ncores_spin.setValue(default_cores)
        self.expfact_out_edit = QLineEdit("expfact_out")
        self.expfact_out_edit.textChanged.connect(self.prefixChanged.emit)

        form.addRow("Temperature (--temp, K):", self.expfact_temp_spin)
        form.addRow("pH (--pH):", self.expfact_ph_spin)

        self.reg_ann_cb  = QCheckBox("Enable")
        self.reg_ann_btn = QPushButton("Configure")
        self.reg_ann_btn.setEnabled(False)
        self.reg_ann_load_btn = QPushButton("Load Existing...")
        self.reg_ann_load_btn.setEnabled(False)
        self.reg_ann_status = QLabel("Not configured")
        self.reg_ann_status.setEnabled(False)
        self._anneal_config_path = None   # set by dialog on save or load
        self.reg_ann_cb.toggled.connect(self._on_reg_ann_toggled)
        self.reg_ann_btn.clicked.connect(self._open_reg_annealing_dialog)
        self.reg_ann_load_btn.clicked.connect(self._load_anneal_config)
        reg_ann_row = QHBoxLayout()
        reg_ann_row.addWidget(self.reg_ann_cb)
        reg_ann_row.addWidget(self.reg_ann_btn)
        reg_ann_row.addWidget(self.reg_ann_load_btn)
        reg_ann_row.addWidget(self.reg_ann_status)
        reg_ann_row.addStretch()
        form.addRow("Regularization Annealing:", reg_ann_row)

        form.addRow("Harmonic Penalty (--harm):", self.expfact_penalty_spin)
        form.addRow("Replicates (--rep):", self.expfact_rep_spin)
        form.addRow("Number of Cores (--ncores):", self.expfact_ncores_spin)
        form.addRow("Output File Prefix (--out):", self.expfact_out_edit)

        # N-terminal exclusion radio buttons
        self.n_term_exclude_1_radio = QRadioButton("Exclude 1st amino acid (standard)")
        self.n_term_exclude_2_radio = QRadioButton("Exclude 1st and 2nd amino acids")
        self.n_term_exclude_1_radio.setChecked(True)  # Default to 1

        n_term_layout = QVBoxLayout()
        n_term_layout.addWidget(self.n_term_exclude_1_radio)
        n_term_layout.addWidget(self.n_term_exclude_2_radio)
        form.addRow("N-terminal Exclusion (--n-term-exclude):", n_term_layout)

        # Peptide exclusion button and status label
        self.peptide_exclusion_btn = QPushButton("Select Peptides to Exclude...")
        self.peptide_exclusion_btn.clicked.connect(self._open_peptide_exclusion_dialog)
        form.addRow("Peptide Exclusion:", self.peptide_exclusion_btn)

        self.peptide_exclusion_label = QLabel("All peptides are included by default.")
        form.addRow("", self.peptide_exclusion_label)

        return group

    def _create_bx_group(self):
        """Creates the 'Back-Exchange Correction' group box."""
        group = QGroupBox("Back-Exchange Correction")
        form = QFormLayout(group)

        # --- Enable toggle (no tooltip) ---
        self.bx_enable_cb = QCheckBox("Enable BX correction (--bx-correct)")
        form.addRow(self.bx_enable_cb)

        # --- Absolute uptake, no BX term (mutually exclusive with the above) ---
        self.absolute_uptake_cb = QCheckBox(
            "No BX correction, fit absolute uptake in Da (--absolute-uptake)"
        )
        self.absolute_uptake_cb.setToolTip(
            "Use with raw-Da input when no fully deuterated control exists.\n"
            "The forward model becomes Eq. (7) with tau = 0, so label lost to\n"
            "back-exchange is absorbed into the protection factors and lnP is\n"
            "biased upward. Prefer BX correction where a control is available."
        )
        self.absolute_uptake_cb.toggled.connect(self._on_absolute_uptake_toggled)
        form.addRow(self.absolute_uptake_cb)

        # --- Strategy: 2 options ---
        self.bx_mode_combo = QComboBox()
        self.bx_mode_combo.addItems([
            "Based on MaxD",
            "No MaxD (joint fit)",
        ])
        form.addRow("Strategy (--bx-mode):", self.bx_mode_combo)

        # --- MaxD source sub-section (only shown for "Based on MaxD") ---
        self._bx_maxd_source_widget = QWidget()
        src_layout = QVBoxLayout(self._bx_maxd_source_widget)
        src_layout.setContentsMargins(0, 2, 0, 2)
        src_layout.setSpacing(4)

        self.bx_maxd_last_tp_radio = QRadioButton("Use last timepoint of dexp as MaxD substitute")
        self.bx_maxd_file_radio = QRadioButton("Use MaxD file (.mxd):")
        self.bx_maxd_last_tp_radio.setChecked(True)

        hb_mxd = QHBoxLayout()
        hb_mxd.setContentsMargins(20, 0, 0, 0)
        self.bx_maxd_edit = QLineEdit()
        self.bx_maxd_edit.setPlaceholderText("One absolute-uptake (Da) value per peptide")
        self.bx_maxd_edit.setEnabled(False)
        self.bx_maxd_browse_btn = QPushButton("Browse...")
        self.bx_maxd_browse_btn.setEnabled(False)
        self.bx_maxd_browse_btn.clicked.connect(self._browse_maxd_file)
        hb_mxd.addWidget(self.bx_maxd_edit)
        hb_mxd.addWidget(self.bx_maxd_browse_btn)

        src_layout.addWidget(self.bx_maxd_last_tp_radio)
        src_layout.addWidget(self.bx_maxd_file_radio)
        src_layout.addLayout(hb_mxd)

        self.bx_maxd_file_radio.toggled.connect(self.bx_maxd_edit.setEnabled)
        self.bx_maxd_file_radio.toggled.connect(self.bx_maxd_browse_btn.setEnabled)
        self.bx_maxd_last_tp_radio.toggled.connect(self._update_bx_status_label)
        self.bx_maxd_file_radio.toggled.connect(self._update_bx_status_label)

        form.addRow("MaxD Source:", self._bx_maxd_source_widget)

        # --- Quench conditions (no tooltips) ---
        self.bx_quench_ph_spin = QDoubleSpinBox()
        self.bx_quench_ph_spin.setRange(0.0, 14.0)
        self.bx_quench_ph_spin.setDecimals(2)
        self.bx_quench_ph_spin.setSingleStep(0.1)
        self.bx_quench_ph_spin.setValue(2.5)
        form.addRow("Quench pH (--quench-ph):", self.bx_quench_ph_spin)

        self.bx_quench_temp_spin = QDoubleSpinBox()
        self.bx_quench_temp_spin.setRange(0.0, 500.0)
        self.bx_quench_temp_spin.setDecimals(2)
        self.bx_quench_temp_spin.setSingleStep(0.5)
        self.bx_quench_temp_spin.setValue(273.15)
        self.bx_quench_temp_spin.setSuffix(" K")
        form.addRow("Quench Temperature (--quench-temp):", self.bx_quench_temp_spin)

        # --- Tau bounds ---
        self.bx_tau_lower_spin = QDoubleSpinBox()
        self.bx_tau_lower_spin.setDecimals(1)
        self.bx_tau_lower_spin.setRange(0.1, 60.0)
        self.bx_tau_lower_spin.setSingleStep(0.5)
        self.bx_tau_lower_spin.setValue(3.0)
        self.bx_tau_lower_spin.setSuffix(" min")
        form.addRow("τ lower bound (--tau-lower):", self.bx_tau_lower_spin)

        self.bx_tau_upper_spin = QDoubleSpinBox()
        self.bx_tau_upper_spin.setDecimals(1)
        self.bx_tau_upper_spin.setRange(1.0, 600.0)
        self.bx_tau_upper_spin.setSingleStep(1.0)
        self.bx_tau_upper_spin.setValue(15.0)
        self.bx_tau_upper_spin.setSuffix(" min")
        form.addRow("τ upper bound (--tau-upper):", self.bx_tau_upper_spin)

        # --- Joint-mode option: drop last timepoint ---
        self.bx_joint_drop_last_cb = QCheckBox("Drop last timepoint from fit (--bx-joint-drop-last)")
        self.bx_joint_drop_last_cb.setVisible(False)
        form.addRow(self.bx_joint_drop_last_cb)

        # --- Status label ---
        self.bx_status_label = QLabel()
        self.bx_status_label.setWordWrap(True)
        self.bx_status_label.setStyleSheet("color: gray; font-style: italic;")
        form.addRow("", self.bx_status_label)

        # --- Wire up signals ---
        self.bx_enable_cb.toggled.connect(self._on_bx_enable_toggled)
        self.bx_mode_combo.currentIndexChanged.connect(self._on_bx_mode_changed)
        self.bx_joint_drop_last_cb.toggled.connect(self._update_bx_status_label)
        self._on_bx_enable_toggled(False)

        return group

    def _on_bx_enable_toggled(self, on: bool) -> None:
        """Enable/disable BX child controls; force norm_method when enabling."""
        for w in (
            self.bx_mode_combo,
            self._bx_maxd_source_widget,
            self.bx_quench_ph_spin,
            self.bx_quench_temp_spin,
            self.bx_tau_lower_spin,
            self.bx_tau_upper_spin,
            self.bx_joint_drop_last_cb,
        ):
            w.setEnabled(on)

        if hasattr(self, "dynamix_norm_combo"):
            model = self.dynamix_norm_combo.model()
            if on:
                self.dynamix_norm_combo.setCurrentIndex(2)
                for i in [0, 1]:
                    item = model.item(i)
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEnabled)
            else:
                for i in [0, 1]:
                    item = model.item(i)
                    item.setFlags(
                        item.flags() | Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                    )

        if hasattr(self, "absolute_uptake_cb"):
            if on and self.absolute_uptake_cb.isChecked():
                self.absolute_uptake_cb.setChecked(False)
            self.absolute_uptake_cb.setEnabled(not on)

        self._on_bx_mode_changed(self.bx_mode_combo.currentIndex())

    def _on_absolute_uptake_toggled(self, on: bool) -> None:
        """Absolute-uptake mode: mutually exclusive with BX, and requires raw Da."""
        if on and self.bx_enable_cb.isChecked():
            self.bx_enable_cb.setChecked(False)
        self.bx_enable_cb.setEnabled(not on)

        if hasattr(self, "dynamix_norm_combo"):
            model = self.dynamix_norm_combo.model()
            if on:
                self.dynamix_norm_combo.setCurrentIndex(2)
                for i in [0, 1]:
                    item = model.item(i)
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEnabled)
            elif not self.bx_enable_cb.isChecked():
                for i in [0, 1]:
                    item = model.item(i)
                    item.setFlags(
                        item.flags() | Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                    )
        self._update_bx_status_label()

    def _on_bx_mode_changed(self, idx: int) -> None:
        """Show/hide MaxD source section and joint-mode options based on selected strategy."""
        self._bx_maxd_source_widget.setVisible(idx == 0)
        self.bx_joint_drop_last_cb.setVisible(idx == 1)
        self._update_bx_status_label()

    def _update_bx_status_label(self) -> None:
        """Refresh the context-sensitive info label below the BX controls."""
        if not self.bx_enable_cb.isChecked():
            if getattr(self, "absolute_uptake_cb", None) and self.absolute_uptake_cb.isChecked():
                self.bx_status_label.setText(
                    "Absolute-uptake mode: --norm_method forced to 3 (raw Da), cost in "
                    "Da\u00b2. Back-exchange is not modelled, so lnP is biased upward."
                )
            else:
                self.bx_status_label.setText(
                    "When enabled: DynamX --norm_method is forced to 3 (raw Da); "
                    "outputs include .tau and .bx_pct."
                )
            return
        idx = self.bx_mode_combo.currentIndex()
        if idx == 1:
            drop = self.bx_joint_drop_last_cb.isChecked()
            self.bx_status_label.setText(
                "Fits per-peptide tau simultaneously with lnP. "
                "No MaxD needed; outputs include .tau and .bx_pct."
                + (" Last timepoint excluded from fit." if drop else "")
            )
        elif self.bx_maxd_file_radio.isChecked():
            self.bx_status_label.setText(
                "Solves tau per peptide from the .mxd file before fitting lnP. "
                "Most accurate when a fully-deuterated control is available."
            )
        else:
            self.bx_status_label.setText(
                "Uses the last labeled timepoint as an approximate MaxD substitute. "
                "Overestimates tau for highly-protected peptides."
            )

    def _browse_maxd_file(self) -> None:
        """Open file browser filtered to .mxd files."""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select MaxD File", "",
            "MaxD Files (*.mxd);;All Files (*)",
        )
        if file_path:
            self.bx_maxd_edit.setText(file_path)

    def _create_init_group(self):
        """Creates the 'Initialization' group box."""
        group = QGroupBox("Initialization")
        form = QFormLayout(group)

        self.expfact_pfact_cb = QCheckBox("Enable Initial Pfact File")
        self.expfact_pfact_edit = QLineEdit()
        self.expfact_pfact_edit.setEnabled(False)
        self.pfact_browse_btn = QPushButton("Browse...")
        self.pfact_browse_btn.setEnabled(False)
        self.expfact_pfact_cb.toggled.connect(self.expfact_pfact_edit.setEnabled)
        self.expfact_pfact_cb.toggled.connect(self.pfact_browse_btn.setEnabled)
        self.pfact_browse_btn.clicked.connect(lambda: self.main_window._browse_file(self.expfact_pfact_edit, "Pfact File"))
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.expfact_pfact_edit)
        hb_pfact.addWidget(self.pfact_browse_btn)
        form.addRow(self.expfact_pfact_cb, hb_pfact)

        # Perturbation options (only enabled when pfact file is enabled)
        self.expfact_perturb_cb = QCheckBox("Enable Perturbation (±std around initial values)")
        self.expfact_perturb_cb.setEnabled(False)
        self.expfact_perturb_cb.setChecked(False)

        self.expfact_perturb_std_spin = QDoubleSpinBox()
        self.expfact_perturb_std_spin.setRange(0.01, 10.0)
        self.expfact_perturb_std_spin.setDecimals(2)
        self.expfact_perturb_std_spin.setSingleStep(0.1)
        self.expfact_perturb_std_spin.setValue(1.0)
        self.expfact_perturb_std_spin.setEnabled(False)

        self.expfact_perturb_dist_combo = QComboBox()
        self.expfact_perturb_dist_combo.addItems(["normal", "uniform"])
        self.expfact_perturb_dist_combo.setCurrentText("normal")
        self.expfact_perturb_dist_combo.setEnabled(False)

        # Connect pfact checkbox to enable/disable perturbation checkbox
        self.expfact_pfact_cb.toggled.connect(self._update_perturb_enabled)
        # Connect perturbation checkbox to enable/disable std and dist controls
        self.expfact_perturb_cb.toggled.connect(self.expfact_perturb_std_spin.setEnabled)
        self.expfact_perturb_cb.toggled.connect(self.expfact_perturb_dist_combo.setEnabled)

        perturb_layout = QHBoxLayout()
        perturb_layout.addWidget(QLabel("Std:"))
        perturb_layout.addWidget(self.expfact_perturb_std_spin)
        perturb_layout.addWidget(QLabel("Distribution:"))
        perturb_layout.addWidget(self.expfact_perturb_dist_combo)
        form.addRow(self.expfact_perturb_cb, perturb_layout)

        self.expfact_rand_cb = QCheckBox("Enable Random Search")
        self.expfact_rand_cb.setChecked(False)
        self.expfact_rand_spin = QSpinBox()
        self.expfact_rand_spin.setRange(0, 100000)
        self.expfact_rand_spin.setValue(1000)
        self.expfact_rand_spin.setEnabled(False)
        self.expfact_rand_cb.toggled.connect(self.expfact_rand_spin.setEnabled)
        self.expfact_rand_cb.toggled.connect(self._update_init_mutual_exclusion)
        form.addRow(self.expfact_rand_cb, self.expfact_rand_spin)
        return group

    def _update_perturb_enabled(self, pfact_enabled):
        """Enable/disable perturbation controls based on pfact checkbox state."""
        self.expfact_perturb_cb.setEnabled(pfact_enabled)
        if not pfact_enabled:
            self.expfact_perturb_cb.setChecked(False)
            self.expfact_perturb_std_spin.setEnabled(False)
            self.expfact_perturb_dist_combo.setEnabled(False)
        # Update mutual exclusion
        self._update_init_mutual_exclusion()

    def _update_init_mutual_exclusion(self):
        """Ensure pfact file and random search are mutually exclusive."""
        pfact_checked = self.expfact_pfact_cb.isChecked()
        rand_checked = self.expfact_rand_cb.isChecked()

        # If pfact is checked, disable random search
        if pfact_checked:
            self.expfact_rand_cb.setEnabled(False)
            self.expfact_rand_cb.setChecked(False)
            self.expfact_rand_spin.setEnabled(False)
        else:
            self.expfact_rand_cb.setEnabled(True)

        # If random search is checked, disable pfact
        if rand_checked:
            self.expfact_pfact_cb.setEnabled(False)
            self.expfact_pfact_cb.setChecked(False)
            self.expfact_pfact_edit.setEnabled(False)
            self.pfact_browse_btn.setEnabled(False)
        else:
            self.expfact_pfact_cb.setEnabled(True)

    def _create_optimizer_group(self):
        """Creates the 'Optimizer Backend' group box."""
        group = QGroupBox("Optimizer Backend")
        scipy_form = QFormLayout(group)

        self.scipy_method_combo = QComboBox()
        self.scipy_method_combo.addItems(["trust-constr", "L-BFGS-B", "Powell"])
        self.scipy_method_combo.setCurrentText(settings.default_optimizer)
        scipy_form.addRow("Optimizer Method:", self.scipy_method_combo)

        self.expfact_tol_spin = QDoubleSpinBox()
        self.expfact_tol_spin.setDecimals(10)
        self.expfact_tol_spin.setSingleStep(1e-9)
        self.expfact_tol_spin.setValue(1e-10)
        scipy_form.addRow("Tolerance (--tol):", self.expfact_tol_spin)

        self.scipy_method_combo.currentTextChanged.connect(self._update_tolerance_default)
        # Update tolerance to match the default optimizer from settings
        self._update_tolerance_default(settings.default_optimizer)
        return group

    def _update_tolerance_default(self, method):
        """Updates tolerance default value based on selected optimizer method."""
        if method == "L-BFGS-B":
            self.expfact_tol_spin.setValue(1e-6)
        elif method == "trust-constr":
            self.expfact_tol_spin.setValue(1e-10)
        elif method == "Powell":
            self.expfact_tol_spin.setValue(0)

    def on_settings_changed(self):
        """Handle settings changes - update default optimizer and tolerance."""
        new_optimizer = settings.default_optimizer
        self.scipy_method_combo.setCurrentText(new_optimizer)
        self._update_tolerance_default(new_optimizer)

    def _open_peptide_exclusion_dialog(self):
        """Open dialog to select peptides to exclude from fitting."""
        import sys
        from pathlib import Path

        # Add python directory to path for imports
        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

        from read import read_assignments, read_seq
        from widgets.peptide_exclusion_dialog import PeptideExclusionDialog
        from PyQt6.QtWidgets import QDialog

        # Check if assignments file is specified
        ass_file = self.expfact_ass_edit.text().strip()
        if not ass_file:
            QMessageBox.warning(
                self,
                "No Assignments File",
                "Please select an assignments file first."
            )
            return

        # Read assignments file
        try:
            assignments = read_assignments(ass_file)
        except Exception as e:
            QMessageBox.warning(
                self,
                "Error Reading Assignments",
                f"Could not read assignments file:\n{e}"
            )
            return

        # Read sequence file (optional, for displaying peptide sequences)
        sequence = None
        seq_file = self.expfact_seq_edit.text().strip()
        if seq_file:
            try:
                sequence = read_seq(seq_file)
            except Exception:
                pass  # Continue without sequence display

        # Convert assignments to list of tuples (index, start, end)
        peptides = [(int(a[0]), int(a[1]), int(a[2])) for a in assignments]

        # Open dialog
        dialog = PeptideExclusionDialog(peptides, sequence, self)
        dialog.set_excluded(self.excluded_peptide_indices)  # Restore previous selection

        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.excluded_peptide_indices = dialog.get_excluded_indices()
            self._update_exclusion_label()

    def _update_exclusion_label(self):
        """Update the label showing current peptide exclusion status."""
        if self.excluded_peptide_indices:
            count = len(self.excluded_peptide_indices)
            # Show first few indices, truncate if too many
            if count <= 5:
                indices_str = ", ".join(str(i) for i in self.excluded_peptide_indices)
            else:
                indices_str = ", ".join(str(i) for i in self.excluded_peptide_indices[:5]) + "..."
            self.peptide_exclusion_label.setText(
                f"Excluding {count} peptide(s): [{indices_str}]"
            )
        else:
            self.peptide_exclusion_label.setText("All peptides included")

    def _load_settings_file(self):
        """Open a file dialog to load a _settings.txt file and populate the form."""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Load Settings File", "",
            "Settings Files (*_settings.txt);;All Files (*)"
        )
        if not file_path:
            return

        import sys
        from pathlib import Path

        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

        from read import read_fitting_settings

        try:
            config = read_fitting_settings(file_path)
        except Exception as e:
            QMessageBox.warning(
                self, "Error Loading Settings",
                f"Could not parse settings file:\n{e}"
            )
            return

        self._populate_from_config(config)

    def _populate_from_config(self, config):
        """Populate all form widgets from a config dict returned by read_fitting_settings()."""
        # --- Input files (DynamX vs legacy .dexp+.ass) ---
        if config.get("dynamix_file"):
            self.dynamix_mode_radio.setChecked(True)
            self.dynamix_csv_edit.setText(config["dynamix_file"])
            self._load_dynamix_states(config["dynamix_file"])
            if config.get("dynamix_state"):
                idx = self.dynamix_state_combo.findText(config["dynamix_state"])
                if idx >= 0:
                    self.dynamix_state_combo.setCurrentIndex(idx)
            norm_method = config.get("dynamix_norm_method")
            if norm_method in ("1", "2", "3"):
                self.dynamix_norm_combo.setCurrentIndex(int(norm_method) - 1)
            if config.get("dynamix_d2o_perc") is not None:
                self.dynamix_d2o_spin.setValue(config["dynamix_d2o_perc"])
            if config.get("dynamix_input_time_unit"):
                idx = self.dynamix_time_unit_combo.findText(config["dynamix_input_time_unit"])
                if idx >= 0:
                    self.dynamix_time_unit_combo.setCurrentIndex(idx)
        elif config.get("dexp_file"):
            self.legacy_mode_radio.setChecked(True)
            self.expfact_dexp_edit.setText(config["dexp_file"])
            self._on_dexp_path_changed()

        if config.get("assignments"):
            self.expfact_ass_edit.setText(config["assignments"])
        if config.get("sequence_file"):
            self.expfact_seq_edit.setText(config["sequence_file"])

        weights_file = config.get("weights_file")
        self.expfact_weights_cb.setChecked(bool(weights_file))
        if weights_file:
            self.expfact_weights_edit.setText(weights_file)

        # --- General settings ---
        if config.get("output"):
            self.expfact_out_edit.setText(config["output"])
        if config.get("temperature") is not None:
            self.expfact_temp_spin.setValue(config["temperature"])
        if config.get("pH") is not None:
            self.expfact_ph_spin.setValue(config["pH"])
        if config.get("harmonic_factor") is not None:
            self.expfact_penalty_spin.setValue(config["harmonic_factor"])
        if config.get("n_rep") is not None:
            self.expfact_rep_spin.setValue(config["n_rep"])
        if config.get("n_cores") is not None:
            self.expfact_ncores_spin.setValue(config["n_cores"])

        # N-terminal exclusion
        n_term = config.get("n_term_exclude", 1)
        if n_term == 2:
            self.n_term_exclude_2_radio.setChecked(True)
        else:
            self.n_term_exclude_1_radio.setChecked(True)

        # Excluded peptides
        exclude_str = config.get("exclude")
        if exclude_str:
            self.excluded_peptide_indices = [int(x) for x in exclude_str.split(",")]
            self._update_exclusion_label()
        else:
            self.excluded_peptide_indices = []
            self._update_exclusion_label()

        # --- Initialization (mutual exclusion: reset both first) ---
        self.expfact_pfact_cb.setChecked(False)
        self.expfact_rand_cb.setChecked(False)

        pfact_file = config.get("pfact")
        rand_steps = config.get("random_search_steps", 0)

        if pfact_file:
            self.expfact_pfact_cb.setChecked(True)
            self.expfact_pfact_edit.setText(pfact_file)
            # Perturbation
            if config.get("perturb_std") is not None:
                self.expfact_perturb_cb.setChecked(True)
                self.expfact_perturb_std_spin.setValue(config["perturb_std"])
                if config.get("perturb_dist"):
                    self.expfact_perturb_dist_combo.setCurrentText(config["perturb_dist"])
            else:
                self.expfact_perturb_cb.setChecked(False)
        elif rand_steps > 0:
            self.expfact_rand_cb.setChecked(True)
            self.expfact_rand_spin.setValue(rand_steps)

        # --- Optimizer backend ---
        if config.get("method"):
            self.scipy_method_combo.setCurrentText(config["method"])
        if config.get("tolerance") is not None:
            self.expfact_tol_spin.setValue(config["tolerance"])

        # --- Back-exchange correction ---
        self.absolute_uptake_cb.setChecked(bool(config.get("absolute_uptake")))
        self.bx_enable_cb.setChecked(bool(config.get("bx_correct")))
        if config.get("bx_correct"):
            bx_mode = config.get("bx_mode")
            self.bx_mode_combo.setCurrentIndex(1 if bx_mode == "joint" else 0)
            maxd_file = config.get("maxd_file")
            if maxd_file:
                self.bx_maxd_file_radio.setChecked(True)
                self.bx_maxd_edit.setText(maxd_file)
            else:
                self.bx_maxd_last_tp_radio.setChecked(True)
            if config.get("quench_pH") is not None:
                self.bx_quench_ph_spin.setValue(config["quench_pH"])
            if config.get("quench_temp") is not None:
                self.bx_quench_temp_spin.setValue(config["quench_temp"])
            if config.get("tau_lower") is not None:
                self.bx_tau_lower_spin.setValue(config["tau_lower"] * 60.0)
            if config.get("tau_upper") is not None:
                self.bx_tau_upper_spin.setValue(config["tau_upper"] * 60.0)
            if bx_mode == "joint":
                self.bx_joint_drop_last_cb.setChecked(bool(config.get("bx_joint_drop_last")))

    def _on_reg_ann_toggled(self, checked: bool):
        """Enable/disable annealing buttons and fade out controlled widgets."""
        self.reg_ann_btn.setEnabled(checked)
        self.reg_ann_load_btn.setEnabled(checked)
        self.reg_ann_status.setEnabled(checked)
        self.expfact_penalty_spin.setEnabled(not checked)
        self.expfact_rep_spin.setEnabled(not checked)
        self.init_group.setEnabled(not checked)

    def _open_reg_annealing_dialog(self):
        """Open the Regularization Annealing configuration dialog."""
        from widgets.regularization_annealing_dialog import RegularizationAnnealingDialog
        dlg = RegularizationAnnealingDialog(parent=self)
        if dlg.exec() and self._anneal_config_path:
            self.reg_ann_status.setText(Path(self._anneal_config_path).name)

    def _load_anneal_config(self):
        """Browse for an existing annealing config JSON file."""
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Annealing Config", str(Path(self._anneal_config_path).parent)
            if self._anneal_config_path else "",
            "JSON Files (*.json)"
        )
        if path:
            self._anneal_config_path = path
            self.reg_ann_status.setText(Path(path).name)

    def _run_expfact_fitting(self):
        """Gathers settings and tells the main window to run the script."""
        n_term_exclude = 1 if self.n_term_exclude_1_radio.isChecked() else 2
        use_dynamix = self.dynamix_mode_radio.isChecked()

        if use_dynamix:
            # --- DynamX mode validation ---
            missing = []
            if not self.dynamix_csv_edit.text().strip():
                missing.append("DynamX CSV file")
            if not self.expfact_seq_edit.text().strip():
                missing.append("Sequence file")
            if not self.expfact_out_edit.text().strip():
                missing.append("Output Prefix")
            if missing:
                QMessageBox.warning(self, "Input Error", "Missing required fields: " + ", ".join(missing))
                return

            norm_idx = self.dynamix_norm_combo.currentIndex()
            norm_method = str(norm_idx + 1)  # "1", "2", or "3"

            args = [
                "--dynamix", self.dynamix_csv_edit.text().strip(),
                "--norm_method", norm_method,
                "--input_time_unit", self.dynamix_time_unit_combo.currentText(),
                "--seq", self.expfact_seq_edit.text().strip(),
            ]
            selected_state = self.dynamix_state_combo.currentText().strip()
            if selected_state:
                args.extend(["--state", selected_state])
            if norm_method == "1":
                args.extend(["--d2o_perc", str(self.dynamix_d2o_spin.value())])
        else:
            # --- Legacy mode validation ---
            if not all([self.expfact_dexp_edit.text(), self.expfact_ass_edit.text(),
                        self.expfact_seq_edit.text(), self.expfact_out_edit.text()]):
                QMessageBox.warning(self, "Input Error", "Dexp, Assignments, Sequence, and Output Prefix are required.")
                return

            args = [
                "--dexp", self.expfact_dexp_edit.text(),
                "--ass", self.expfact_ass_edit.text(),
                "--seq", self.expfact_seq_edit.text(),
            ]

        kint_ref = settings.kint_reference

        # Common args for both modes
        args.extend([
            "--temp", str(self.expfact_temp_spin.value()),
            "--pH", str(self.expfact_ph_spin.value()),
            "--harm", f"{self.expfact_penalty_spin.value():.10e}",
            "--rep", str(self.expfact_rep_spin.value()),
            "--ncores", str(self.expfact_ncores_spin.value()),
            "--out", self.expfact_out_edit.text(),
            "--n-term-exclude", str(n_term_exclude),
            "--kint-reference", kint_ref,
        ])

        if self.expfact_pfact_cb.isChecked() and self.expfact_pfact_edit.text():
            args.extend(["--pfact", self.expfact_pfact_edit.text()])
            if self.expfact_perturb_cb.isChecked():
                args.extend(["--perturb-std", str(self.expfact_perturb_std_spin.value())])
                args.extend(["--perturb-dist", self.expfact_perturb_dist_combo.currentText()])

        if self.expfact_rand_cb.isChecked():
            args.extend(["--rand", str(self.expfact_rand_spin.value())])

        if self.expfact_weights_cb.isChecked() and self.expfact_weights_edit.text().strip():
            args.extend(["--weights", self.expfact_weights_edit.text().strip()])

        # Add excluded peptides if any
        if self.excluded_peptide_indices:
            exclude_str = ",".join(str(i) for i in self.excluded_peptide_indices)
            args.extend(["--exclude", exclude_str])

        args.extend(["--method", self.scipy_method_combo.currentText()])
        args.extend(["--tol", f"{self.expfact_tol_spin.value():.1e}"])

        # Add bounds from settings
        args.extend(["--lower-bound", str(settings.pfact_lower_bound)])
        args.extend(["--upper-bound", str(settings.pfact_upper_bound)])

        # Regularization annealing: add --anneal-config if enabled
        if self.reg_ann_cb.isChecked():
            if not self._anneal_config_path:
                QMessageBox.warning(self, "Annealing Not Configured",
                                    "Please click 'Configure' to set up annealing stages first.")
                return
            args.extend(["--anneal-config", self._anneal_config_path])

        # --- Back-Exchange correction args ---
        if self.absolute_uptake_cb.isChecked():
            # Absolute-Da fit with no back-exchange term: requires raw-Da input.
            if use_dynamix:
                if "--norm_method" in args:
                    i = args.index("--norm_method")
                    args[i + 1] = "3"
                if "--d2o_perc" in args:
                    i = args.index("--d2o_perc")
                    del args[i:i + 2]
            args.append("--absolute-uptake")

        if self.bx_enable_cb.isChecked():
            mode_idx = self.bx_mode_combo.currentIndex()  # 0=Based on MaxD, 1=No MaxD

            joint_drop_last = False
            if mode_idx == 0:  # Based on MaxD
                bx_mode = "maxd"
                if self.bx_maxd_file_radio.isChecked():
                    maxd_path = self.bx_maxd_edit.text().strip()
                    if not maxd_path:
                        QMessageBox.warning(
                            self, "MaxD File Required",
                            "You selected 'Use MaxD file' but no file was provided.\n\n"
                            "Please browse for a .mxd file or switch to "
                            "'Use last timepoint' mode."
                        )
                        return
                else:
                    maxd_path = ""
            else:  # No MaxD — joint fit
                bx_mode = "joint"
                maxd_path = ""
                joint_drop_last = self.bx_joint_drop_last_cb.isChecked()

            # norm_method is already forced to 3 by the GUI, but ensure it in args too.
            if use_dynamix and "--norm_method" in args:
                i = args.index("--norm_method")
                args[i + 1] = "3"
            if use_dynamix and "--d2o_perc" in args:
                i = args.index("--d2o_perc")
                del args[i:i + 2]

            args.extend([
                "--bx-correct",
                "--bx-mode", bx_mode,
                "--quench-ph", f"{self.bx_quench_ph_spin.value():.4f}",
                "--quench-temp", f"{self.bx_quench_temp_spin.value():.4f}",
                "--tau-lower", f"{self.bx_tau_lower_spin.value() / 60.0:.6f}",
                "--tau-upper", f"{self.bx_tau_upper_spin.value() / 60.0:.6f}",
            ])
            if maxd_path:
                args.extend(["--maxd", maxd_path])
            if joint_drop_last:
                args.append("--bx-joint-drop-last")

        self.main_window._run_script("exPfact.py", args)
