"""
Peptide Exclusion Dialog for ExPfact Suite GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Provides a dialog for selecting which peptides to exclude from fitting.
    Users can visually select/deselect peptides via checkboxes in a table
    format (columns: N | Range | Length | Seq).

Inputs:
    Constructor arguments: list of (index, start, end) peptide tuples parsed
    from an assignments file, and an optional full protein sequence.

Outputs:
    The set of excluded/included peptide indices, retrieved by the caller
    (ExpfactTab) after the dialog is accepted.
"""

from PyQt6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QTableWidget, QTableWidgetItem,
    QPushButton, QLabel, QDialogButtonBox, QFrame, QHeaderView, QAbstractItemView
)
from PyQt6.QtCore import Qt
from typing import List, Tuple, Optional


class PeptideExclusionDialog(QDialog):
    """
    Dialog for selecting peptides to exclude from fitting.

    Displays a table of all peptides with checkboxes.
    Checked peptides are included; unchecked peptides are excluded.

    Table columns: N | Range | Length | Seq
    """

    def __init__(
        self,
        peptides: List[Tuple[int, int, int]],
        sequence: Optional[str] = None,
        parent=None
    ):
        """
        Initialize the peptide exclusion dialog.

        Parameters
        ----------
        peptides : List[Tuple[int, int, int]]
            List of (index, start, end) tuples from assignments file.
            Index is 1-based peptide number, start/end are residue positions.
        sequence : Optional[str]
            Full protein sequence for displaying peptide sequences.
            If None, peptides are displayed without sequence info.
        parent : QWidget, optional
            Parent widget.
        """
        super().__init__(parent)
        self.peptides = peptides
        self.sequence = sequence

        self._setup_ui()

    def _setup_ui(self):
        """Set up the dialog UI components."""
        self.setWindowTitle("Select Peptides to Exclude")
        self.setMinimumSize(550, 450)
        self.resize(650, 550)

        layout = QVBoxLayout(self)

        # Header with instructions and count
        header_label = QLabel(
            f"<b>{len(self.peptides)} peptides loaded.</b> "
            "Select peptides to include in fitting. Unchecked peptides will be excluded."
        )
        header_label.setWordWrap(True)
        layout.addWidget(header_label)

        # Select All / Deselect All buttons
        btn_layout = QHBoxLayout()
        select_all_btn = QPushButton("Select All")
        select_all_btn.clicked.connect(self._select_all)
        deselect_all_btn = QPushButton("Deselect All")
        deselect_all_btn.clicked.connect(self._deselect_all)
        btn_layout.addWidget(select_all_btn)
        btn_layout.addWidget(deselect_all_btn)
        btn_layout.addStretch()
        layout.addLayout(btn_layout)

        # Separator
        line = QFrame()
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFrameShadow(QFrame.Shadow.Sunken)
        layout.addWidget(line)

        # Create table
        self.table = QTableWidget()
        self.table.setColumnCount(4)
        self.table.setHorizontalHeaderLabels(["N", "Range", "Length", "Seq"])
        self.table.setRowCount(len(self.peptides))

        # Configure table behavior
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().setVisible(False)

        # Populate table
        for row, peptide in enumerate(self.peptides):
            idx, start, end = peptide
            length = end - start + 1

            # Get peptide sequence if available
            pep_seq = ""
            if self.sequence:
                try:
                    pep_seq = self.sequence[start - 1:end]
                except (IndexError, TypeError):
                    pep_seq = ""

            # Column 0: N (peptide index) with checkbox
            item_n = QTableWidgetItem(str(idx))
            item_n.setFlags(item_n.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item_n.setCheckState(Qt.CheckState.Checked)  # All included by default
            item_n.setData(Qt.ItemDataRole.UserRole, idx)  # Store index for retrieval
            self.table.setItem(row, 0, item_n)

            # Column 1: Range
            item_range = QTableWidgetItem(f"{start}-{end}")
            item_range.setFlags(item_range.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(row, 1, item_range)

            # Column 2: Length
            item_length = QTableWidgetItem(str(length))
            item_length.setFlags(item_length.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(row, 2, item_length)

            # Column 3: Seq
            item_seq = QTableWidgetItem(pep_seq)
            item_seq.setFlags(item_seq.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(row, 3, item_seq)

        # Configure column widths
        header = self.table.horizontalHeader()
        # Set fixed width for N column to accommodate checkbox + number (up to 3 digits)
        self.table.setColumnWidth(0, 70)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)  # N
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)  # Range
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)  # Length
        header.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)  # Seq

        layout.addWidget(self.table)

        # Note about exclusion
        note_label = QLabel(
            "<i>Note: Unchecked peptides will be excluded from the fitting process.</i>"
        )
        note_label.setWordWrap(True)
        layout.addWidget(note_label)

        # OK/Cancel buttons
        button_box = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        button_box.accepted.connect(self.accept)
        button_box.rejected.connect(self.reject)
        layout.addWidget(button_box)

    def _select_all(self):
        """Check all peptide rows."""
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item:
                item.setCheckState(Qt.CheckState.Checked)

    def _deselect_all(self):
        """Uncheck all peptide rows."""
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item:
                item.setCheckState(Qt.CheckState.Unchecked)

    def get_excluded_indices(self) -> List[int]:
        """
        Get list of excluded (unchecked) peptide indices.

        Returns
        -------
        List[int]
            List of 1-based peptide indices that are unchecked (excluded).
        """
        excluded = []
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item and item.checkState() == Qt.CheckState.Unchecked:
                idx = item.data(Qt.ItemDataRole.UserRole)
                excluded.append(idx)
        return sorted(excluded)

    def set_excluded(self, excluded_indices: List[int]):
        """
        Set which peptides should be unchecked (excluded).

        Parameters
        ----------
        excluded_indices : List[int]
            List of 1-based peptide indices to uncheck.
        """
        excluded_set = set(excluded_indices)
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item:
                idx = item.data(Qt.ItemDataRole.UserRole)
                if idx in excluded_set:
                    item.setCheckState(Qt.CheckState.Unchecked)
                else:
                    item.setCheckState(Qt.CheckState.Checked)
