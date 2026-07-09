"""
ExPfact Suite GUI - MD to Pfact Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'MD to Pfact' tab. It allows users to
    calculate protection factors from Molecular Dynamics (MD) trajectories.
    The tab includes input fields for PDB and DCD files, parameter controls,
    and an embedded Matplotlib canvas to visualize the calculated <ln(P)>
    values per residue.

Inputs:
    PDB/DCD trajectory file paths and calculation parameters (beta_c,
    beta_h, etc.) entered in the tab's forms.

Outputs:
    Launches the corresponding python/ script as a subprocess via the main
    window's _run_script(), and renders the resulting per-residue <ln(P)>
    values on an embedded MplCanvas.
"""
import numpy as np
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QScrollArea
)
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.ticker import MaxNLocator

from widgets.mpl_canvas import MplCanvas

class MD2PfactTab(QWidget):
    """
    A QWidget that provides the UI for calculating protection factors from MD data.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.md_plot_line = None
        self.md_plot_data = None
        self._setup_ui()
        # Connect to the main window's signal for receiving JSON data
        self.main_window.processFinishedWithJson.connect(self.update_plot)

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        content = QWidget()
        main_layout = QVBoxLayout(content)
        form_layout = QFormLayout()

        self.md2pfact_pdb_edit = QLineEdit()
        hb_pdb = QHBoxLayout()
        hb_pdb.addWidget(self.md2pfact_pdb_edit)
        hb_pdb.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.md2pfact_pdb_edit, "PDB File")))
        form_layout.addRow("PDB File (--pdb):", hb_pdb)

        self.md2pfact_dcd_edit = QLineEdit()
        hb_dcd = QHBoxLayout()
        hb_dcd.addWidget(self.md2pfact_dcd_edit)
        hb_dcd.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.md2pfact_dcd_edit, "DCD File")))
        form_layout.addRow("DCD File (--dcd):", hb_dcd)

        self.md2pfact_bc_spin = QDoubleSpinBox()
        self.md2pfact_bc_spin.setValue(0.35)
        form_layout.addRow("Beta_c (--bc):", self.md2pfact_bc_spin)
        self.md2pfact_bh_spin = QDoubleSpinBox()
        self.md2pfact_bh_spin.setValue(2.00)
        form_layout.addRow("Beta_h (--bh):", self.md2pfact_bh_spin)

        self.md2pfact_step_spin = QSpinBox()
        self.md2pfact_step_spin.setRange(1, 100000)
        self.md2pfact_step_spin.setValue(100)
        form_layout.addRow("Step (--step):", self.md2pfact_step_spin)

        self.md2pfact_out_edit = QLineEdit("md_pfact_results")
        form_layout.addRow("Output Prefix (--out):", self.md2pfact_out_edit)

        main_layout.addLayout(form_layout)

        run_button = QPushButton("Calculate Pfactors from MD")
        run_button.setObjectName("run_button_md2pfact")
        run_button.clicked.connect(self._run_md2pfact)
        main_layout.addWidget(run_button)

        self._setup_plot_area(main_layout)
        scroll.setWidget(content)
        outer.addWidget(scroll)

    def _setup_plot_area(self, parent_layout):
        """Creates and adds the Matplotlib canvas and toolbar."""
        self.md_plot_canvas = MplCanvas(self, width=5, height=4, dpi=100)
        toolbar = NavigationToolbar(self.md_plot_canvas, self)
        self.md_annot = self.md_plot_canvas.axes.annotate(
            "", xy=(0,0), xytext=(20,20), textcoords="offset points",
            bbox=dict(boxstyle="round", fc="w"),
            arrowprops=dict(arrowstyle="->")
        )
        self.md_annot.set_visible(False)
        self.md_plot_canvas.fig.canvas.mpl_connect("motion_notify_event", self._on_hover_md_plot)
        parent_layout.addWidget(toolbar)
        parent_layout.addWidget(self.md_plot_canvas)

    def _run_md2pfact(self):
        """Gathers settings and tells the main window to run the script."""
        args = [
            "--pdb", self.md2pfact_pdb_edit.text(),
            "--dcd", self.md2pfact_dcd_edit.text(),
            "--out", self.md2pfact_out_edit.text(),
            "--bc", str(self.md2pfact_bc_spin.value()),
            "--bh", str(self.md2pfact_bh_spin.value()),
            "--step", str(self.md2pfact_step_spin.value()),
            "--json-output"
        ]
        # Reset the plot area before running the script
        self.md_plot_canvas.axes.cla()
        self.md_plot_canvas.axes.set_xlabel("Residue Index", fontsize=12)
        self.md_plot_canvas.axes.set_ylabel("<ln(P)>", fontsize=12)
        self.md_plot_canvas.axes.set_title("Ready to plot results...", fontsize=12)
        self.md_plot_line = None
        self.md_plot_data = None
        self.md_plot_canvas.draw()
        self.main_window._run_script("MD2Pfact.py", args)

    def update_plot(self, data):
        """
        Updates the plot with new data received from a completed process.
        Checks if the data is relevant to this tab before plotting.
        """
        # Check for keys specific to MD2Pfact.py's JSON output
        if "residues" in data and "p_avg" in data and "p_std" in data:
            residues = np.array(data["residues"])
            p_avg = np.array(data["p_avg"])
            p_std = np.array(data["p_std"])
            ax = self.md_plot_canvas.axes
            ax.cla()
            errorbar_container = ax.errorbar(
                residues, p_avg, p_std, fmt='o-',
                color='black', capsize=2, picker=5
            )
            self.md_plot_line = errorbar_container[0]
            self.md_plot_data = (residues, p_avg, p_std)
            ax.set_title(f"Protection Factors from {data.get('dcd_filename', 'trajectory')}", fontsize=12)
            ax.set_xlabel("Residue Index", fontsize=12)
            ax.set_ylabel("<ln(P)>", fontsize=12)
            ax.set_ylim(-1, 21)
            ax.grid(True, linestyle='--', alpha=0.7)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            self.md_plot_canvas.fig.tight_layout()
            self.md_plot_canvas.draw()

    def _update_md_annotation(self, ind):
        """Updates the annotation text and position based on hover event."""
        pos = self.md_plot_line.get_xydata()[ind["ind"][0]]
        self.md_annot.set_visible(True)
        self.md_annot.xy = pos
        # Find the index in our original data array to get the std dev
        residue_idx_index = np.where(self.md_plot_data[0] == pos[0])[0][0]
        text = f"Residue: {int(pos[0])+1}\n<ln(P)>: {pos[1]:.3f}\nStdDev: {self.md_plot_data[2][residue_idx_index]:.3f}"
        self.md_annot.set_text(text)

    def _on_hover_md_plot(self, event):
        """Handles mouse hover events on the plot canvas."""
        if self.md_plot_line is None:
            return
        vis = self.md_annot.get_visible()
        if event.inaxes == self.md_plot_canvas.axes:
            cont, ind = self.md_plot_line.contains(event)
            if cont:
                self._update_md_annotation(ind)
                self.md_plot_canvas.draw_idle()
            else:
                if vis:
                    self.md_annot.set_visible(False)
                    self.md_plot_canvas.draw_idle()