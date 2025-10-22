"""
ExPfact Suite GUI - Matplotlib Canvas Widget

This module provides MplCanvas, a custom PyQt6 widget for embedding
Matplotlib plots within the application. It encapsulates a Matplotlib
Figure and FigureCanvasQTAgg, making it easy to integrate plotting
capabilities into any part of the GUI.
"""

import matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

# Set the backend for Matplotlib to QtAgg for integration with PyQt.
matplotlib.use('QtAgg')

class MplCanvas(FigureCanvas):
    """
    A custom Matplotlib canvas widget for PyQt6.

    Inherits from FigureCanvasQTAgg to provide a canvas for displaying
    Matplotlib figures.
    """
    def __init__(self, parent=None, width=5, height=4, dpi=100):
        """
        Initializes the canvas.

        Args:
            parent (QWidget, optional): The parent widget. Defaults to None.
            width (int, optional): The width of the figure in inches. Defaults to 5.
            height (int, optional): The height of the figure in inches. Defaults to 4.
            dpi (int, optional): The resolution of the figure in dots per inch. Defaults to 100.
        """
        self.fig = Figure(figsize=(width, height), dpi=dpi)
        self.axes = self.fig.add_subplot(111)
        super(MplCanvas, self).__init__(self.fig)