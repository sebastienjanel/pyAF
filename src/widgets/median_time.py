# Copyright Sébastien Janel (2024- ) sebastien.janel@cnrs.fr
#
# This software is a computer program whose purpose is to analyze force curves
# recorded with an atomic force microscope.
#
# This software is governed by the CeCILL license under French law and
# abiding by the rules of distribution of free software. You can use, modify
# and/ or redistribute the software under the terms of the CeCILL license as
# circulated by CEA, CNRS and INRIA at the following URL
# "http://www.cecill.info".
#
# As a counterpart to the access to the source code and rights to copy,
# modify and redistribute granted by the license, users are provided only
# with a limited warranty and the software's author, the holder of the
# economic rights, and the successive licensors have only limited liability.
#
# In this respect, the user's attention is drawn to the risks associated
# with loading, using, modifying and/or developing or reproducing the
# software by the user in light of its specific status of free software,
# that may mean that it is complicated to manipulate, and that also
# therefore means that it is reserved for developers and experienced
# professionals having in-depth computer knowledge. Users are therefore
# encouraged to load and test the software's suitability as regards their
# requirements in conditions enabling the security of their systems and/or
# data to be ensured and, more generally, to use and operate it in the
# same conditions as regards security.
#
# The fact that you are presently reading this means that you have had
# knowledge of the CeCILL license and that you accept its terms.

"""Window of the median of each checked row of the Plots tab vs the start
time of its file (or vs the number of the file), to see a drift of the
instrument or a problem of calibration along an experiment."""

from qtpy import QtCore, QtGui, QtWidgets

from ..plots.PYAFPlot import PYAFPlot
from ..plots.results import median_time
from ..tools.gui_tools import PYAFComboBox
from ..tools.PYAFWidget import PYAFWidget

# Distance of the mouse to a point to show its tooltip [pixels]
TOOLTIP_DISTANCE = 8


class MedianTimeWidget(PYAFWidget):
    """Plot of the medians (see plots/results/median_time.py), updated with
    the Plots tab."""

    def __init__(self, parent):
        super().__init__(parent, "widget_median_time")
        self.setWindowTitle("Median vs time")

        self.canvas_resolution = self.parent.canvas_resolution
        self.canvas_size = [640, 380]

        # The plot fills the window (PYAFPlot redraws itself when resized)
        self.canvas = QtWidgets.QWidget()
        sizes = [self.canvas_size[0] / self.canvas_resolution,
                 self.canvas_size[1] / self.canvas_resolution,
                 self.canvas_resolution]
        self.MPL_canvas = PYAFPlot(self, "median_time", self.canvas, sizes)
        self.MPL_canvas.mpl_connect("button_press_event", self.canvas_press)
        self.MPL_canvas.mpl_connect("motion_notify_event", self.mouse_moved)

        x_mode, color_mode = median_time.options()
        self.list_x = PYAFComboBox(self, "x")
        for name in median_time.X_MODES:
            self.list_x.addItem(name)
        self.list_x.setCurrentIndex(median_time.X_MODES.index(x_mode))
        self.list_x.fit_to_contents()
        self.list_x.setToolTip(
            "File #: number of the file (order of the loading window)\n"
            "Elapsed time: since the start of the first map\n"
            "Clock time: start time of the maps (with the date when they "
            "span several days)\nThe start times are read in the headers "
            "of the files.")
        self.list_color = PYAFComboBox(self, "color")
        for name in median_time.COLOR_MODES:
            self.list_color.addItem(name)
        self.list_color.setCurrentIndex(
            median_time.COLOR_MODES.index(color_mode))
        self.list_color.fit_to_contents()
        self.list_color.setToolTip(
            "Colours of the replicates or of the conditions (Plots and "
            "Replicates tabs)")

        HL_options = QtWidgets.QHBoxLayout()
        HL_options.addWidget(QtWidgets.QLabel("x axis"))
        HL_options.addWidget(self.list_x)
        HL_options.addSpacing(16)
        HL_options.addWidget(QtWidgets.QLabel("Colour"))
        HL_options.addWidget(self.list_color)
        HL_options.addStretch(1)

        VL = QtWidgets.QVBoxLayout()
        VL.addWidget(self.MPL_canvas, 1)
        VL.addLayout(HL_options)
        self.setLayout(VL)
        self.setToolTip(
            "Median of each checked row of the Plots tab, with its "
            "quartiles (bar from Q1 to Q3),\nfor the result type, the "
            "log scale and the y range of the Plots tab.\nA trend along "
            "the experiment can be a drift of the instrument or a "
            "problem of calibration.")

        self.update_MPL()

    def list_updated(self, name):
        """x axis or colours changed."""
        settings = QtCore.QSettings()
        if name == "x":
            settings.setValue("MedianTimeX", self.list_x.currentText())
        else:
            settings.setValue("MedianTimeColor",
                              self.list_color.currentText())
        self.update_MPL()

    def update_MPL(self):
        """Redraw the plot."""
        self.MPL_canvas.update_plot()

    def update_widget(self):
        """The rows or the options of the Plots tab changed."""
        self.update_MPL()

    def mouse_moved(self, event):
        """Tooltip of the point under the mouse: file, start time, median,
        quartiles and number of values."""
        plot = self.MPL_canvas.canvas
        if event.inaxes is None or not getattr(plot, "tooltips", None):
            QtWidgets.QToolTip.hideText()
            return
        ratio = getattr(self.MPL_canvas, "device_pixel_ratio", 1) or 1
        best, text = None, None
        for x, y, tip in plot.tooltips:
            px, py = event.inaxes.transData.transform((x, y))
            distance = ((px - event.x) ** 2 + (py - event.y) ** 2) ** 0.5
            distance /= ratio
            if distance <= TOOLTIP_DISTANCE and \
                    (best is None or distance < best):
                best, text = distance, tip
        if text is None:
            QtWidgets.QToolTip.hideText()
        else:
            QtWidgets.QToolTip.showText(QtGui.QCursor.pos(), text,
                                        self.MPL_canvas)

    def canvas_press(self, event):
        """Right click: menu to open the figure in a separate window."""
        if event.button == 3:
            action = QtWidgets.QAction("Open figure", self)
            action.triggered.connect(
                lambda: PYAFPlot(self, "median_time"))
            menu = QtWidgets.QMenu()
            menu.addAction(action)
            menu.exec_(QtGui.QCursor.pos())
