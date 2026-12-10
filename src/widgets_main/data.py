# Copyright Michka Popoff (2011-2014) michkapopoff@gmail.com
# Copyright Antoine Dujardin (2016-2017) toine.dujardin@gmail.com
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

"""
First tab of the PYAF software. Is created in the MainWindow class in main.py.

Allows the user to display the list of the files he loaded and to have an
overview of the informations contained in the different files.

"""

from .. import widgets_list
from .. import shared
import os
from .. import experiment
from .. import consts
from qtpy import QtCore, QtGui, QtWidgets
from ..tools import gui_tools
from ..tools import misc_tools
from ..tools import math_tools
from ..tools import curve_tools
from ..tools import plant_tools
from ..tools import events_refresher
from ..utils import meshgrid_menu
from ..tools.gui_tools import PYAFInput
from ..widgets_main.subwidgets.curve_selector import ResultsSelectorWidget
from ..widgets_main.subwidgets.plot_selector import PlotSelectorWidget
from ..widgets_main.subwidgets.curve_sorting import CurveSortingWidget
from ..tools.gui_tools import PYAFButton
from ..plots.PYAFPlot import PYAFPlot, fit_map_width
from ..tools.PYAFWidget import PYAFWidget
from ..widgets.progressbar import Progressbar


# File types with the time plots (deflection and z position vs time)
JPK_FILE_TYPES = consts.TIMED_FILE_TYPES


class DataWidget(PYAFWidget):
    """Init the DataWidget UI.

    The two main plots (meshgrid and curve) are defined here.
    The list of loaded files is created with the create_list method.
    """

    def __init__(self, parent):
        super().__init__(parent, "widget_data")

        self.list_boxes = None
        self.container = None
        self.list_sel_styles = None
        self.list_unsel_styles = None

        self.smallfont = QtWidgets.QApplication.font()
        self.smallfont.setPointSize(gui_tools.small_size(12))
        self.smallfontbold = QtWidgets.QApplication.font()
        self.smallfontbold.setPointSize(gui_tools.small_size(12))
        self.smallfontbold.setBold(True)

        self.VL = QtWidgets.QVBoxLayout()

        # List with the files -------------------------------------------------
        self.VL_list = QtWidgets.QVBoxLayout()

        self.list_widget = QtWidgets.QScrollArea()
        # One list: border and background of the style sheets (fileList)
        self.list_widget.setObjectName("fileList")
        # Once clicked, the arrow keys up and down change the file (see
        # eventFilter); a click on the map gives them back to the map
        self.list_widget.setFocusPolicy(QtCore.Qt.ClickFocus)
        self.list_widget.installEventFilter(self)
        self.list_widget.setWidgetResizable(True)
        self.list_widget.setSizePolicy(QtWidgets.QSizePolicy.Minimum,
                                       QtWidgets.QSizePolicy.Expanding)

        pol = QtCore.Qt.ScrollBarAlwaysOff
        self.list_widget.setHorizontalScrollBarPolicy(pol)
        self.create_new_list()

        self.HL_files_options = QtWidgets.QHBoxLayout()
        label = "Rename"
        self.BT_add_files = PYAFButton(self, "add_files", "+", size=50)
        self.BT_remove_file = PYAFButton(self, "remove_file", "-", size=50)
        self.BT_rename_file = PYAFButton(self, "rename_file", label, size=80)
        self.BT_copy_file = PYAFButton(self, "copy_file", "Copy", size=80)
        self.HL_files_options.addWidget(self.BT_add_files)
        self.HL_files_options.addWidget(self.BT_remove_file)
        self.HL_files_options.addWidget(self.BT_rename_file)
        self.HL_files_options.addWidget(self.BT_copy_file)

        self.VL_list.addWidget(self.list_widget)
        self.VL_list.addLayout(self.HL_files_options)

        self.GL_data = QtWidgets.QGridLayout()

        # General information -------------------------------------------------
        self.box_info1 = QtWidgets.QGroupBox("File parameters")
        # At least 550 px wide, and as wide as possible: the calibration box
        # is on the right edge of the window
        self.box_info1.setFixedHeight(229)
        self.box_info1.setMinimumWidth(550)
        self.box_info1.setSizePolicy(QtWidgets.QSizePolicy.Expanding,
                                     QtWidgets.QSizePolicy.Fixed)
        self.HL_box_info = QtWidgets.QHBoxLayout()
        self.VL_box_info1 = QtWidgets.QVBoxLayout()
        self.VL_box_info2 = QtWidgets.QVBoxLayout()
        self.LB_microscope_name = QtWidgets.QLabel()
        self.LB_scanner_file = QtWidgets.QLabel()
        self.LB_version = QtWidgets.QLabel()
        self.VL_box_info1.addWidget(self.LB_microscope_name)
        self.VL_box_info1.addWidget(self.LB_scanner_file)
        self.VL_box_info1.addWidget(self.LB_version)

        self.LB_scan_size = QtWidgets.QLabel()
        self.LB_nbr_points = QtWidgets.QLabel()
        self.LB_ramp_size = QtWidgets.QLabel()
        self.LB_nbr_points_approach = QtWidgets.QLabel()
        self.LB_nbr_points_retraction = QtWidgets.QLabel()
        self.LB_ramp_size = QtWidgets.QLabel()
        self.VL_box_info1.addWidget(self.LB_scan_size)
        self.VL_box_info1.addWidget(self.LB_nbr_points)
        self.VL_box_info1.addWidget(self.LB_ramp_size)
        self.VL_box_info1.addWidget(self.LB_nbr_points_approach)
        self.VL_box_info1.addWidget(self.LB_nbr_points_retraction)
        # Setpoint in the first column: one line less in the second one
        self.LB_trig_threshold = QtWidgets.QLabel()
        self.VL_box_info1.addWidget(self.LB_trig_threshold)
        self.LB_trig_threshold.mousePressEvent = lambda event: \
            self.button_clicked("thresh_units")

        self.LB_scan_angle = QtWidgets.QLabel()
        self.LB_frame_direction = QtWidgets.QLabel()
        self.LB_xy_closed_loop = QtWidgets.QLabel()

        self.LB_z_closed_loop = QtWidgets.QLabel()
        self.LB_scan_rate = QtWidgets.QLabel()
        self.LB_fwd_scan_velocity = QtWidgets.QLabel()
        self.LB_rev_scan_velocity = QtWidgets.QLabel()
        self.LB_retracted_delay = QtWidgets.QLabel()
        self.LB_extended_delay = QtWidgets.QLabel()
        self.VL_box_info2.addWidget(self.LB_scan_angle)
        self.VL_box_info2.addWidget(self.LB_frame_direction)
        self.VL_box_info2.addWidget(self.LB_xy_closed_loop)
        self.VL_box_info2.addWidget(self.LB_z_closed_loop)
        self.VL_box_info2.addWidget(self.LB_scan_rate)
        self.VL_box_info2.addWidget(self.LB_fwd_scan_velocity)
        self.VL_box_info2.addWidget(self.LB_rev_scan_velocity)
        self.VL_box_info2.addWidget(self.LB_retracted_delay)
        self.VL_box_info2.addWidget(self.LB_extended_delay)

        self.VL_box_info1.addStretch(1)
        self.VL_box_info2.addStretch(1)

        self.HL_box_info.addLayout(self.VL_box_info1)
        self.HL_box_info.addLayout(self.VL_box_info2)

        self.box_info1.setLayout(self.HL_box_info)
        # The labels have a small font (set in update_GUI), the title keeps
        # the same font as the other boxes

        # Cantilever & Microscope ---------------------------------------------
        self.box_cantilever = QtWidgets.QGroupBox("Calibration")
        self.box_cantilever.setFixedSize(350, 229)

        self.IN_spring_constant = PYAFInput(
            self, "spring_constant", "Spring constant [N/m]", 90)
        self.IN_defl_sens = PYAFInput(
            self, "defl_sens", "Deflection sensitivity [nm/V]", 90)
        self.IN_temp = PYAFInput(
            self, "input_temp", "Temperature [°C]", 90)
        # A spring constant of 0 is refused
        self.IN_spring_constant.input.setValidator(misc_tools.validator("PF"))
        self.IN_defl_sens.input.setValidator(misc_tools.validator("UF"))
        self.IN_temp.input.setValidator(misc_tools.validator("UF"))

        self.IN_spring_constant.label.mousePressEvent = \
            lambda event: self.change_info_type("spring")
        self.IN_defl_sens.label.mousePressEvent = \
            lambda event: self.change_info_type("defl")
        self.IN_temp.label.mousePressEvent = \
            lambda event: self.change_info_type("temp")

        # Add event filters to watch clicks on the inputs
        # See the eventFilter() method below
        self.IN_spring_constant.input.installEventFilter(self)
        self.IN_defl_sens.input.installEventFilter(self)
        self.IN_temp.input.installEventFilter(self)

        self.BT_apply_on_all = PYAFButton(self, "apply_on_all", "Apply on all", size=100)
        self.BT_reset = PYAFButton(self, "reset", "Reset", size=100)
        self.BT_reset_all = PYAFButton(self, "reset_all", "Reset all", size=100)

        self.gridLayout = QtWidgets.QGridLayout()
        self.gridLayout.addWidget(self.IN_spring_constant, 0, 0, 1, 3)
        self.gridLayout.addWidget(self.IN_defl_sens, 1, 0, 1, 3)
        self.gridLayout.addWidget(self.IN_temp, 2, 0, 1, 3)
        self.gridLayout.addWidget(self.BT_reset, 3, 0)
        self.gridLayout.addWidget(self.BT_apply_on_all, 3, 1)
        self.gridLayout.addWidget(self.BT_reset_all, 3, 2)

        self.VL_box_cantilever = QtWidgets.QVBoxLayout()
        self.VL_box_cantilever.addLayout(self.gridLayout)
        self.VL_box_cantilever.addStretch(1)

        self.box_cantilever.setLayout(self.VL_box_cantilever)

        name = "widget_curve_selector_data"
        self.curve_selector = ResultsSelectorWidget(self, name)
        # self.curve_selector is added to the layout in update_widget()

        # Meshgrid
        self.mesh_size = [350, 350]
        self.canvas_mesh = QtWidgets.QWidget()
        sizes = [self.mesh_size[0] / 72.0, self.mesh_size[1] / 72.0, 72.0]
        self.meshgrid = PYAFPlot(
            self, "meshgrid_data", self.canvas_mesh, sizes)
        self.meshgrid.mpl_connect("button_press_event", self.mesh_press)
        self.meshgrid.tab_id = 0

        # Curve
        self.curve_size = [490, 350]
        sizes = [self.curve_size[0] / 72.0, self.curve_size[1] / 72.0, 72.0]
        # The time plots (curve_1 and curve_2) are only available for the
        # files with a time (JPK, Nanoscope), but are always created: the
        # files can be of different
        # types (see update_plot_selector)
        self.canvas_stack = QtWidgets.QStackedWidget()
        self.canvas_curve = QtWidgets.QWidget()
        self.canvas_curve_a = QtWidgets.QWidget()
        self.canvas_curve_b = QtWidgets.QWidget()
        self.canvas_curve_force = QtWidgets.QWidget()
        self.curve = PYAFPlot(self, "curve_data", self.canvas_curve, sizes)
        # Force vs distance: to check the deflection sensitivity on glass
        self.curve_3 = PYAFPlot(self, "curve_datac", self.canvas_curve_force,
                                sizes)
        self.curve_1 = PYAFPlot(self, "curve_dataa", self.canvas_curve_a, sizes)
        self.curve_2 = PYAFPlot(self, "curve_datab", self.canvas_curve_b, sizes)

        # Same order as the plot selector
        self.canvas_stack.addWidget(self.curve)
        self.canvas_stack.addWidget(self.curve_3)
        self.canvas_stack.addWidget(self.curve_1)
        self.canvas_stack.addWidget(self.curve_2)

        pol = QtWidgets.QSizePolicy.Minimum
        sizePolicy = QtWidgets.QSizePolicy(pol, pol)
        self.curve.setSizePolicy(sizePolicy)
        self.curve_1.setSizePolicy(sizePolicy)
        self.curve_2.setSizePolicy(sizePolicy)
        self.curve_3.setSizePolicy(sizePolicy)
        self.canvas_stack.setSizePolicy(sizePolicy)
        self.canvas_mesh.setSizePolicy(sizePolicy)
        # The map takes the free width first, up to its maximum width (see
        # fit_map_width)
        self.meshgrid.setSizePolicy(QtWidgets.QSizePolicy.Expanding, pol)
        self.meshgrid.setMaximumWidth(self.mesh_size[0])

        name = "widget_plot_selector_data"
        self.plot_selector = PlotSelectorWidget(self, name)

        # Curve of the map (maps only) and plot displayed
        self.box_navigation = QtWidgets.QGroupBox("Navigation")
        self.HL_navigation = QtWidgets.QHBoxLayout()
        self.HL_navigation.setContentsMargins(6, 2, 6, 4)
        self.HL_navigation.setSpacing(22)
        self.HL_navigation.addStretch(1)
        self.HL_navigation.addWidget(self.plot_selector)
        self.HL_navigation.addStretch(1)
        self.box_navigation.setLayout(self.HL_navigation)
        # As wide as the file parameters above
        self.box_navigation.setSizePolicy(QtWidgets.QSizePolicy.Expanding,
                                          QtWidgets.QSizePolicy.Fixed)

        # Good and bad curves
        self.curve_sorting = CurveSortingWidget(self)
        # As wide as the calibration above, both wider if the buttons need
        # it (larger fonts)
        width = max(self.box_cantilever.width(),
                    self.curve_sorting.sizeHint().width())
        self.box_cantilever.setFixedWidth(width)
        self.curve_sorting.set_width(width)
        # The sorting box has two rows of buttons, the navigation one: the
        # second row takes its height from the calibration box (empty at
        # the bottom), the file parameters and the navigation keep theirs.
        # Both columns end at the same height
        sorting = self.curve_sorting.sizeHint().height()
        navigation = sorting - self.curve_sorting.row_height()
        self.box_navigation.setFixedHeight(navigation)
        self.curve_sorting.setFixedHeight(sorting)
        calibration = max(self.box_cantilever.minimumSizeHint().height(),
                          self.box_info1.maximumHeight() + navigation -
                          sorting)
        self.box_cantilever.setFixedHeight(calibration)
        self.box_info1.setFixedHeight(calibration + sorting - navigation)

        # File parameters and navigation on the left, as wide as possible;
        # calibration and sorting on the right edge of the window, above
        # the map and the curve
        self.VL_boxes_left = QtWidgets.QVBoxLayout()
        self.VL_boxes_left.addWidget(self.box_info1)
        self.VL_boxes_left.addWidget(self.box_navigation)
        self.VL_boxes_right = QtWidgets.QVBoxLayout()
        self.VL_boxes_right.addWidget(self.box_cantilever)
        self.VL_boxes_right.addWidget(self.curve_sorting)
        self.HL_boxes = QtWidgets.QHBoxLayout()
        self.HL_boxes.addLayout(self.VL_boxes_left)
        self.HL_boxes.addLayout(self.VL_boxes_right)

        self.GL_data.addLayout(self.HL_boxes, 0, 0, 1, 2)
        self.GL_data.addWidget(self.meshgrid, 3, 0)
        self.GL_data.addWidget(self.canvas_stack, 3, 1)

        self.box_files = QtWidgets.QGroupBox("File list")
        self.box_files.setLayout(self.VL_list)

        self.HL = QtWidgets.QHBoxLayout()
        self.HL.addWidget(self.box_files)
        self.HL.addLayout(self.GL_data)

        self.VL.addLayout(self.HL)

        self.setLayout(self.VL)

        self.update_widget()

    def eventFilter(self, obj, event):
        """Listens to the events.

        Triggers an update of the info fields when clicking in the input field
        for the spring constant, deflection sensitivity or temperature.

        In the file list (once clicked), the arrow keys up and down change
        the file, left and right the curve of the map.
        """
        if obj is self.list_widget and \
                event.type() == QtCore.QEvent.KeyPress:
            key = event.key()
            if key in (QtCore.Qt.Key_Up, QtCore.Qt.Key_Down):
                self.step_file(-1 if key == QtCore.Qt.Key_Up else 1)
                return True
            if key in (QtCore.Qt.Key_Left, QtCore.Qt.Key_Right):
                widgets_list.widget_main.change_curve_by_key(
                    "left" if key == QtCore.Qt.Key_Left else "right")
                return True

        # Check if its a click
        if event.type() == QtCore.QEvent.MouseButtonPress:
            # Check if it's a click on an input field
            if self.IN_spring_constant.input == obj:
                self.change_info_type("spring")

            elif self.IN_defl_sens.input == obj:
                self.change_info_type("defl")

            elif self.IN_temp.input == obj:
                self.change_info_type("temp")

        # Just do the default
        return super().eventFilter(obj, event)

    def create_new_list(self):
        """Create a new list with the files on the right of the data tab."""
        self.container = QtWidgets.QFrame()
        # Transparent: the background of the list (see fileList)
        self.container.setObjectName("fileListContent")

        # Reset list of boxes
        self.list_boxes = []

        # Set a new layout
        self.layout = QtWidgets.QVBoxLayout(self.container)
        self.layout.setContentsMargins(0, 0, 0, 0)

        # Add the widgets to the QScrollArea
        for i in range(len(shared.exp.list)):
            box = gui_tools.BoxData(i)
            self.list_boxes.append(box)
            self.layout.addWidget(box)

        self.layout.addStretch(1)
        self.list_widget.setWidget(self.container)

    def update_widget(self):
        """Update the widget."""
        data = shared.exp.list[shared.exp.id_selected]

        # For single files don't display the curve selector
        if data.is_single:
            self.curve_selector.setParent(None)
        else:
            if self.HL_navigation.indexOf(self.curve_selector) == -1:
                self.HL_navigation.insertWidget(1, self.curve_selector)
            self.curve_selector.update_widget()

        # Update the labels
        text = "Microscope : " + str(data.microscope_name)
        self.LB_microscope_name.setText(text)
        # Nanoscope: configuration file of the scanner; JPK: cantilever
        if data.file_type in JPK_FILE_TYPES:
            text = "Probe : " + str(data.probe)
        else:
            text = "Config. file : " + str(data.scanner_file)
        self.LB_scanner_file.setText(text)
        text = "Software version : " + str(data.version)
        self.LB_version.setText(text)

        x = str(round(data.scan_size_x / 1000.0, 4))
        y = str(round(data.scan_size_y / 1000.0, 4))
        self.LB_scan_size.setText("Scan size : " + x + " x " + y + " \u03bcm")
        self.LB_scan_size.setToolTip("")
        if data.is_single:
            # Position of the curve on a loaded map (plant cells)
            on_map = plant_tools.map_of_curve(data)
            if on_map is not None:
                index, map_data, position = on_map
                self.LB_scan_size.setText(
                    "On map : file " + str(index + 1) + ", pixel (" +
                    str(position["i"] + 1) + ", " + str(position["j"] + 1) +
                    ")")
                self.LB_scan_size.setToolTip(
                    map_data.filename + "\nx = %.2f µm, y = %.2f µm" % (
                        position["x"] / 1000.0, position["y"] / 1000.0))
        self.LB_nbr_points.setText("XY samples : "
                                   + str(data.nbr_pixels_x)
                                   + " x " + str(data.nbr_pixels_y))
        r_size = str(round(data.ramp_size / 1000.0, 4))
        self.LB_ramp_size.setText("Ramp size : " + r_size + " \u03bcm")
        self.LB_nbr_points_approach.setText(
            "Nbr. points approach : " +
            str(data.nbr_points_per_curve_approach) + " points")
        self.LB_nbr_points_retraction.setText(
            "Nbr. points retraction : " +
            str(data.nbr_points_per_curve_retraction) + " points")

        if data.is_single:
            self.LB_scan_angle.setText("Scan Angle : None")
        else:
            self.LB_scan_angle.setText(
                "Scan Angle : " + str(data.scan_angle) + "")
        self.LB_frame_direction.setText(
            "Scan direction : " + str(data.frame_direction))
        self.LB_xy_closed_loop.setText(
            "XY Closed Loop: " + str(data.xy_closed_loop))
        self.LB_z_closed_loop.setText(
            "Z Closed Loop : " + str(data.z_closed_loop))
        self.LB_scan_rate.setText(
            "Scan rate : {:.3f} Hz".format(data.scan_rate))
        app_vel = f"{data.approach_velocity / 1000.0:.2f}"
        ret_vel = f"{data.retraction_velocity / 1000.0:.2f}"
        self.LB_fwd_scan_velocity.setText(f"Forward velocity : {app_vel} μm/s")
        self.LB_rev_scan_velocity.setText(f"Retrace velocity : {ret_vel} μm/s")

        if data.retracted_delay is not None:
            # JPK QI files don't have these values
            val = data.retracted_delay
            text = "Retracted delay : {:.1f} ms".format(val * 1000.0)
            self.LB_retracted_delay.setText(text)
            val = data.extended_delay
            if val is None:
                text = "Extended delay : None"
            else:
                text = "Extended delay : {:.1f} ms".format(val * 1000.0)
            self.LB_extended_delay.setText(text)
        else:
            self.LB_retracted_delay.setText("Retracted delay : None")
            self.LB_extended_delay.setText("Extended delay : None")

        self.IN_spring_constant.changeValue(
            misc_tools.format_number(data.spring_constant * 1e9))
        self.IN_defl_sens.changeValue(round(data.deflection_sensitivity, 2))
        self.IN_temp.changeValue(
            misc_tools.format_number(data.temperature - 273.15))

        self.update_GUI("all")

        # If there is only one file in the list, disable the remove button
        if len(shared.exp.list) <= 1:
            self.BT_remove_file.setEnabled(False)

        # Always update the fonts
        self.setFont(self.smallfont)
        self.smallfont.setPixelSize(12)  # Set small font size
        self.LB_microscope_name.setFont(self.smallfont)
        self.LB_scanner_file.setFont(self.smallfont)
        self.LB_version.setFont(self.smallfont)
        self.LB_scan_size.setFont(self.smallfont)
        self.LB_nbr_points.setFont(self.smallfont)
        self.LB_ramp_size.setFont(self.smallfont)
        self.LB_nbr_points_approach.setFont(self.smallfont)
        self.LB_nbr_points_retraction.setFont(self.smallfont)
        self.LB_scan_angle.setFont(self.smallfont)
        self.LB_frame_direction.setFont(self.smallfont)
        self.LB_xy_closed_loop.setFont(self.smallfont)
        self.LB_z_closed_loop.setFont(self.smallfont)
        self.LB_scan_rate.setFont(self.smallfont)
        self.LB_fwd_scan_velocity.setFont(self.smallfont)
        self.LB_rev_scan_velocity.setFont(self.smallfont)
        self.LB_retracted_delay.setFont(self.smallfont)
        self.LB_extended_delay.setFont(self.smallfont)

        # Other widget updates
        self.IN_spring_constant.setFont(self.smallfont)
        self.IN_defl_sens.setFont(self.smallfont)
        self.IN_temp.setFont(self.smallfont)

        # Update the meshgrid
        self.update_plot_selector()
        self.meshgrid.update_plot()
        self.update_curves()

    def update_curves(self):
        """Update the curves (the time plots only for the files with a time)."""
        self.curve.update_plot()
        self.curve_3.update_plot()
        if self.has_time():
            self.curve_1.update_plot()
            self.curve_2.update_plot()
        # Mark of the curve displayed
        self.curve_sorting.update_widget()

    def has_time(self, data=None):
        """True for the files with the time plots (selected file by
        default): the JPK files (time of the file) and the Nanoscope files
        (time computed from the ramp, see curve_tools)."""
        if data is None:
            data = shared.exp.list[shared.exp.id_selected]
        if data.file_type in JPK_FILE_TYPES:
            return True
        return curve_tools.get_nanoscope_times(data, 2, 2) is not None

    def resizeEvent(self, event):
        """The map as wide as needed to be as tall as the curve (after the
        layout of the new size)."""
        super().resizeEvent(event)
        QtCore.QTimer.singleShot(0, self.fit_map_width)

    def fit_map_width(self):
        """Width of the map (see PYAFPlot.fit_map_width)."""
        if self.GL_data.indexOf(self.meshgrid) != -1:
            fit_map_width(self.meshgrid, self.canvas_stack, self.mesh_size[0])

    def update_plot_selector(self):
        """Display the selected plot. The time plots are only available for
        the files with a time (JPK, Nanoscope)."""
        selector = self.plot_selector
        selector.set_time_plots(self.has_time())
        index = selector.list_plot_types.currentIndex()
        self.canvas_stack.setCurrentIndex(index)

    def change_info_type(self, newtype):
        """Change the type of information which is selected.

        Can be : spring constant, deflection sensitivity or temperature.
        Values : newtype = "spring", "defl", "temp"
        """
        shared.exp.info_selected = newtype
        self.update_GUI("info_selected")

    def update_GUI(self, what):
        """Update the GUI."""
        data = shared.exp.current_data
        self.LB_trig_threshold.setFont(self.smallfont)
        self.smallfont.setPixelSize(12)  # Set small font size

        if what == "single_or_forcevolume" or what == "all":
            if data.is_single:
                self.meshgrid.setParent(None)
            else:
                self.GL_data.addWidget(self.meshgrid, 3, 0)
                QtCore.QTimer.singleShot(0, self.fit_map_width)

        if what == "info_selected" or what == "all":
            info = shared.exp.info_selected
            self.smallfontbold.setPixelSize(12)

            if info == "spring":
                self.IN_defl_sens.setFont(self.smallfont)
                self.IN_temp.setFont(self.smallfont)
                self.IN_spring_constant.label.setFont(self.smallfontbold)
            elif info == "defl":
                self.IN_spring_constant.setFont(self.smallfont)
                self.IN_temp.setFont(self.smallfont)
                self.IN_defl_sens.label.setFont(self.smallfontbold)
            elif info == "temp":
                self.IN_spring_constant.setFont(self.smallfont)
                self.IN_defl_sens.setFont(self.smallfont)
                self.IN_temp.label.setFont(self.smallfontbold)

            if data._spring_constant is None and info == "spring":
                self.BT_reset.setEnabled(False)
            if data._spring_constant is not None and info == "spring":
                self.BT_reset.setEnabled(True)

            if data._deflection_sensitivity is None and info == "defl":
                self.BT_reset.setEnabled(False)
            if data._deflection_sensitivity is not None and info == "defl":
                self.BT_reset.setEnabled(True)

            if data._temperature is None and info == "temp":
                self.BT_reset.setEnabled(False)
            elif data._temperature is not None and info == "temp":
                self.BT_reset.setEnabled(True)

        if what == "thresh_units" or what == "all":
            # Trigger threshold
            if data.trig_threshold:
                value = round(data.trig_threshold, 1)  # Is stored in V

                if shared.exp.infowidget_threshold_units == "V":
                    text = str(value) + " V"

                elif shared.exp.infowidget_threshold_units == "nm":
                    val = value * data.deflection_sensitivity
                    text = str(round(val, 2)) + " nm"

                elif shared.exp.infowidget_threshold_units == "nN":
                    val = value * data.deflection_sensitivity * \
                        data.spring_constant * 1e9
                    text = str(round(val, 4)) + " nN"

            else:
                text = str(None)

            self.LB_trig_threshold.setFont(self.smallfont)
            self.smallfont.setPixelSize(12)  # Set small font size
            self.LB_trig_threshold.setText("Setpoint (click to toggle) : " + text)


        if what == "list_widget" or what == "all":
            # Redefine all the stylesheets
            self.list_sel_styles = []
            self.list_unsel_styles = []
            for i in range(len(shared.exp.list)):
                color = " { background-color: #3b8eea; }"
                style = "QWidget#data_" + str(i) + color
                self.list_sel_styles.append(style)
                # Unselected: on the background of the list
                color = " { background-color: transparent; }"
                style = "QWidget#data_" + str(i) + color
                self.list_unsel_styles.append(style)

            # Update all the style sheets
            self.update_style_sheets()

    def update_style_sheets(self):
        """Update the stylesheets.

        Used for the boxes with the files in the file's list.
        """
        current_id = shared.exp.id_selected

        style = self.list_sel_styles[current_id]
        self.list_boxes[current_id].setStyleSheet(style)

        for i in range(len(shared.exp.list)):
            if i != current_id:
                self.list_boxes[i].setStyleSheet(self.list_unsel_styles[i])

    def step_file(self, step):
        """The previous (-1) or next (1) file of the list selected."""
        new_id = shared.exp.id_selected + step
        if not 0 <= new_id < len(shared.exp.list):
            return
        shared.exp.id_selected = new_id
        widgets_list.widget_main.file_changed("box")
        if new_id < len(self.list_boxes):
            self.list_widget.ensureWidgetVisible(self.list_boxes[new_id], 0,
                                                 0)

    def mesh_press(self, event):
        """Called when the meshgrid is clicked."""
        # The arrow keys move on the map again (not in the file list)
        if self.list_widget.hasFocus():
            self.parent.setFocus()
        if event.button == 1 and event.inaxes == self.meshgrid.canvas.axes:
            xpos, ypos = misc_tools.get_position_on_meshgrid(event)

            widgets_list.widget_main.change_curve(xpos, ypos)

        elif event.button == 3 and event.inaxes == self.meshgrid.canvas.axes:
            # Position of the mouse on screen (the matplotlib event position
            # is in physical pixels, twice the Qt pixels on Retina screens)
            pos = QtGui.QCursor.pos()
            meshgrid_menu.create_meshgrid_menu(self, "data", pos)

    def button_clicked(self, button):
        """Called when a button is clicked."""
        data = shared.exp.current_data
        no_update = False

        if button == "reset":
            if shared.exp.info_selected == "spring":
                data.spring_constant = None
                self.IN_spring_constant.changeValue(data.spring_constant)
                self.BT_reset.setEnabled(False)

            elif shared.exp.info_selected == "defl":
                data.deflection_sensitivity = None
                self.IN_defl_sens.changeValue(data.deflection_sensitivity)
                self.BT_reset.setEnabled(False)
                self.update_curves()

            elif shared.exp.info_selected == "temp":
                data.temperature = None

                self.IN_temp.changeValue(data.temperature)
                self.BT_reset.setEnabled(False)

        elif button == "thresh_units":
            if shared.exp.infowidget_threshold_units == "V":
                shared.exp.infowidget_threshold_units = "nm"

            elif shared.exp.infowidget_threshold_units == "nm":
                shared.exp.infowidget_threshold_units = "nN"

            elif shared.exp.infowidget_threshold_units == "nN":
                shared.exp.infowidget_threshold_units = "V"

            no_update = True
            self.update_GUI("thresh_units")

        elif button == "apply_on_all":
            # Copy the three calibration values of the current file to all
            # the other files (the exact values, not the rounded ones
            # displayed in the inputs). The getter returns the spring
            # constant in N/nm, the setter takes N/m.
            spring_constant = data.spring_constant * 1e9
            deflection_sensitivity = data.deflection_sensitivity
            temperature = data.temperature
            for other in shared.exp.list:
                if other is not data:
                    other.spring_constant = spring_constant
                    other.deflection_sensitivity = deflection_sensitivity
                    other.temperature = temperature

        elif button == "reset_all":
            # Reset the three calibration values of all the files
            for other in shared.exp.list:
                other.spring_constant = None
                other.deflection_sensitivity = None
                other.temperature = None

        elif button == "add_files":
            self.parent.load_more()

        elif button == "rename_file":
            newname, ok = QtWidgets.QInputDialog.getText(self,
                                                     "Input",
                                                     "Rename as : ",
                                                     QtWidgets.QLineEdit.Normal,
                                                     data.filename)
            if ok:
                if newname == data.filename:
                    text = "You should give another name to your copy !"
                    QtWidgets.QMessageBox.warning(self, "Error", text)
                else:
                    # Update the value
                    data.filename = str(newname)

                    # Update the GUI
                    index = shared.exp.id_selected
                    widgets_list.widget_main.update_names(force_id=index)

        elif button == "remove_file":
            # Due to caching in pytables, you will get some errors doing the
            # remove step. Flushing the file is not enough. Adding a print
            # statement here will do it, but this is not a real solution.
            # The best way is to close and to reopen the file.

            Progressbar()
            widgets_list.widget_progressbar.set_label("Removing ...")
            widgets_list.widget_progressbar.set_range(0, 10)

            # Close file (cleans up the nodes)
            shared.exp.temp_file.close_file()
            # Reopen temp_file and update values in exp
            shared.exp.temp_file.open_file()
            for unique_id in range(len(shared.exp.list)):
                shared.exp.list[unique_id].update()

            widgets_list.widget_progressbar.update()

            tfile = shared.exp.temp_file

            # The index of the item to be deleted
            index = shared.exp.current_data.unique_id
            # Remove node from temp file
            tfile.file.remove_node("/data/_" + str(index), recursive=True)

            widgets_list.widget_progressbar.update()

            list_of_changed_ids = []
            for i in range(index + 1, len(shared.exp.list), 1):
                # Rename nodes and set new unique ids
                tfile.file.rename_node("/data/_" + str(i), "_" + str(i - 1))
                ind = shared.exp.list[i].unique_id
                list_of_changed_ids.append([ind, ind - 1])
                shared.exp.list[i].unique_id = shared.exp.list[i].unique_id - 1

            widgets_list.widget_progressbar.update()

            # Flush file
            tfile.flush_file()

            # Delete the object
            del shared.exp.list[index]

            # If there is only one dataset remaining, disable the remove button
            if len(shared.exp.list) == 1:
                self.BT_remove_file.setEnabled(False)

            widgets_list.widget_progressbar.update()

            # Remove lines from results data tables and shared storage
            for i in range(len(shared.exp.results_list) - 1, -1, -1):
                if shared.exp.results_list[i].data_id == index:
                    del shared.exp.results_list[i]
                    # Values of the plots (computed when the plots tab was
                    # opened)
                    for values in (shared.single_data, shared.single_values):
                        if values is not None and i < len(values):
                            del values[i]
                    widgets_list.widget_results_single.tableWidget.removeRow(i)

            widgets_list.widget_progressbar.update()

            # The indices have to be shifted in the results_list
            for ids in list_of_changed_ids:
                for result in shared.exp.results_list:
                    if result.data_id == ids[0]:
                        result.data_id = ids[1]

            widgets_list.widget_progressbar.update()

            # Reorganize all the ids
            for i in range(len(shared.exp.results_list)):
                shared.exp.results_list[i].result_id = i

            widgets_list.widget_progressbar.update()

            # Close file (cleans up the nodes)
            shared.exp.temp_file.close_file()
            # Reopen temp_file and update values in exp
            shared.exp.temp_file.open_file()
            for unique_id in range(len(shared.exp.list)):
                shared.exp.list[unique_id].update()

            widgets_list.widget_progressbar.update()

            # Change value in the data choser (just go to file 0)
            shared.exp.id_selected = 0
            widgets_list.widget_results.list_exp.removeItem(index)
            widgets_list.widget_compute.list_exp2.removeItem(index)
            self.create_new_list()
            self.parent.file_changed("box")

            widgets_list.widget_progressbar.update()

            # Update the results
            widgets_list.widget_results_single.reset_table()
            widgets_list.widget_results_single.button_clicked("refresh_hist")
            # Perhaps there is nothing to display in the results, so we have
            # to grey out the tab
            self.parent.update_GUI("tabs")

            widgets_list.widget_progressbar.update()

            # Set this value to True. Will display a message before saving
            # telling the user saving could be slow. Then, PYAF will repack
            # the hdf5 temp file to remove definitively the dead nodes.
            shared.files_removed = True

            widgets_list.widget_progressbar.close()

        elif button == "copy_file":
            old_id = shared.exp.id_selected
            ids = []
            for dt in shared.exp.list:
                ids.append(dt.unique_id)
            new_id = max(ids) + 1

            if consts.UNIT_TESTING is False:
                newname, ok = QtWidgets.QInputDialog.getText(
                    self, "Input", "Copy as : ",
                    QtWidgets.QLineEdit.Normal, data.filename)
            else:
                # In case of unit testing just create an empty dataset
                ok = True
                newname = "test1"

            if ok:
                if newname == os.path.basename(str(data.filename)):
                    QtWidgets.QMessageBox.warning(
                        self,
                        "Error",
                        "You should give another name to your file !")
                else:
                    # The complete new name of the dataset (with path)
                    path = os.path.dirname(str(data.filename))
                    newname = str(path + newname)

                    # --- Copying ---

                    # Fill empty dataset
                    shared.exp.addData(newname, new_id)
                    newdata = shared.exp.list[new_id]
                    t_file = shared.exp.temp_file

                    # Copy the variables
                    for key in list(data.__dict__.keys()):
                        inlist = math_tools.in_list(data.dontsave, key)
                        if inlist is False and key != "dontsave":
                            misc_tools.setattr_special(newdata, key,
                                                       data.__dict__[key])
                    newdata.unique_id = new_id
                    newdata.filename = newname

                    # Create tables in temp file
                    t_file.create_storage_group(new_id)

                    # Create tables
                    t_file.create_data_tables(new_id)
                    t_file.create_tables_for_results(new_id, "all")

                    # Copy data
                    t_file.copy_data(data, old_id, new_id)

                    # Flush file
                    t_file.flush_file()

                    # Update the events array (with a progressbar)
                    events_refresher.update_events(data_id=new_id)

                    # Update the values in exp
                    newdata.update()

                    # Add a new result in the result's list
                    # (only if something has been computed)
                    if newdata.calculated:
                        experiment.add_result(new_id, newdata.filename)

                    # --- Displaying ---

                    # Select the new dataset
                    shared.exp.id_selected = new_id

                    # Select the new dataset
                    widg = widgets_list
                    name = str(os.path.basename(newname))
                    index = shared.exp.id_selected
                    widg.widget_results.list_exp.addItem(name)
                    widg.widget_results.list_exp.setCurrentIndex(index)
                    widg.widget_compute.list_exp2.addItem(name)
                    widg.widget_compute.list_exp2.setCurrentIndex(index)
                    self.create_new_list()
                    self.parent.file_changed("box")

                    # Scroll down to last position
                    pos = self.list_widget.verticalScrollBar().maximum()
                    self.list_widget.verticalScrollBar().setValue(pos)

                    # If there is more than one dataset we can delete it,
                    # so enable the button
                    if len(shared.exp.list) > 1:
                        self.BT_remove_file.setEnabled(True)

                    # Update the table with the data in the result's tab
                    widg.widget_results_single.reset_table()
                    widg.widget_results_single.button_clicked("refresh_hist")

        if not no_update:
            self.update_widget()

    def input_updated(self, field):
        """Called when an input field is updated."""
        data = shared.exp.current_data

        if field == "spring_constant":
            value = self.IN_spring_constant.get_str_value(True)
            # Compare strings, comparing floats won't work well ...
            if value != misc_tools.format_number(data.spring_constant * 1e9):
                data.spring_constant = float(value)
                self.update_GUI("info_selected")
                self.curve_3.update_plot()
                QtWidgets.QMessageBox.warning(
                    self,
                    "Info",
                    "You should recompute the results.")
        elif field == "defl_sens":
            value = self.IN_defl_sens.get_str_value(True)
            if value != str(round(data.deflection_sensitivity, 2)):
                data.deflection_sensitivity = float(value)
                self.update_GUI("info_selected")
                self.update_curves()
                QtWidgets.QMessageBox.warning(
                    self,
                    "Info",
                    "You should recompute the results.")
        elif field == "input_temp":
            value = self.IN_temp.get_str_value(True)
            # Compare with the displayed value (in degC)
            if value != misc_tools.format_number(data.temperature - 273.15):
                data.temperature = float(value) + 273.15
                self.update_GUI("info_selected")

        self.update_widget()
