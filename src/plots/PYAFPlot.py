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

"""Main plotting module, called from the GUI to display the data."""

from .. import shared
from .. import widgets_list
from ..tools import map_values
from ..tools import plant_tools
from qtpy import QtCore, QtWidgets
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
import matplotlib
from .plot_main import CURVE_MAP_TYPES, get_map_next_to_curve
from .plot_main import SMALL_MAP_LEFT, SMALL_MAP_RIGHT, SMALL_MAP_SHARE
from .meshgrids.piezo_meshgrid import PlotPiezoMeshGrid
from .meshgrids.topo_meshgrid import PlotTopoMeshGrid
from .meshgrids.stiffness_meshgrid import PlotStiffnessMeshGrid
from .meshgrids.stiffness_corr_meshgrid import PlotStiffnessCorrMeshGrid
from .meshgrids.stiffness_slice_meshgrid import PlotStiffnessSliceMeshGrid
from .meshgrids.stiffness_slice_corr_meshgrid import \
    PlotStiffnessSliceCorrMeshGrid
from .meshgrids.work_meshgrid import PlotWorkMeshGrid
from .meshgrids.visco_meshgrid import PlotViscoMeshGrid
from .meshgrids.microrheo_meshgrid import PlotMicrorheoMeshGrid
from .meshgrids.breakthrough_meshgrid import PlotBreakthroughMeshGrid
from .meshgrids.fit_quality_meshgrid import PlotFitQualityMeshGrid
from .meshgrids.rupture_force1_meshgrid import PlotRuptureForce1MeshGrid
from .meshgrids.rupture_force2_meshgrid import PlotRuptureForce2MeshGrid
from .meshgrids.events_per_curve_meshgrid import PlotEventsPerCurveMeshGrid
from .meshgrids.small_meshgrid import PlotSmallMeshGrid
from .meshgrids.small_meshgrid_compute import PlotSmallMeshGridCompute
from .meshgrids.flatten_meshgrid import PlotFlattenMeshGrid
from .meshgrids.empty_meshgrid import PlotEmptyMeshGrid
from .meshgrids.tilt_check import PlotTiltCheckMeshGrid
from .results.single import PlotSingleResults
from .results.groups import PlotGroupedResults
from .results.superplot import PlotSuperPlot
from .slices.plot_slices import PlotSlices
from .events_per_scan.plot_events_per_scan import PlotEventsPerScan
from .results.median_time import PlotMedianTime
from .results.tethers import PlotTethers
from .profiles.plot_profiles import PlotProfiles
from .curves.tilt_correction import PlotTiltPreview

# Data tab ====================================================================

from .curves.data.data import PlotDataCurve
from .curves.data.data_a import PlotDataCurveA
from .curves.data.data_b import PlotDataCurveB
from .curves.data.data_force import PlotDataCurveForce

# Compute tab =================================================================

# Stiffness
from .curves.compute.stiffness import ComputeStiffness
from .curves.compute.work_and_rupture_force import ComputeWorkAndRuptureForce

# Events
from .curves.compute.events_force_curve_kernel import ComputeEventsKernel
from .curves.compute.events_force_curve_msf import ComputeEventsMSF
from .curves.compute.events_detection_kernel import \
    ComputeEventsDetectionKernel
from .curves.compute.events_detection_msf import ComputeEventsDetectionMSF

# Loading rates
from .curves.compute.loading_rates import ComputeLoadingRates
from .curves.compute.breakthrough import ComputeBreakthrough

# Results tab =================================================================

# Deflection - extension
from .curves.results.defl_ext import ResultsDeflExt
# Force - extension
from .curves.results.force_ext import ResultsForceExt
# Force - distance
from .curves.results.force_dist import ResultsForceDist
# Indentation
from .curves.results.indentation import ResultsIndentation
# Residuals
from .curves.results.residuals import ResultsResiduals
from .curves.results.visco import ResultsVisco
from .curves.results.microrheology import ResultsMicrorheology
from .curves.results.brush import ResultsBrush
from .curves.results.plant import ResultsPlant

# Events
from .curves.results.force_events import ResultsForceEvents


params = {"legend.fontsize": 10}
matplotlib.rcParams.update(params)


class PYAFPlot(FigureCanvasQTAgg):
    """Canvas widget for the plots."""

    def __init__(self, parent, plot_type, canvas=None, sizes=None,
                 save_path=None, noborder=False, data_id=None, min_size=None):
        """Create the canvas widget.

        If the canvas argument is None, the plot has to be opened in a
        separate window. As there is no size defined, I set some
        arbitrary size to create the FigureCanvasQTAgg. A new figure
        (self.fig) will be created in the MainPlot class.
    """

        self.parent = parent
        self.plot_type = plot_type
        self.save_path = save_path
        self.noborder = noborder
        self.data_id = data_id
        self.canvas = canvas

        self.curve_type = None
        self.mesh_type = None
        self.data = None

        if plot_type == "small_meshgrid_for_correction":
            self.window_color_level = 2
        elif plot_type == "multimeshgrid":
            self.window_color_level = 1
        else:
            self.window_color_level = 0

        if self.canvas is None:
            self.single = True
            sizes = [6, 6, 72]
        else:
            self.single = False

        # frameon = False = no background color
        # (BUG while False; let it on True ?)
        # Happens only on OS X I think
        # Perhaps this is fixed now ? Should be reported to the matplotlib
        # guys.

        self.fig = Figure(figsize=(sizes[0], sizes[1]), dpi = sizes[2], frameon = False)

        super().__init__(self.fig)

        # Size asked at the creation (see sizeHint)
        self.initial_size = QtCore.QSize(int(round(sizes[0] * sizes[2])),
                                         int(round(sizes[1] * sizes[2])))

        # Refresh delay for the resizeEvent
        self.timeout = 150  # ms
        self.resize_timer = QtCore.QTimer(self)
        self.resize_timer.timeout.connect(self.delayed_update)
        self.timer_is_running = False
        self.is_not_first = False
        self.tab_id = None
        self.timer2 = None
        self.timer2a = None

        # Alignment of a curve on the map next to it, after a resize
        self.align_timer = QtCore.QTimer(self)
        self.align_timer.setSingleShot(True)
        self.align_timer.timeout.connect(self.align_with_map)

        if min_size is not None:
            # Force the usage of a minimun size (used for multimeshgrids)
            self.setMinimumSize(min_size[0], min_size[1])

        # the widget can't shrink, but should be allowed
        # to grow as much as possible.
        super().setSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding,
                              QtWidgets.QSizePolicy.MinimumExpanding)
        FigureCanvasQTAgg.updateGeometry(self)
        self.setParent(canvas)

        # Directly plot the figure in a new window
        if self.canvas is None:
            self.update_plot()

    def update_plot(self, mode=None):
        """Refreshes the plot."""
        if self.data_id is None:
            # Get the current data
            dt = shared.exp.current_data
        else:
            # Get the data associated with data_id
            dt = shared.exp.list[self.data_id]

        c_type = dt.display_curve_type

        # Called by the plotting classes
        self.curve_type = c_type
        # Replace the curve type by defl-ext in case of the fit previews
        # or the data curve
        pt = self.plot_type
        if pt == "fit_preview":
            self.curve_type = "defl_ext"

        # Results tab, single curve recorded on a loaded map (plant cells):
        # the map, with its map type, and the curve highlighted on it
        self.highlight_id = None
        if self.plot_type == "meshgrid" and dt.is_single:
            on_map = plant_tools.map_of_curve(dt)
            if on_map is not None:
                self.highlight_id = next(
                    i for i, d in enumerate(shared.exp.list) if d is dt)
                dt = on_map[1]

        self.data = dt

        # For multimeshgrid, use the multimeshgrid's type
        if self.plot_type == "multimeshgrid":
            self.mesh_type = shared.exp.multi_meshgrid_type
        elif self.plot_type == "meshgrid_roi":
            # Map chosen in the ROI manager, if computed for the file
            self.mesh_type = shared.exp.roi_meshgrid_type
            if self.mesh_type not in map_values.available_maps(dt):
                self.mesh_type = "piezo"
        elif self.plot_type in ("meshgrid_data", "small_meshgrid_compute",
                                "small_meshgrid_for_correction",
                                "small_meshgrid_for_correction_original"):
            # The maps on the data and compute tabs are always the piezo
            # height, whatever the type of map selected on the results tab
            self.mesh_type = "piezo"
        else:
            self.mesh_type = dt.meshgrid_type

        mesh = self.mesh_type

        # Clear the figure
        self.fig.clf()

        p_type = self.plot_type

        # Plot the asked figure
        if p_type == "meshgrid_tilt_check":
            self.canvas = PlotTiltCheckMeshGrid(self)

        if (p_type in ("meshgrid", "multimeshgrid", "meshgrid_data",
                       "meshgrid_roi") and dt.is_single is False):
            if mesh == "piezo" or p_type == "meshgrid_data":
                self.canvas = PlotPiezoMeshGrid(self)
            elif mesh == "topo" and dt.stiffness_calculated:
                self.canvas = PlotTopoMeshGrid(self)
            elif mesh == "stiffness" and dt.stiffness_calculated:
                self.canvas = PlotStiffnessMeshGrid(self)
            elif mesh == "work" and dt.work_and_rupture_force1_calculated:
                self.canvas = PlotWorkMeshGrid(self)
            elif mesh == "rupture_force" and dt.jocs1_indices is not None:
                self.canvas = PlotRuptureForce1MeshGrid(self)
            elif mesh == "events_rupture_force" and dt.events_calculated:
                self.canvas = PlotRuptureForce2MeshGrid(self)
            elif mesh == "events_per_curve" and dt.events_calculated:
                self.canvas = PlotEventsPerCurveMeshGrid(self)
            elif mesh == "stiffness_slice" and dt.stiffness_calculated:
                self.canvas = PlotStiffnessSliceMeshGrid(self)
            elif mesh == "stiffness_corr" and dt.stiffness_corrected:
                self.canvas = PlotStiffnessCorrMeshGrid(self)
            elif mesh == "stiffness_corr_slice" and dt.stiffness_corrected:
                self.canvas = PlotStiffnessSliceCorrMeshGrid(self)
            elif mesh.startswith("visco_") and dt.visco_calculated:
                self.canvas = PlotViscoMeshGrid(self)
            elif mesh.startswith("microrheo_") and dt.microrheo_calculated:
                self.canvas = PlotMicrorheoMeshGrid(self)
            elif mesh.startswith("breakthrough_") and \
                    dt.breakthrough_calculated:
                self.canvas = PlotBreakthroughMeshGrid(self)
            elif (mesh.startswith("brush_") and dt.brush_calculated) or \
                    (mesh.startswith("plant_") and dt.plant_calculated):
                # Same map (one value per curve, nan when not fitted)
                self.canvas = PlotBreakthroughMeshGrid(self)
            elif mesh == "indentation_depth" and dt.stiffness_calculated:
                # One value per curve, nan without value
                self.canvas = PlotBreakthroughMeshGrid(self)
            elif mesh.startswith("fit_") and dt.has_fit_quality():
                self.canvas = PlotFitQualityMeshGrid(self)
            else:
                # Plot an empty meshgrid
                self.canvas = PlotEmptyMeshGrid(self)
        elif p_type == "small_meshgrid" and dt.is_single is False:
            self.canvas = PlotSmallMeshGrid(self)
        elif p_type == "small_meshgrid_compute" and dt.is_single is False:
            self.canvas = PlotSmallMeshGridCompute(self)
        elif (p_type in ("small_meshgrid_for_correction",
                         "small_meshgrid_for_correction_original")
              and dt.is_single is False):
            self.canvas = PlotFlattenMeshGrid(self)
        elif (p_type in ("curve_results", "fit_preview",
                         "tilt_curve_preview", "curve_data", "curve_dataa", "curve_datab",
                         "curve_datac")):
            ct = shared.exp.compute_type
            if p_type == "curve_data":
                self.canvas = PlotDataCurve(self)
            elif p_type == "curve_dataa":
                self.canvas = PlotDataCurveA(self)
            elif p_type == "curve_datab":
                self.canvas = PlotDataCurveB(self)
            elif p_type == "curve_datac":
                self.canvas = PlotDataCurveForce(self)
            elif p_type == "tilt_curve_preview":
                self.canvas = PlotTiltPreview(self)
            elif p_type == "curve_results":
                # The curve type can be applied from another file (apply to
                # all) where it is available: display the deflection -
                # extension curve if the results are missing for this file
                if not curve_type_available(dt, c_type):
                    c_type = "defl_ext"

                if c_type == "defl_ext":
                    self.canvas = ResultsDeflExt(self)
                elif c_type == "force_ext":
                    self.canvas = ResultsForceExt(self)
                elif c_type == "force":
                    self.canvas = ResultsForceDist(self)
                elif c_type == "indentation":
                    self.canvas = ResultsIndentation(self)
                elif c_type == "results_force_events":
                    self.canvas = ResultsForceEvents(self)
                elif c_type == "residuals":
                    self.canvas = ResultsResiduals(self)
                elif c_type == "visco":
                    self.canvas = ResultsVisco(self)
                elif c_type == "brush":
                    self.canvas = ResultsBrush(self)
                elif c_type == "plant":
                    self.canvas = ResultsPlant(self)
                elif c_type in ("microrheology", "microrheology_map"):
                    self.canvas = ResultsMicrorheology(self)
            elif p_type == "fit_preview":
                if ct == "stiffness":
                    self.canvas = ComputeStiffness(self)
                elif ct == "work_and_rupture_force":
                    self.canvas = ComputeWorkAndRuptureForce(self)
                elif ct == "events":
                    if dt.events_curve_type == "curve":
                        if dt.events_algorithm == "kernel":
                            self.canvas = ComputeEventsKernel(self)
                        elif dt.events_algorithm == "msf":
                            self.canvas = ComputeEventsMSF(self)
                    elif dt.events_curve_type == "detection":
                        if dt.events_algorithm == "kernel":
                            self.canvas = ComputeEventsDetectionKernel(self)
                        elif dt.events_algorithm == "msf":
                            self.canvas = ComputeEventsDetectionMSF(self)
                    elif dt.events_curve_type == "loading_rates":
                        # Loading rates of the events (same tab)
                        self.canvas = ComputeLoadingRates(self)
                elif ct == "viscoelasticity":
                    self.canvas = ResultsVisco(self)
                elif ct == "microrheology":
                    self.canvas = ResultsMicrorheology(self)
                elif ct == "plant":
                    self.canvas = ResultsPlant(self)
                elif ct == "breakthrough":
                    self.canvas = ComputeBreakthrough(self)
        elif p_type == "results_single":
                self.canvas = PlotSingleResults(self)
        elif p_type == "results_groups":
            self.canvas = PlotGroupedResults(self)
        elif p_type == "results_experiment":
            self.canvas = PlotSuperPlot(self)
        elif p_type == "meshgrid_slices":
            self.canvas = PlotSlices(self)
        elif p_type == "events_per_scan":
            self.canvas = PlotEventsPerScan(self)
        elif p_type == "median_time":
            self.canvas = PlotMedianTime(self)
        elif p_type == "tethers":
            self.canvas = PlotTethers(self)
        elif p_type == "profiles":
            self.canvas = PlotProfiles(self)
        else:
            pass

        # Call update on the widget with a delay to force a refresh.
        # Needed for Windows to prevent graphical bugs
        self.timer2a = QtCore.QTimer.singleShot(self.timeout, self.update)

        # When loading the GUI the first time, no need to refresh the blit,
        # this is done manually at the end of the loading process (see end
        # of __init__ method in the pyaf.py file)
        cond = widgets_list.widget_main.first_load is False

        if (p_type in ("meshgrid", "small_meshgrid_compute",
                       "meshgrid_data", "meshgrid_tilt_check",
                       "meshgrid_roi")
                and cond and mode is None):
            self.refresh_blitting()

    def delayed_blit(self):
        """Save clean (empty) meshgrid background and refresh blit."""
        bbox = self.canvas.axes.bbox
        self.canvas.empty_bbox = self.copy_from_bbox(bbox)
        self.canvas.current_bbox = self.copy_from_bbox(bbox)

        self.canvas.update_blit("all")

    def refresh_blitting(self):
        """Save a clean background once a meshgrid has been updated.

        Put the saving and blit update methods in a single shot timer
        so that there is a slight delay (100 ms), which lets time to the PyQt
        GUI to be refreshed. If you don't do this the wrong data is buffered
        when saving the clean backgrounds. (especially when changing tabs).
        """
        if self.save_path is not None:
            # Plot made to save a file (not displayed): nothing to blit
            return
        if not shared.exp.current_data.is_single:
            self.timer2 = QtCore.QTimer.singleShot(100, self.delayed_blit)
            if self.is_not_first is False:
                self.is_not_first = True

    def wheelEvent(self, event):
        """Mouse wheel and trackpad: matplotlib gets the scroll event, then
        the scroll area of the plot scrolls (violins of many files,
        multiple meshgrids); the canvas takes the events, they do not reach
        the scroll area by themselves.

        Trackpad: by its pixels; mouse wheel: by lines (120 per notch). A
        vertical swipe scrolls horizontally when the area only scrolls
        horizontally (violins wider than the window)."""
        super().wheelEvent(event)
        area = self.parentWidget()
        while area is not None and \
                not isinstance(area, QtWidgets.QAbstractScrollArea):
            area = area.parentWidget()
        if area is None:
            return
        hbar = area.horizontalScrollBar()
        vbar = area.verticalScrollBar()
        pixel = event.pixelDelta()
        if not pixel.isNull():
            dx, dy = pixel.x(), pixel.y()
        else:
            angle = event.angleDelta()
            lines = QtWidgets.QApplication.wheelScrollLines()
            dx = angle.x() / 120.0 * lines * hbar.singleStep()
            dy = angle.y() / 120.0 * lines * vbar.singleStep()
        if vbar.maximum() > vbar.minimum():
            vbar.setValue(int(round(vbar.value() - dy)))
            hbar.setValue(int(round(hbar.value() - dx)))
        else:
            # Only horizontal: the vertical swipes scroll it too
            delta = dx if abs(dx) > abs(dy) else dy
            hbar.setValue(int(round(hbar.value() - delta)))
        event.accept()

    def sizeHint(self):
        """Size asked at the creation, not the current size (matplotlib):
        with the size policies of the plots, the size hint is the minimum
        size, so a plot which grew (a curve alone without the map of a
        single file) could not shrink again (when a map is displayed next
        to it), and the window would grow instead."""
        return self.initial_size

    def resizeEvent(self, ev):
        """Reimplement resizeEvent to manage plot redrawing."""
        p_type = self.plot_type

        # Check if the resize is done on the current tab. If not it means we
        # changed from one tab to another, and the first thing which is called
        # (before the tabs_changed() call) is the resizeEvent here. So we have
        # to mak sure we don't update the plot here.
        cond = self.tab_id == widgets_list.widget_main.current_tab or \
            p_type == "meshgrid_roi"

        if (p_type in ("meshgrid", "small_meshgrid_compute",
                       "meshgrid_data", "meshgrid_tilt_check",
                       "meshgrid_roi")
                and self.timer_is_running is False and
                self.is_not_first and cond):
            # Not while the data file is closed (computations): the timer
            # plots later
            if data_file_open():
                self.update_plot("no_blit")
            self.resize_timer.start(self.timeout)
            self.timer_is_running = True

        # A curve next to a map is not replotted when resized: align it
        # again on the map (e.g. at startup the map can be drawn before the
        # curve has its final size)
        if p_type in CURVE_MAP_TYPES:
            self.align_timer.start(self.timeout)

        super().resizeEvent(ev)

    def align_with_map(self):
        """Align a curve on the map displayed next to it."""
        plot = self.canvas
        if not hasattr(plot, "align_with_map"):
            return
        plot.fig.tight_layout()
        plot.align_with_map(get_map_next_to_curve(self.plot_type))
        self.draw_idle()

    def delayed_update(self):
        """Update the plots after a certain delay.

        Used to avoid blitting bugs.
        """
        self.timer_is_running = False
        self.resize_timer.stop()
        # The data file is closed during the computations: plot later
        if not data_file_open():
            self.resize_timer.start(self.timeout)
            self.timer_is_running = True
            return
        self.update_plot()


def fit_map_width(map_plot, curve, minimum):
    """Maximum width of a small map (data and compute tabs) next to a
    curve: square and as tall as the plots, at most SMALL_MAP_SHARE of the
    width of the map and the curve, at least minimum. The map widget takes
    the free width first, up to this maximum; the curve, aligned on the
    map, gets the rest."""
    total = map_plot.width() + curve.width()
    params = map_plot.canvas.fig.subplotpars \
        if hasattr(map_plot.canvas, "fig") else None
    if params is None or total <= 0:
        return
    # Height of the map, then its width with the colour bar (5% of the
    # map and a pad of 3%, see plot_meshgrid) and the margins
    height = (params.top - params.bottom) * curve.height()
    width = height * 1.08 + SMALL_MAP_LEFT + SMALL_MAP_RIGHT
    width = int(max(minimum, min(width, SMALL_MAP_SHARE * total)))
    if abs(width - map_plot.maximumWidth()) > 2:
        # A maximum, not a fixed width: the window can still shrink
        map_plot.setMaximumWidth(width)
        # Plotted again at its new size (margins in pixels), also before
        # its first resize replot (see PYAFPlot.resizeEvent)
        map_plot.timer_is_running = True
        map_plot.resize_timer.start(map_plot.timeout)


def data_file_open():
    """False while the HDF5 file of the data is closed (it is closed by the
    computations, the plots can not read it)."""
    temp_file = getattr(shared.exp, "temp_file", None)
    h5_file = getattr(temp_file, "file", None)
    return h5_file is None or bool(h5_file.isopen)


def curve_type_available(data, curve_type):
    """True if the results needed for the curve type are computed."""
    if curve_type == "force":
        return (data.stiffness_calculated or
                data.work_and_rupture_force1_calculated or
                data.breakthrough_calculated)
    if curve_type == "indentation":
        return data.stiffness_calculated
    if curve_type == "results_force_events":
        return data.events_calculated
    if curve_type == "residuals":
        return data.stiffness_calculated and data.used_perform_fit
    if curve_type == "visco":
        return data.visco_calculated
    if curve_type == "brush":
        return data.brush_calculated
    if curve_type == "plant":
        return data.plant_calculated
    if curve_type in ("microrheology", "microrheology_map"):
        return data.microrheo_calculated
    return True
