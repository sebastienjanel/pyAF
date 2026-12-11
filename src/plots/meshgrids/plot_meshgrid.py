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

"""Main meshgrid plotting module."""

import numpy
import matplotlib
from matplotlib.colors import Normalize, LogNorm
from matplotlib.ticker import MaxNLocator
from ... import widgets_list
from ... import shared
from qtpy import QtCore
import matplotlib.font_manager as fm
from matplotlib.collections import PolyCollection, LineCollection, \
    PathCollection
from matplotlib.image import AxesImage
from matplotlib.markers import MarkerStyle
from matplotlib.transforms import IdentityTransform
from ...tools.colortables import ColorTables
from ...tools import misc_tools
from ...tools import plant_tools
from ...tools import map_values

# Viscoelastic moduli maps (log scale and first color below the scale, as
# the elasticity)
MODULUS_MAPS = ("visco_e0", "visco_storage", "visco_loss",
                "microrheo_storage", "microrheo_loss")
from mpl_toolkits.axes_grid1 import make_axes_locatable
from ..plot_main import MainPlot
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar


class PlotMeshGrid(MainPlot):
    """Plots a meshgrid. Subclasses MainPlot."""

    def __init__(self, parent):
        super().__init__(parent)

        self.display_colorbar = True
        self.color_bar = None
        self.data_meshgrid = None
        self.colortable = None

        # For the tilt check meshgrid
        self.tilt_mask = None

        # Load the settings
        self.settings = QtCore.QSettings()

        # Colormap
        self.colortables = ColorTables()
        if self.plot_type in ("multimeshgrid", "meshgrid_roi",
                              "small_meshgrid_compute",
                              "small_meshgrid_for_correction",
                              "small_meshgrid_for_correction_original"):
            # Scale of the map type of these maps (not the one of the
            # results tab; piezo height on the compute tab)
            colors = misc_tools.get_color_opts_by_meshgrid_type(
                self.data, self.mesh_type)
            self.colormap = self.colortables.colortables_mpl_list[colors[0]]
            self.colortable_min_value = colors[1]
            self.colortable_middle_value = colors[3]
            self.colortable_max_value = colors[2]
            self.color_saturation = self.data.color_saturation
            self.color_negative = self.data.color_negative
            self.color_nan = self.data.color_nan
        else:
            self.colormap = \
                self.colortables.colortables_mpl_list[self.data.colortableid]
            self.color_saturation = self.data.color_saturation
            self.color_negative = self.data.color_negative
            self.color_nan = self.data.color_nan
            self.colortable_min_value = self.data.colortable_min_value
            self.colortable_middle_value = self.data.colortable_middle_value
            self.colortable_max_value = self.data.colortable_max_value

        self.nbr_pixels_x = self.data.nbr_pixels_x
        self.nbr_pixels_y = self.data.nbr_pixels_y

        # Get the sizes of the different elements and axes
        if self.nbr_pixels_x != 0 and self.data.scan_size_x != 0:
            if self.data.meshgrid_units == "um":
                meshfactor = 1000.0
            elif self.data.meshgrid_units == "nm":
                meshfactor = 1.0

            self.scan_size_x = self.data.scan_size_x / meshfactor
            self.scan_size_y = self.data.scan_size_y / meshfactor
            self.x_size = self.scan_size_x / float(self.nbr_pixels_x)
            self.y_size = self.scan_size_y / float(self.nbr_pixels_y)

            self.x_range = numpy.linspace(0, self.scan_size_x,
                                          num=self.data.nbr_pixels_x + 1)
            self.y_range = numpy.linspace(0, self.scan_size_y,
                                          num=self.data.nbr_pixels_y + 1)
        else:
            self.scan_size_x = self.nbr_pixels_x
            self.scan_size_y = self.nbr_pixels_y
            self.x_size = 1
            self.y_size = 1
            self.x_range = numpy.linspace(0, self.data.nbr_pixels_x,
                                          num=self.data.nbr_pixels_x + 1)
            self.y_range = numpy.linspace(0, self.data.nbr_pixels_y,
                                          num=self.data.nbr_pixels_y + 1)

        self.temp_array = numpy.zeros([self.nbr_pixels_x, self.nbr_pixels_y])

        # Set the X,Y labels
        if self.data.scan_size_x != 0:
            if self.data.meshgrid_units == "um":
                self.xlabel = "X [\u03bcm]"
                self.ylabel = "Y [\u03bcm]"
            elif self.data.meshgrid_units == "nm":
                self.xlabel = "X [nm]"
                self.ylabel = "Y [nm]"
        else:
            self.xlabel = "Positions"
            self.ylabel = "Positions"

        # The meshgrid is always a square, so we set the aspect.
        # This should also be kept as is for rectangular maps. If we don't
        # do this the pixels will get rectangular, and we don't want this to
        # happen.
        self.axes.set_aspect("equal", "box")

        # Multimeshgrids
        if self.plot_type == "multimeshgrid":
            self.x_label = None
            self.y_label = None
            self.display_colorbar = False

            # Hide the axes
            self.axes.get_xaxis().set_visible(False)
            self.axes.get_yaxis().set_visible(False)

            # The title will be plotted in a qwidget in the
            # widgets/multi_meshgrid.py file

    def plot_fig(self):
        """Do the actual plotting."""

        # Transpose self.data for matplotlib to have it the right way
        self.data_meshgrid = None
        if self.temp_array is not None:
            self.data_meshgrid = self.temp_array.transpose() * self.factor

        norm = None

        # Hacks for the displaying of the meshgrid
        if not self.parent.single:
            edgecolor = "None"
            linewidth = None
        else:
            # Draw edges with a certain width. 1/72 = 1 pdf unit
            # It seems that this value (30/72) is ideal for adobe illustrator
            # on OS X with matplotlib eps exporting.
            edgecolor = "face"
            linewidth = 30.0 / 72.0

        # Log color scale (elasticity maps)
        log_norm = self.get_log_norm()

        # Elasticity: the positive values below the bottom of the scale
        # (2nd percentile by default) have the first color of the scale,
        # the color of the negative values is kept for the negative ones
        mesh = str(self.mesh_type)
        low = log_norm.vmin if log_norm is not None else \
            self.colortable_min_value * self.factor
        if self.data_meshgrid is not None and low > 0 and \
                (mesh.startswith("stiffness") or mesh in MODULUS_MAPS):
            values = numpy.ma.asarray(self.data_meshgrid, dtype=float)
            self.data_meshgrid = numpy.ma.where(
                (values >= 0) & (values < low), low, values)

        # Plot the meshgrid
        mesh = None
        if self.colormap != "Rainbow 1" and self.colormap != "Cool-Warm" and \
                self.data_meshgrid is not None:
            self.colormap = matplotlib.colormaps.get_cmap(self.colormap)
            if self.color_saturation is not None:
                self.colormap = self.colormap.with_extremes(
                    over=self.color_saturation, under=self.color_negative)

            # If some values are masked, define their color
            if self.color_nan is not None:
                self.colormap = self.colormap.with_extremes(
                    bad=self.color_nan)

            if self.mesh_type in ("events_per_curve", "breakthrough_count"):
                self.colormap, norm = self.get_events_colorscale(self.colormap)
            elif log_norm is not None:
                norm = log_norm
            else:
                # Define norm with vmin and vmax
                norm = Normalize(
                    vmin=self.colortable_min_value * self.factor,
                    vmax=self.colortable_max_value * self.factor
                )

            mesh = self.axes.pcolormesh(
                self.x_range,
                self.y_range,
                self.data_meshgrid,
                cmap=self.colormap,
                norm=norm,
                edgecolor=edgecolor,
                linewidth=linewidth)

        elif (self.colormap in ("Rainbow 1", "Cool-Warm")
              and self.data_meshgrid is not None):
            # Rainbow 1 and Cool-Warm. Use the colortable and values of this
            # meshgrid (in a multimeshgrid they differ from the data's ones)
            self.colortable = ColorTables(
                self.colortables.colortables_mpl_list.index(self.colormap),
                self.color_saturation,
                self.color_negative,
                self.colortable_max_value *
                self.factor,
                self.colortable_middle_value *
                self.factor,
                color_nan=self.color_nan)

            self.colormap, norm = self.colortable.get_color_as_cdict()
            if self.mesh_type in ("events_per_curve", "breakthrough_count"):
                self.colormap, norm = self.get_events_colorscale(self.colormap)
            elif log_norm is not None:
                norm = log_norm

            mesh = self.axes.pcolormesh(self.x_range, self.y_range,
                                        self.data_meshgrid,
                                        cmap=self.colormap,
                                        norm=norm,
                                        edgecolor=edgecolor,
                                        linewidth=linewidth)

        # Map drawn (colors of the erased ROI pixels, see draw_roi)
        self.mesh = mesh

        # Pixels outside of the region of the map: no curve, left blank
        outside = getattr(self.data, "outside_region", None)
        if outside is not None and mesh is not None:
            positions = numpy.argwhere(numpy.asarray(outside) != 0)
            background = self.axes.get_facecolor()
            self.axes.add_collection(PolyCollection(
                self.pixel_squares(positions), facecolors=background,
                edgecolors=background, linewidths=linewidth))

        # Single curves recorded on the map (numbers of the files)
        if mesh is not None and self.plot_type in ("meshgrid",
                                                   "meshgrid_data",
                                                   "meshgrid_roi"):
            self.draw_curves_on_map()

        # Set the ranges
        self.axes.axis([0, self.x_range[-1], 0, self.y_range[-1]])

        # Plot the color bar
        if self.display_colorbar and self.noborder is False:
            # Option for colorbar alignment to the meshgrid
            # http://matplotlib.sourceforge.net/users/tight_layout_guide.html
            # (part on the colorbar caveat)
            divider = make_axes_locatable(self.fig.gca())
            if self.plot_type in ("meshgrid_data", "small_meshgrid_compute"):
                # Map at the top of its canvas (the curve next to it is
                # aligned on it): the free height below the plots, not
                # between them and the buttons above
                divider.set_anchor("N")
            cax = divider.append_axes("right", "5%", pad="3%")
            if norm is None:
                self.color_bar = self.fig.colorbar(mesh,
                                                   cax=cax, cmap=self.colormap)
            else:
                self.color_bar = self.fig.colorbar(
                    mesh,
                    cax=cax,
                    cmap=self.colormap,
                    norm=norm)
            if self.mesh_type in ("events_per_curve", "breakthrough_count"):
                # Integer ticks, at the center of their color
                vmin, vmax = norm.boundaries[0] + 0.5, norm.boundaries[-1] - 0.5
                ticks = MaxNLocator(integer=True).tick_values(vmin, vmax)
                self.color_bar.set_ticks(
                    [t for t in ticks if vmin <= t <= vmax])
                self.color_bar.minorticks_off()

            # Color bar label
            self.color_bar.set_label(self.colorbarlabel,
                                     fontproperties=self.font)

            # Pretty plot the colorbar (mainly for export)
            # http://stackoverflow.com/questions/15003353/
            self.color_bar.solids.set_edgecolor("face")

            # Set the font
            for tick in self.color_bar.ax.get_yticklabels():
                tick.set_fontproperties(self.font)

        # The non classic style is only used for the maps of the data and
        # results tabs
        pt = self.plot_type
        tp = (pt == "meshgrid" or pt == "meshgrid_data")
        st = self.settings.value("ClassicMeshgridStyle", True, type=bool)

        if st or not tp:
            self.plot_labels()

        if tp and st is False:
            vert = self.scan_size_y / 100.0

            # Remove x, y ticks and their labels
            self.axes.get_xaxis().set_ticklabels([])
            self.axes.get_xaxis().set_ticks([])
            self.axes.get_yaxis().set_ticklabels([])
            self.axes.get_yaxis().set_ticks([])

            # Add scale bar (font of the plots)
            ft = fm.FontProperties(
                family=matplotlib.rcParams["font.family"], size=10)

            # label = u"1 \u03bcm" Label deactivated for the moment
            label = ""
            scalebar = AnchoredSizeBar(
                self.axes.transData,
                1,
                label,
                pad=1,
                loc=4,
                sep=0,
                borderpad=0,
                frameon=True,
                color="white",
                size_vertical=vert,
                fontproperties=ft)
            scalebar.patch.set(alpha=0)
            self.axes.add_artist(scalebar)

        # Do the actual plotting, is defined in MainPlot class
        self.start_plot()

    def get_log_norm(self):
        """Log color scale of the elasticity maps (None if not asked), as in
        the 3D view (see map_values.log_limits)."""
        if self.mesh_type is None or self.data_meshgrid is None or \
                not self.factor:
            return None
        values = numpy.asarray(self.data_meshgrid, dtype=float) / self.factor
        limits = map_values.log_limits(self.data, self.mesh_type, values)
        if limits is None:
            return None
        return LogNorm(vmin=limits[0] * self.factor,
                       vmax=limits[1] * self.factor)

    def get_events_colorscale(self, colormap):
        """Returns a discrete colorscale for the number of events.

        There is one color per number of events, from the min to the max
        values of the colorscale, each number being at the center of its
        color. The values above the max (or below the min) get the
        saturation (or negative) color of the colormap.
        """
        vmin = int(round(self.colortable_min_value * self.factor))
        vmax = max(int(round(self.colortable_max_value * self.factor)), vmin)
        nbr_colors = vmax - vmin + 1

        colormap = colormap.resampled(nbr_colors)
        bounds = numpy.arange(vmin - 0.5, vmax + 1.0)
        norm = matplotlib.colors.BoundaryNorm(bounds, nbr_colors)

        return colormap, norm

    def draw_check_tilt_squares(self):
        """Show tilted correction.

        Draw squares on the meshgrid for pixels were there was no tilt
        correction.
    """

        if self.tilt_mask is None:
            return False

        all_verts = []
        for i in range(self.data.nbr_pixels_x):
            for j in range(self.data.nbr_pixels_y):
                if self.tilt_mask[i][j] == 0:
                    x1 = i * self.x_size + self.x_size
                    y1 = j * self.y_size + self.y_size
                    x2 = i * self.x_size + self.x_size
                    y2 = j * self.y_size
                    x3 = i * self.x_size
                    y3 = j * self.y_size
                    x4 = i * self.x_size
                    y4 = j * self.y_size + self.y_size
                    all_verts.append(list(zip([x1, x2, x3, x4], [y1, y2, y3, y4])))

                    verts = numpy.array([(x1, y1), (x3, y3)])
                    coll = LineCollection(
                        [verts],
                        linewidths=1,
                        colors="k",
                        linestyle="solid")
                    self.axes.add_collection(coll)

                    if self.parent.canvas is not None:
                        self.axes.draw_artist(coll)

                    verts = numpy.array([(x2, y2), (x4, y4)])
                    coll = LineCollection(
                        [verts],
                        linewidths=1,
                        colors="k",
                        linestyle="solid")
                    self.axes.add_collection(coll)

                    if self.parent.canvas is not None:
                        self.axes.draw_artist(coll)

    def draw_red_square(self):
        """Draws a red square for the selected curve."""
        pos = [shared.exp.meshgrid_click_xpos, shared.exp.meshgrid_click_ypos]
        if getattr(self.parent, "highlight_id", None) is not None:
            # Map of a single curve: its position is the white disk
            return
        if (shared.exp.meshgrid_display_red_square or
                self.plot_type == "small_meshgrid_compute"):
            x1 = pos[0] * self.x_size + self.x_size
            y1 = pos[1] * self.y_size + self.y_size
            x2 = pos[0] * self.x_size + self.x_size
            y2 = pos[1] * self.y_size
            x3 = pos[0] * self.x_size
            y3 = pos[1] * self.y_size
            x4 = pos[0] * self.x_size
            y4 = pos[1] * self.y_size + self.y_size

            verts = numpy.array([(x1, y1), (x2, y2), (x3, y3), (x4, y4)])
            coll = PolyCollection([verts], facecolors="none",
                                  edgecolors="r", linewidths=2)
            self.add_blit_artist(coll)

    def draw_profiles(self, mode, profile=None,
                      profile_id=None, closing=False):
        """Draw all the profiles on the meshgrid."""
        if mode == "profile_preview":
            if profile_id is None:
                count = self.data.profile_count
                diff = int(count / len(self.data.profiles_color_names))
            else:
                count = profile_id
                diff = int(count / len(self.data.profiles_color_names))

            cur_id = count - diff * len(self.data.profiles_color_names)

            color = self.data.profiles_color_names[cur_id]
            self.draw_single_profile(profile, color)

        elif mode == "profile_preview_erase":
            self.draw_single_profile(profile, "k")

        elif mode == "all":
            if self.data.profile_list and \
                    self.data.profile_list is not None:
                i = 0
                for profile in self.data.profile_list:
                    color = self.data.profiles_color_names[i]
                    self.draw_single_profile(profile, color)
                    i = i + 1
                    if i == len(self.data.profiles_color_names):
                        i = 0

            if widgets_list.widget_slices is not None and closing is False:
                color = "red"
                profile = [[], []]
                if self.data.slice_view_from_direction == 0:
                    for i in range(self.data.nbr_pixels_x):
                        profile[0].append(i)
                        profile[1].append(self.data.slice_position_top)
                    self.draw_single_profile(profile, color)
                elif self.data.slice_view_from_direction == 1:
                    for i in range(self.data.nbr_pixels_x):
                        profile[0].append(i)
                        profile[1].append(self.data.slice_position_bottom)
                    self.draw_single_profile(profile, color)
                elif self.data.slice_view_from_direction == 2:
                    for i in range(self.data.nbr_pixels_y):
                        profile[0].append(self.data.slice_position_left)
                        profile[1].append(i)
                    self.draw_single_profile(profile, color)
                elif self.data.slice_view_from_direction == 3:
                    for i in range(self.data.nbr_pixels_y):
                        profile[0].append(self.data.slice_position_right)
                        profile[1].append(i)
                    self.draw_single_profile(profile, color)

    def draw_single_profile(self, profile, color):
        """Draw a profile on the meshgrid."""
        verts = []
        for i in range(len(profile[0]) - 1):
            x1 = profile[0][i] * self.x_size + self.x_size / 2.0
            y1 = profile[1][i] * self.y_size + self.y_size / 2.0
            x2 = profile[0][i + 1] * self.x_size + self.x_size / 2.0
            y2 = profile[1][i + 1] * self.y_size + self.y_size / 2.0
            verts.append(((x1, y1), (x2, y2)))
        verts = numpy.array(verts)

        coll = LineCollection(verts, linewidths=2,
                              colors=color, linestyle="solid")
        self.add_blit_artist(coll)

    def draw_roi(self, mode, roi=None, roi_mask=None):
        """Draw the ROIS on a meshgrid."""
        if mode == "all":
            manager = widgets_list.widget_roi_manager
            overlay = None if self.plot_type != "meshgrid_roi" or \
                manager is None else manager.auto_overlay(self.data)
            if overlay is not None:
                # ROI assistance: the proposal and the marks, not the ROIs
                self.draw_auto_roi(overlay)
                return
            if self.data.roi_list is not None:
                for roi in self.data.roi_list:
                    if roi.display and roi.values:
                        color = self.data.roi_color_names[roi.color]
                        self.draw_single_roi(roi.values, color)
            walls = None if self.plot_type != "meshgrid_roi" or \
                manager is None else manager.cell_overlay(self.data)
            if walls is not None:
                self.draw_cell_axes(walls)

        elif mode == "local_add" or mode == "preview_add":
            roi_id = self.data.roi_selected_row
            color = self.data.roi_color_names[self.data.roi_list[roi_id].color]
            self.draw_single_roi(roi, color, roi_mask)

        elif mode == "local_erase" or mode == "preview_erase":
            # --- Replot background ---
            # Colors of the map drawn (same color scale, bottom, log scale,
            # saturation and nan colors as its pixels)
            colors = []
            for i in range(len(roi)):
                if roi_mask[i]:
                    value = self.data_meshgrid[roi[i][1]][roi[i][0]]
                    colors.append(self.mesh.to_rgba(value)
                                  if self.mesh is not None else self.color_nan)
            self.draw_single_roi(roi, colors, roi_mask, alpha=1.0)

    def draw_cell_axes(self, walls):
        """Axes of a cell from wall to wall (ends [x, y] in µm, major then
        minor, see plant_tools.cell_geometry), the walls as dots."""
        # µm to the units of the map (pixels of x_size)
        ends = numpy.array(walls, dtype=float) * 1000.0
        ends[:, 0] *= self.x_size * self.nbr_pixels_x / self.data.scan_size_x
        ends[:, 1] *= self.y_size * self.nbr_pixels_y / self.data.scan_size_y
        segments = [ends[0:2], ends[2:4]]
        for color, width in (("black", 3.5), ("white", 1.5)):
            self.add_blit_artist(LineCollection(
                segments, linewidths=width, colors=color))
        marker = MarkerStyle("o")
        self.add_blit_artist(PathCollection(
            [marker.get_path().transformed(marker.get_transform())],
            sizes=[30], offsets=ends, offset_transform=self.axes.transData,
            transform=IdentityTransform(), facecolors="white",
            edgecolors="black", linewidths=1.0))

    def draw_auto_roi(self, overlay):
        """ROI assistance (see RoiManagerWidget.auto_overlay): the pixels of
        the proposal lightly in the colors of their ROIs (the uncertain ones
        not colored), and the marks as the drawn ROIs."""
        classes = overlay["classes"]
        if classes is not None:
            # One image over the map (fast with many pixels): [y][x]
            image = numpy.zeros(classes.shape[::-1] + (4,))
            for index, color in enumerate(overlay["colors"]):
                rgba = matplotlib.colors.to_rgba(color, 0.35)
                image[classes.T == index] = rgba
            nbr_x, nbr_y = classes.shape
            artist = AxesImage(self.axes, interpolation="nearest",
                               origin="lower",
                               extent=(0, nbr_x * self.x_size,
                                       0, nbr_y * self.y_size))
            artist.set_data(image)
            self.add_blit_artist(artist)
        for pixels, color in overlay["marks"]:
            if pixels:
                self.draw_single_roi(pixels, color, alpha=0.8)

    def draw_single_roi(self, roi, color, roi_mask=None, alpha=0.5):
        """Draws a ROI on the meshgrid."""
        all_verts = []
        for i in range(len(roi)):
            square = roi[i]
            if square is not None and roi_mask is None or roi_mask[i]:
                x1 = square[0] * self.x_size + self.x_size
                y1 = square[1] * self.y_size + self.y_size
                x2 = square[0] * self.x_size + self.x_size
                y2 = square[1] * self.y_size
                x3 = square[0] * self.x_size
                y3 = square[1] * self.y_size
                x4 = square[0] * self.x_size
                y4 = square[1] * self.y_size + self.y_size
                all_verts.append(list(zip([x1, x2, x3, x4], [y1, y2, y3, y4])))
        all_verts = numpy.array(all_verts)
        pcoll_np = PolyCollection(all_verts, facecolors=color,
                                  edgecolors=color, linewidth=1)
        pcoll_np.set_alpha(alpha)
        self.add_blit_artist(pcoll_np)

    def add_blit_artist(self, artist):
        """Adds an artist drawn over the meshgrid (ROIs, profiles, discarded
        curves...) and draws it. The artists of the previous redraw are
        removed by clear_blit_artists (else they pile up in the axes and the
        meshgrid gets slower at each mouse move)."""
        self.__dict__.setdefault("blit_artists", []).append(artist)
        if isinstance(artist, AxesImage):
            self.axes.add_image(artist)
        else:
            self.axes.add_collection(artist)
        if self.parent.canvas is not None:
            self.axes.draw_artist(artist)

    def clear_blit_artists(self):
        """Removes the artists drawn over the meshgrid at the last redraw
        (the drawn image is not changed)."""
        for artist in self.__dict__.get("blit_artists", []):
            try:
                artist.remove()
            except (ValueError, NotImplementedError):
                pass
        self.blit_artists = []

    def pixel_squares(self, positions):
        """Corners of the squares of the pixels."""
        squares = []
        for i, j in positions:
            x0, y0 = i * self.x_size, j * self.y_size
            x1, y1 = x0 + self.x_size, y0 + self.y_size
            squares.append([(x1, y1), (x1, y0), (x0, y0), (x0, y1)])
        return squares

    def draw_curves_on_map(self):
        """Marks the positions of the single curves recorded on the map
        (see plant_tools.locate), with the numbers of their files in the
        list of files."""
        if self.data is None or self.data.is_single or \
                not self.data.scan_size_x:
            return
        # Files at each position (several curves at the same place)
        positions = {}
        for index, _, position in plant_tools.curves_on_map(self.data):
            key = (round(position["x"]), round(position["y"]))
            positions.setdefault(key, []).append(index + 1)
        unit = self.scan_size_x / self.data.scan_size_x
        # Selected single curve (results tab): white disk
        highlight = getattr(self.parent, "highlight_id", None)
        for (x, y), numbers in positions.items():
            selected = highlight is not None and highlight + 1 in numbers
            self.axes.plot(x * unit, y * unit, "o",
                           markersize=10 if selected else 7,
                           markerfacecolor="w" if selected else "none",
                           markeredgecolor="w", markeredgewidth=1.5,
                           zorder=4 if selected else 3)
            self.axes.plot(x * unit, y * unit, "o",
                           markersize=12 if selected else 9,
                           markerfacecolor="none", markeredgecolor="k",
                           markeredgewidth=0.6,
                           zorder=4 if selected else 3)
            if len(numbers) > 1 and numbers == list(
                    range(numbers[0], numbers[-1] + 1)):
                label = str(numbers[0]) + "-" + str(numbers[-1])
            else:
                label = ", ".join(str(number) for number in numbers)
            self.axes.annotate(
                label, (x * unit, y * unit), xytext=(6, 6),
                textcoords="offset points", fontsize=8, color="w",
                bbox={"boxstyle": "round,pad=0.15", "fc": "k",
                      "ec": "none", "alpha": 0.6})

    def draw_corrupted(self):
        """Draws a sign on the meshgrid when a curve is discarded.

        (White square and a red cross, all the curves in one collection)
        """
        artists = []
        if (self.data.discarded_curves is not None
                and shared.exp.meshgrid_display_discarded):
            # Not the pixels outside of the region of the map (blank)
            discarded = numpy.asarray(self.data.discarded_curves) != 0
            outside = getattr(self.data, "outside_region", None)
            if outside is not None:
                discarded &= numpy.asarray(outside) == 0
            positions = numpy.argwhere(discarded)
            if len(positions):
                squares = self.pixel_squares(positions)
                crosses = []
                for (p1, p2, p3, p4) in squares:
                    crosses.append([p1, p3])
                    crosses.append([p2, p4])
                artists = [PolyCollection(squares, facecolors="w",
                                          edgecolors="w"),
                           LineCollection(crosses, linewidths=1, colors="r",
                                          linestyle="solid")]
        for artist in artists:
            self.add_blit_artist(artist)

    def draw_curve_marks(self):
        """Curves marked good (green) or bad (red) for the curve sorting
        (data tab): outlines of their pixels."""
        sorting = getattr(widgets_list.widget_data, "curve_sorting", None)
        if sorting is None or self.data is None:
            return
        for bad, color in ((False, "#2ca02c"), (True, "#d62728")):
            positions = [(i, j) for i, j, mark in sorting.marks_of(self.data)
                         if mark is bad]
            if positions:
                self.add_blit_artist(PolyCollection(
                    self.pixel_squares(positions), facecolors="none",
                    edgecolors=color, linewidths=1.5))

    def draw_missing_z(self):
        """Draws a sign on the meshgrid when a z value in a piezo image is missing.

        (Blue square)
        """
        artists = []
        if (shared.exp.missing_z_positions is not None
                and shared.exp.meshgrid_display_missing_z):
            squares = self.pixel_squares(shared.exp.missing_z_positions)
            if squares:
                artists = [PolyCollection(squares, facecolors="b",
                                          edgecolors="b")]
        for artist in artists:
            self.add_blit_artist(artist)

    def update_blit(self, mode, roi=None, roi_mask=None, profile=None,
                    profile_id=None, closing=False):
        """Update the blitting for the meshgrids.

        http://matplotlib.org/examples/animation/animation_blit_qt4.html
        """
        self.clear_blit_artists()

        if mode == "discarded":
            # Redraw everything (the saved background has the old marks)
            mode = "all"

        # The clean backgrounds are saved 100 ms after a redraw of the
        # meshgrid (refresh_blitting): nothing to restore before
        if mode == "all":
            if self.empty_bbox is not None:
                self.parent.restore_region(self.empty_bbox)

        elif mode == "preview_add" or mode == "preview_erase" or \
                mode == "profile_preview" or \
                mode == "profile_preview_erase" or \
                mode == "red_square" or mode == "discarded":
            if self.current_bbox is not None:
                # On Fedora it sometimes happens that self.current_bbox is
                # None (I don't know why). In this case don't restore the
                # region. This does not break anything so it's okay to skip
                # this if self.current_bbox is None.
                self.parent.restore_region(self.current_bbox)

        elif mode == "local_add" or mode == "local_erase":
            if self.first_blit:
                if self.current_bbox is not None:
                    self.parent.restore_region(self.current_bbox)
                self.first_blit = False
            else:
                bbox = self.fig.canvas.copy_from_bbox(self.axes.bbox)
                self.parent.restore_region(bbox)

        if (self.plot_type in ("meshgrid", "meshgrid_data", "meshgrid_roi",
                               "meshgrid_tilt_check")):
            if self.plot_type != "meshgrid_tilt_check":
                # Discarded curves under the ROIs and the profiles (else they
                # hide them). The previews and the local drawings start from
                # a background which has them already
                if mode == "all":
                    self.draw_corrupted()
                    if self.plot_type == "meshgrid_data":
                        self.draw_curve_marks()

                # Draw ROI first
                if roi is not None or mode == "all":
                    self.draw_roi(mode, roi, roi_mask)

                # Draw profiles
                if profile is not None or mode == "all":
                    self.draw_profiles(mode, profile, profile_id, closing)

            if mode == "all" and self.parent is not None:
                self.current_bbox = \
                    self.parent.copy_from_bbox(self.axes.bbox)

        if self.mesh_type in ("piezo", "topo") or self.plot_type == "small_meshgrid_compute":
            self.draw_missing_z()

        # Always draw the red square on top
        self.draw_red_square()

        self.parent.blit(self.axes.bbox)
