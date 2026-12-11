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

"""Median of each checked row of the Plots tab vs the start time of its
file (or vs the number of the file): a drift of the instrument or a problem
of calibration shows as a trend of the medians along the experiment."""

import datetime

import matplotlib.dates
import numpy
from matplotlib.ticker import MaxNLocator
from qtpy import QtCore

from .plot_results import PlotResults
from .single import set_white_background
from ... import shared
from ...experiment import get_short_name, get_violin_options
from ...gui_styles import theme_handler

# x axis: number of the file, time since the first map, time of day
X_MODES = ("File #", "Elapsed time", "Clock time")
# Colours of the points
COLOR_MODES = ("Replicate", "Condition", "None")
# Above this number of names, no legend (the points are explained by their
# tooltips)
MAX_LEGEND = 12


def options():
    """x axis and colours chosen in the window (kept between the
    launches)."""
    settings = QtCore.QSettings()
    x_mode = str(settings.value("MedianTimeX", X_MODES[0]))
    color_mode = str(settings.value("MedianTimeColor", COLOR_MODES[0]))
    return (x_mode if x_mode in X_MODES else X_MODES[0],
            color_mode if color_mode in COLOR_MODES else COLOR_MODES[0])


def start_time(data):
    """Start time of the file (from its header), None if unknown."""
    try:
        return datetime.datetime.fromisoformat(str(data.date).strip())
    except (TypeError, ValueError):
        return None


def median_points():
    """One point per checked row of the Plots tab with values: dictionaries
    with the row, the file number (from 1), its start time, the median, the
    quartiles, the number of values, the names and the colours."""
    points = []
    values_list = shared.single_data
    if values_list is None or shared.exp.results_type == "loading_rates":
        return points
    for row, result in enumerate(shared.exp.results_list):
        if not result.display or row >= len(values_list):
            continue
        values = numpy.asarray(values_list[row], dtype=float).ravel()
        values = values[numpy.isfinite(values)]
        if values.size == 0:
            continue
        data = shared.exp.list[result.data_id]
        group = shared.exp.groups_list[result.group]
        condition = shared.exp.conditions_list[group.condition]
        q1, median, q3 = numpy.percentile(values, [25, 50, 75])
        points.append({
            "row": row, "file": result.data_id + 1,
            "time": start_time(data), "name": get_short_name(result),
            "median": median, "q1": q1, "q3": q3, "n": values.size,
            # The rows without replicate (or condition) have no colour
            "replicate": ("No replicate", None) if group.group_id == 0
            else (group.name, group.color),
            "condition": ("No condition", None)
            if condition.condition_id == 0
            else (condition.name, condition.color)})
    return points


def x_values(points, x_mode):
    """x of the points (without the points without time for the time
    modes), the label of the axis and the points kept."""
    if x_mode == "File #":
        return [p["file"] for p in points], "File #", points
    points = [p for p in points if p["time"] is not None]
    if x_mode == "Clock time":
        return [matplotlib.dates.date2num(p["time"]) for p in points], \
            "Start time of the map", points
    if not points:
        return [], "", points
    first = min(p["time"] for p in points)
    minutes = [(p["time"] - first).total_seconds() / 60 for p in points]
    if max(minutes) > 120:
        return [m / 60 for m in minutes], "Time since the first map [h]", \
            points
    return minutes, "Time since the first map [min]", points


class PlotMedianTime(PlotResults):
    """Median (and quartiles) of each checked row vs the start time of its
    file."""

    def __init__(self, parent):
        super().__init__(parent)

        # The label of the values goes on the y axis (as in the Plots tab)
        self.ylabel = self.xlabel
        self.xlabel = None

        # Positions on the screen are computed from the data of the points
        # for the tooltips (see the window)
        self.tooltips = []

        self.plot_fig()

    def plot_fig(self):
        """Draw the medians."""
        opts = get_violin_options(shared.exp, "single")
        ax = self.axes
        self.fig.set_frameon(self.parent.single or
                             opts["background"] == "White")
        x_mode, color_mode = options()

        all_points = median_points()
        x, xlabel, points = x_values(all_points, x_mode)

        if not points:
            if shared.exp.results_type == "loading_rates":
                text = "Not available for the loading rates"
            elif all_points:
                text = "The start time of the files is unknown: use File #"
            else:
                text = "Tick some files in the table of the Plots tab"
            ax.text(0.5, 0.5, text, ha="center", va="center",
                    transform=ax.transAxes)
            ax.set_xticks([])
            ax.set_yticks([])
            if opts["background"] == "White":
                set_white_background(self.fig, ax)
            self.start_plot()
            return

        dark = theme_handler.current_theme == "Dark" and \
            opts["background"] != "White"
        plain = "0.85" if dark else "0.2"
        key = color_mode.lower()
        labelled = set()
        for xi, point in zip(x, points):
            if color_mode == "None":
                name, color = None, plain
            else:
                name, color = point[key]
                # Grey without replicate (or condition)
                color = color or "0.55"
            label = None
            if name is not None and name not in labelled:
                labelled.add(name)
                label = name
            ax.errorbar(xi, point["median"],
                        yerr=[[point["median"] - point["q1"]],
                              [point["q3"] - point["median"]]],
                        fmt="o", color=color, markersize=6, capsize=3,
                        linewidth=1, label=label)
            when = point["time"].strftime("%Y-%m-%d %H:%M:%S") \
                if point["time"] else "unknown start time"
            self.tooltips.append(
                (xi, point["median"],
                 "%s (file %d)\n%s\nmedian %.4g (Q1 %.4g, Q3 %.4g), n = %d"
                 % (point["name"], point["file"], when, point["median"],
                    point["q1"], point["q3"], point["n"])))

        if opts["log_scale"]:
            ax.set_yscale("log")
        if opts["y_mode"] == "manual":
            ax.set_ylim(opts["y_min"], opts["y_max"])

        if x_mode == "File #":
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            # Some room around the first and last files
            ax.set_xlim(min(x) - 0.5, max(x) + 0.5)
        elif x_mode == "Clock time":
            locator = matplotlib.dates.AutoDateLocator()
            ax.xaxis.set_major_locator(locator)
            # Numbers (the names of the months depend on the language of
            # the system)
            ax.xaxis.set_major_formatter(
                matplotlib.dates.ConciseDateFormatter(
                    locator,
                    formats=["%Y", "%m", "%d", "%H:%M", "%H:%M", "%S.%f"],
                    zero_formats=["", "%Y", "%Y-%m", "%m-%d", "%H:%M",
                                  "%H:%M"],
                    offset_formats=["", "%Y", "%Y-%m", "%Y-%m-%d",
                                    "%Y-%m-%d", "%Y-%m-%d %H:%M"]))
        if len(set(x)) == 1:
            # A single time: some room on both sides
            span = 1 if x_mode != "Clock time" else 1 / 24
            ax.set_xlim(x[0] - span, x[0] + span)

        if color_mode != "None" and 1 < len(labelled) <= MAX_LEGEND:
            ax.legend(fontsize="small", frameon=False)

        ax.set_xlabel(xlabel, fontproperties=self.font)
        ax.set_ylabel((self.ylabel or "") + " (median)",
                      fontproperties=self.font)
        self.ylabel = None
        if opts["background"] == "White":
            set_white_background(self.fig, ax)

        self.start_plot()
