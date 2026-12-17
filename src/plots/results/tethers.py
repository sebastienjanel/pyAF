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

"""Force of the tethers vs the retraction speed (DFS window, type Tethers):
the tethers of each displayed file (or replicate), their median with the
quartiles, and the fits of dfs_tools (Hochmuth, Brochard-Wyart)."""

import numpy

from .plot_results import PlotResults
from .single import FIT_COLORS, set_white_background
from ... import shared
from ...experiment import get_violin_options
from ...tools import dfs_tools
from ...gui_styles import theme_handler


class PlotTethers(PlotResults):
    """Tether force vs retraction speed."""

    def __init__(self, parent):
        super().__init__(parent)
        self.xlabel = None
        self.ylabel = None
        self.plot_fig()

    def plot_fig(self):
        """Draw the tethers, their medians and the fits."""
        mode = shared.exp.dfs_mode
        opts = get_violin_options(shared.exp, mode)
        ax = self.axes
        self.fig.set_frameon(opts["background"] == "White")
        items = [item for item in dfs_tools.tether_items(mode)
                 if item[1].size and numpy.isfinite(item[2])]

        if not items:
            what = "replicates" if mode == "groups" else "files"
            ax.text(0.5, 0.5, "Tick " + what + " with tethers in the table",
                    ha="center", va="center", transform=ax.transAxes)
            ax.set_xticks([])
            ax.set_yticks([])
        else:
            speeds = [item[2] for item in items]
            # Spread of the tethers of a point around its speed
            spread = 0.01 * (max(speeds) - min(speeds) or max(speeds))
            rng = numpy.random.default_rng(0)
            # Edges and error bars visible on the dark background
            dark = theme_handler.current_theme == "Dark" and \
                opts["background"] != "White"
            edge = "0.85" if dark else "black"
            # Range of the forces: the outliers (far above the quartiles)
            # would flatten the medians, they are counted in the legend
            top = max(q3 + 3 * (q3 - q1) for q1, q3 in
                      (numpy.percentile(item[1], [25, 75]) for item in items))
            for name, forces, speed, color, _ in items:
                ax.scatter(speed + rng.uniform(-spread, spread, forces.size),
                           forces, s=8, color=color, alpha=0.35,
                           linewidths=0, zorder=2)
                q1, median, q3 = numpy.percentile(forces, [25, 50, 75])
                above = int(numpy.count_nonzero(forces > top * 1.05))
                label = name + " (n=" + str(forces.size)
                if above:
                    label += ", " + str(above) + " above the plot"
                label += ")"
                ax.errorbar(speed, median, yerr=[[median - q1], [q3 - median]],
                            fmt="o", markersize=8, color=color,
                            markeredgecolor=edge, ecolor=edge,
                            elinewidth=1, capsize=3, zorder=4, label=label)
            self.plot_fits(ax, max(speeds))
            if opts["legend"]:
                ax.legend(fontsize="small", loc="upper left")
            else:
                handles, labels = ax.get_legend_handles_labels()
                kept = [(h, lab) for h, lab in zip(handles, labels)
                        if lab.startswith("Fit ")]
                if kept:
                    ax.legend([h for h, _ in kept], [lab for _, lab in kept],
                              fontsize="small", loc="upper left")
            ax.set_xlim(left=0)
            ax.set_ylim(0, top * 1.05)

        ax.set_xlabel("Retraction speed [μm/s]", fontproperties=self.font)
        ax.set_ylabel("Tether force [pN]", fontproperties=self.font)
        if opts["background"] == "White":
            set_white_background(self.fig, ax)
        self.start_plot()

    def plot_fits(self, ax, max_speed):
        """Curves of the displayed fits, from 0 to the largest speed."""
        speeds = numpy.linspace(0, max_speed * 1.05, 200)
        for number, fit in enumerate(
                dfs_tools.get_tether_fits(shared.exp.dfs_mode), start=1):
            if not fit.get("display"):
                continue
            color = FIT_COLORS[(number - 1) % len(FIT_COLORS)]
            name = dfs_tools.TETHER_MODELS[fit["model"]][0]
            label = "Fit %d (%s): $f_0$ = %.3g pN" % (number, name, fit["f0"])
            if fit["model"] == "hochmuth":
                label += ", $\\eta_{eff}$ = %.3g pN s/μm" % fit["eta"]
            ax.plot(speeds, dfs_tools.tether_force(fit, speeds), "-",
                    color=color, linewidth=2, zorder=5, label=label)
