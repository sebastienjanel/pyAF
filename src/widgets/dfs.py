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

"""Window of the dynamic force spectroscopy: bonds (Bell-Evans, DHS and
Friddle-Noy-De Yoreo fits) or membrane tethers (Hochmuth and
Brochard-Wyart fits), see dfs_tools."""

import numpy
from qtpy import QtWidgets
from ..plots.PYAFPlot import PYAFPlot
from ..tools import gui_tools
from ..tools import misc_tools
from ..tools import dfs_tools
from ..tools.gui_tools import PYAFButton
from ..tools.gui_tools import PYAFButtonGroup
from ..tools.gui_tools import PYAFComboBox
from ..tools.gui_tools import PYAFInput
from ..tools.PYAFWidget import PYAFWidget
from .. import widgets_list
from .. import shared

COLUMNS = ["", "Model", "Points", "x [nm]", "koff [s⁻¹]",
           "ΔG‡ / feq", "R²"]
TETHER_COLUMNS = ["", "Model", "Points", "f₀ [pN]",
                  "ηeff [pN·s/μm] / a", "σ [μN/m]", "R²"]
TYPES = ("bonds", "tethers")


def number(value, error=None):
    """Value (with its standard error) as text, 3 significant digits."""
    if value is None or not numpy.isfinite(value):
        return "–"
    text = "%.3g" % value
    if error is not None and numpy.isfinite(error):
        text += " ± %.2g" % error
    return text


class DFSWidget(PYAFWidget):
    """Fits of the forces vs the loading rates of the files (plots tab) or
    of the groups (grouped plots tab) displayed in the plot: Bell-Evans (on
    the median forces), DHS and Friddle-Noy-De Yoreo (also on the median
    forces),
    see dfs_tools.
    """

    def __init__(self, parent):
        super().__init__(parent, "widget_dfs")

        self.smallfont = QtWidgets.QApplication.font()
        self.smallfont.setPointSize(gui_tools.small_size(12))

        self.VL = QtWidgets.QVBoxLayout()

        self.HL = QtWidgets.QHBoxLayout()
        self.GRP_buttons = PYAFButtonGroup(self, "GRP_buttons")
        self.RBT_single = QtWidgets.QRadioButton("Files (plots tab)")
        self.RBT_groups = QtWidgets.QRadioButton("Speeds (replicates tab)")
        self.GRP_buttons.addButton(self.RBT_single, 0)
        self.GRP_buttons.addButton(self.RBT_groups, 1)
        self.HL.addWidget(self.RBT_single)
        self.HL.addWidget(self.RBT_groups)
        self.HL.addStretch(1)

        # Kind of events: bonds (force vs loading rate) or tethers (force vs
        # retraction speed)
        self.HL_type = QtWidgets.QHBoxLayout()
        self.list_type = PYAFComboBox(self, "type")
        self.list_type.addItem("Bonds")
        self.list_type.addItem("Tethers")
        self.list_type.fit_to_contents()
        self.list_type.setToolTip(
            "Bonds: rupture forces vs loading rate (loading rates displayed "
            "in the Plots tab).\nTethers: force of the membrane tethers vs "
            "retraction speed: the last event of the curves\nclassified as "
            "a tether (slope and distance filters of the rows), median "
            "per file or replicate.")
        self.HL_type.addWidget(QtWidgets.QLabel("Type:"))
        self.HL_type.addWidget(self.list_type)
        self.HL_type.addStretch(1)

        # Model of the fit
        self.HL_model = QtWidgets.QHBoxLayout()
        self.list_model = PYAFComboBox(self, "model")
        self.bond_model_tooltip = (
            "Bell-Evans: F* = kBT/x ln(r x / (kBT koff)), linear in ln(r); "
            "to use unless the spectrum is curved.\nFitted on the median "
            "forces with their exact Bell-Evans expression.\n\nDHS "
            "(Dudko-Hummer-Szabo): curved spectrum (x decreases with the "
            "force), gives also the height\nof the barrier \u0394G\u2021; "
            "\u03bd = 1/2 for a cusp barrier, 2/3 for a linear-cubic one. "
            "Needs a wide range of loading rates.\n\nFriddle-Noy-De "
            "Yoreo: rebinding, plateau at the equilibrium force feq at low "
            "loading rates,\nthen Bell-Evans.\n\nAll the models are "
            "fitted on the median forces (the mean is pulled up by the "
            "multiple bonds\nand the nonspecific adhesions). DHS and "
            "Friddle-Noy-De Yoreo: 3 parameters, at least 4 points.")
        self.tether_model_tooltip = (
            "Hochmuth: f = f₀ + 2π ηeff v (small speeds), "
            "ηeff: effective viscosity\n(membrane and its friction on "
            "the cytoskeleton).\n\nBrochard-Wyart: f³ - f f₀² = "
            "a v (f ~ v^1/3 at large speeds),\na depends on the bending "
            "rigidity and on the viscosity. At least 3 points.\n\n"
            "f₀: static force of a tether, f₀ = 2π "
            "√(2κσ).")
        self.HL_model.addWidget(QtWidgets.QLabel("Model:"))
        self.HL_model.addWidget(self.list_model)
        self.HL_model.addStretch(1)

        # Method of the fit
        self.HL_method = QtWidgets.QHBoxLayout()
        self.list_method = PYAFComboBox(self, "method")
        self.list_method.addItem("Medians per file")
        self.list_method.addItem("Binned events")
        self.list_method.fit_to_contents()
        self.list_method.setToolTip(
            "Medians per file: one point per displayed file (or speed), at "
            "the median loading rate\nand the median force of its events "
            "(several files at different speeds).\n\nBinned events: the "
            "events of the displayed files are put in bins of loading rate\n"
            "with the same number of events; one point per bin, at its "
            "median loading rate and median force\n(uses the spread of the "
            "loading rates of a single speed).")
        self.IN_bins = PYAFInput(self, "bins", "bins", width=40)
        self.IN_bins.input.setValidator(
            misc_tools.validator("RI", bottom=3, top=100))
        self.IN_bins.changeValue(10)
        self.HL_method.addWidget(QtWidgets.QLabel("Fit points:"))
        self.HL_method.addWidget(self.list_method)
        self.HL_method.addWidget(self.IN_bins)
        self.HL_method.addStretch(1)
        self.WID_method = QtWidgets.QWidget()
        self.HL_method.setContentsMargins(0, 0, 0, 0)
        self.WID_method.setLayout(self.HL_method)

        # Bending rigidity of the membrane (tethers): tension and radius
        self.IN_kappa = PYAFInput(
            self, "kappa", "Bending rigidity κ [10⁻¹⁹ J]",
            width=60)
        self.IN_kappa.input.setValidator(misc_tools.validator("R", bottom=0))
        self.IN_kappa.setToolTip(
            "Bending rigidity of the membrane, to get the tension "
            "σ = f₀² / (8π²κ)\nand the radius "
            "of the tethers R = 2πκ / f₀ (empty: not "
            "computed).\nTypical values: 1 to 3 × 10⁻¹⁹ J "
            "(the value is used for the next fits).")
        self.HL_kappa = QtWidgets.QHBoxLayout()
        self.HL_kappa.setContentsMargins(0, 0, 0, 0)
        self.HL_kappa.addWidget(self.IN_kappa)
        self.HL_kappa.addStretch(1)
        self.WID_kappa = QtWidgets.QWidget()
        self.WID_kappa.setLayout(self.HL_kappa)

        # Plot of the tethers (the bonds are drawn in the Plots tab)
        self.canvas_resolution = parent.canvas_resolution
        sizes = [560 / self.canvas_resolution, 330 / self.canvas_resolution,
                 self.canvas_resolution]
        self.canvas = QtWidgets.QWidget()
        self.MPL_canvas = PYAFPlot(self, "tethers", self.canvas, sizes)
        self.MPL_canvas.setMinimumHeight(260)

        self.LB_info = QtWidgets.QLabel()
        self.LB_info.setWordWrap(True)

        self.tableWidget = QtWidgets.QTableWidget(0, len(COLUMNS))
        behavior = QtWidgets.QAbstractItemView.SelectRows
        self.tableWidget.setSelectionBehavior(behavior)
        self.tableWidget.horizontalHeader().setHighlightSections(False)
        self.tableWidget.setHorizontalHeaderLabels(COLUMNS)
        self.set_column_widths(False)
        self.tableWidget.horizontalHeader().setStretchLastSection(True)
        self.tableWidget.verticalHeader().hide()

        self.BT_get_dfs = PYAFButton(self, "get_dfs", "Fit")
        self.BT_remove = PYAFButton(self, "remove", "Remove selected")
        self.HL_buttons = QtWidgets.QHBoxLayout()
        self.HL_buttons.addWidget(self.BT_get_dfs)
        self.HL_buttons.addWidget(self.BT_remove)

        self.VL.addLayout(self.HL)
        self.VL.addLayout(self.HL_type)
        self.VL.addLayout(self.HL_model)
        self.VL.addWidget(self.WID_method)
        self.VL.addWidget(self.WID_kappa)
        self.VL.addWidget(self.LB_info)
        self.VL.addWidget(self.MPL_canvas, 2)
        self.VL.addWidget(self.tableWidget, 1)
        self.VL.addLayout(self.HL_buttons)
        self.setLayout(self.VL)

        self.fill_models()
        self.update_widget()

    def set_column_widths(self, tethers):
        """Widths of the columns of the table of the bonds or tethers."""
        widths = (30, 120, 50, 95, 150, 85, 50) if tethers \
            else (30, 175, 50, 110, 130, 120, 60)
        for col, width in enumerate(widths):
            self.tableWidget.setColumnWidth(col, width)

    def dfs_type(self):
        """Kind of events of the window: "bonds" or "tethers"."""
        return getattr(shared.exp, "dfs_type", "bonds")

    def fill_models(self):
        """Models of the type of events."""
        tethers = self.dfs_type() == "tethers"
        models = dfs_tools.TETHER_MODELS if tethers else dfs_tools.MODELS
        self.list_model.blockSignals(True)
        self.list_model.clear()
        for name, _ in models.values():
            self.list_model.addItem(name)
        self.list_model.fit_to_contents()
        self.list_model.blockSignals(False)
        self.list_model.setToolTip(self.tether_model_tooltip if tethers
                                   else self.bond_model_tooltip)

    def fits(self):
        """Fits of the type of events and of the mode."""
        mode = shared.exp.dfs_mode
        if self.dfs_type() == "tethers":
            return dfs_tools.get_tether_fits(mode)
        return dfs_tools.get_fits(mode)

    def kappa(self):
        """Bending rigidity [J], None if not given."""
        text = self.IN_kappa.input.text().replace(",", ".").strip()
        try:
            value = float(text)
        except ValueError:
            return None
        return value * 1e-19 if value > 0 else None

    def input_updated(self, val):
        """Do nothing here (the number of bins is read when fitting)."""

    def list_updated(self, name):
        """Type, model or method of the fit changed."""
        if name == "type":
            shared.exp.dfs_type = TYPES[self.list_type.currentIndex()]
            self.fill_models()
            self.update_plot()
        self.update_widget()

    def model(self):
        """Selected model."""
        models = dfs_tools.TETHER_MODELS if self.dfs_type() == "tethers" \
            else dfs_tools.MODELS
        return list(models)[max(self.list_model.currentIndex(), 0)]

    def method(self):
        """Selected method."""
        return "binned" if self.list_method.currentIndex() == 1 \
            else "medians"

    def update_plot(self):
        """Redraw the plot of the tethers, or the plot of the current tab
        (bonds)."""
        if self.dfs_type() == "tethers":
            self.MPL_canvas.update_plot()
        elif shared.exp.dfs_mode == "single":
            widgets_list.widget_results_single.update_MPL()
        else:
            widgets_list.widget_results_groups.update_MPL()

    def button_clicked(self, button):
        """Called when a button is clicked."""
        mode = shared.exp.dfs_mode

        if button == "get_dfs" and self.dfs_type() == "tethers":
            result = dfs_tools.new_tether_fit(mode, self.model(),
                                              self.kappa())
            if isinstance(result, str):
                QtWidgets.QMessageBox.warning(self, "Tethers", result)
                return
            dfs_tools.get_tether_fits(mode).append(result)
            self.update_widget()
            self.update_plot()
            warning = self.tether_warning(result)
            if warning:
                QtWidgets.QMessageBox.warning(self, "Tethers", warning)

        elif button == "get_dfs":
            if shared.exp.results_type != "loading_rates":
                QtWidgets.QMessageBox.warning(
                    self, "DFS", "Display the loading rates in the plots "
                    "tab to fit them.")
                return
            nbr_bins = self.IN_bins.get_int_value() or 10
            result = dfs_tools.new_fit(mode, self.method(), nbr_bins,
                                       self.model())
            if isinstance(result, str):
                QtWidgets.QMessageBox.warning(self, "DFS", result)
                return
            dfs_tools.get_fits(mode).append(result)
            self.update_widget()
            self.update_plot()
            warning = self.fit_warning(result)
            if result.get("bell_limit"):
                QtWidgets.QMessageBox.information(
                    self, "DFS", self.bell_limit_text(result))
            elif warning:
                QtWidgets.QMessageBox.warning(self, "DFS", warning)

        elif button == "GRP_buttons":
            if self.GRP_buttons.checkedId() == 0:
                shared.exp.dfs_mode = "single"
            elif self.GRP_buttons.checkedId() == 1:
                shared.exp.dfs_mode = "groups"
            self.update_widget()
            if self.dfs_type() == "tethers":
                self.update_plot()

        elif button == "remove":
            rows = sorted({item.row() for item in
                           self.tableWidget.selectionModel().selectedRows()},
                          reverse=True)
            fits = self.fits()
            for row in rows:
                del fits[row]
            self.update_widget()
            self.update_plot()

    def update_widget(self):
        """Update the GUI."""
        mode = shared.exp.dfs_mode
        if mode == "single":
            self.RBT_single.setChecked(True)
        else:
            self.RBT_groups.setChecked(True)

        tethers = self.dfs_type() == "tethers"
        self.list_type.setCurrentIndex(TYPES.index(self.dfs_type()))
        self.WID_method.setVisible(not tethers)
        self.WID_kappa.setVisible(tethers)
        self.MPL_canvas.setVisible(tethers)
        if tethers:
            self.update_tethers_table()
            return

        # For the DFS, the replicates are the speeds
        what = "speed" if mode == "groups" else "file"
        self.list_method.setItemText(0, "Medians per " + what)
        self.list_method.fit_to_contents()
        self.IN_bins.setEnabled(self.method() == "binned")
        nbr = len(dfs_tools.get_items(mode))
        formulas = {
            "bell": "F* = (kBT/x) ln(r x / (kBT koff)), on the median forces",
            "dhs_cusp": "DHS, \u03bd = 1/2, on the median forces",
            "dhs_cubic": "DHS, \u03bd = 2/3, on the median forces",
            "fnd": "Friddle-Noy-De Yoreo, on the median forces"}
        self.LB_info.setText(
            "Fit " + formulas[self.model()] + ", of the " + what + "s "
            "displayed in the plot (" + str(nbr) + " " + what +
            ("s" if nbr != 1 else "") + ").")

        fits = dfs_tools.get_fits(mode)
        self.tableWidget.setHorizontalHeaderLabels(COLUMNS)
        self.set_column_widths(False)
        self.tableWidget.setRowCount(0)
        for i, fit in enumerate(fits):
            self.tableWidget.insertRow(i)
            self.tableWidget.setRowHeight(i, 25)

            cb = gui_tools.CenteredCellCheckbox(self, "display_fit", i)
            self.tableWidget.setCellWidget(i, 0, cb)
            cb.checkbox.setChecked(bool(fit.get("display")))

            name = dfs_tools.MODELS[fit.get("model", "bell")][0]
            if fit["method"] == "binned":
                name += ", " + str(fit["nbr_bins"]) + " bins"
                if fit.get("bell_limit"):
                    name += " = Bell-Evans"
                elif self.fit_warning(fit):
                    name = "\u26a0 " + name
            if "dG" in fit:
                third = "\u221e (no curvature)" if fit.get("bell_limit") \
                    else number(fit["dG"], fit["sdG"]) + " kBT"
            elif "feq" in fit:
                third = "0 (no plateau)" if fit.get("bell_limit") \
                    else number(fit["feq"], fit["sfeq"]) + " pN"
            else:
                third = "–"
            texts = [name, number(fit.get("nbr_points")),
                     number(fit["x"] * 1e9, fit["sx"] * 1e9),
                     number(fit["koff"], fit["skoff"]), third,
                     number(fit.get("r2"))]
            tooltip = self.tooltip(fit)
            for col, text in enumerate(texts, start=1):
                label = QtWidgets.QLabel(text)
                label.setFont(self.smallfont)
                label.setToolTip(tooltip)
                self.tableWidget.setCellWidget(
                    i, col, gui_tools.CenteredCellwidget(label))

    def update_tethers_table(self):
        """Information and table of the fits of the tethers."""
        mode = shared.exp.dfs_mode
        what = "replicate" if mode == "groups" else "file"
        formulas = {"hochmuth": "f = f₀ + 2π ηeff v",
                    "brochard": "f³ - f f₀² = a v"}
        self.LB_info.setText(
            "Fit " + formulas[self.model()] + " of the median force of the "
            "tethers of each " + what + " displayed in the table, at its "
            "retraction speed v.")

        self.tableWidget.setHorizontalHeaderLabels(TETHER_COLUMNS)
        self.set_column_widths(True)
        self.tableWidget.setRowCount(0)
        for i, fit in enumerate(dfs_tools.get_tether_fits(mode)):
            self.tableWidget.insertRow(i)
            self.tableWidget.setRowHeight(i, 25)
            cb = gui_tools.CenteredCellCheckbox(self, "display_fit", i)
            self.tableWidget.setCellWidget(i, 0, cb)
            cb.checkbox.setChecked(bool(fit.get("display")))

            name = dfs_tools.TETHER_MODELS[fit["model"]][0]
            if self.tether_warning(fit):
                name = "⚠ " + name
            if fit["model"] == "hochmuth":
                second = number(fit["eta"], fit["seta"])
            else:
                second = "a = " + number(fit["a"], fit["sa"])
            sigma = fit.get("sigma")
            texts = [name, number(fit["nbr_points"]),
                     number(fit["f0"], fit["sf0"]), second,
                     number(sigma * 1e6) if sigma is not None else "–",
                     number(fit.get("r2"))]
            tooltip = self.tether_tooltip(fit)
            for col, text in enumerate(texts, start=1):
                label = QtWidgets.QLabel(text)
                label.setFont(self.smallfont)
                label.setToolTip(tooltip)
                self.tableWidget.setCellWidget(
                    i, col, gui_tools.CenteredCellwidget(label))

    @staticmethod
    def tether_warning(fit):
        """Text if the tethers fit does not describe the data."""
        if fit["model"] == "hochmuth" and fit["eta"] <= 0:
            return ("The force does not increase with the speed: no "
                    "viscosity (ηeff ≤ 0).")
        if fit["f0"] <= 0:
            return ("f₀ ≤ 0: the static force is not determined "
                    "by these points (speeds too high?).")
        r2 = fit.get("r2", numpy.nan)
        if numpy.isfinite(r2) and r2 < 0.5 and fit["nbr_points"] > 2:
            return ("The curve describes the points poorly (R² = "
                    "%.2g): the parameters are not reliable." % r2)
        return ""

    @staticmethod
    def tether_tooltip(fit):
        """Details of a tethers fit."""
        f0 = number(fit["f0"], fit["sf0"])
        if fit["model"] == "hochmuth":
            text = ("Hochmuth: f = f₀ + 2π ηeff v\n"
                    "f₀ = " + f0 + " pN\nηeff = " +
                    number(fit["eta"], fit["seta"]) + " pN·s/μm (" +
                    number(fit["eta"] * 1e-6) + " N·s/m)\n")
        else:
            text = ("Brochard-Wyart: f³ - f f₀² = a v\n"
                    "f₀ = " + f0 + " pN\na = " +
                    number(fit["a"], fit["sa"]) + " pN³·s/μm\n")
        if fit.get("sigma") is not None:
            text += ("With κ = " + number(fit["kappa"] * 1e19) +
                     " × 10⁻¹⁹ J: tension σ = "
                     "f₀² / (8π²κ) = " +
                     number(fit["sigma"] * 1e6) + " μN/m, radius R = "
                     "2πκ / f₀ = " +
                     number(fit["radius"] * 1e9) + " nm\n")
        text += ("R² = " + number(fit["r2"]) + "\n" +
                 str(fit["nbr_points"]) + " points, " +
                 str(fit["nbr_events"]) + " tethers")
        if fit.get("nbr_no_speed"):
            text += ("\n" + str(fit["nbr_no_speed"]) + " files without "
                     "retraction speed not used")
        if not numpy.isfinite(fit["sf0"]):
            text += "\nNo standard errors (too few points)"
        return text

    @staticmethod
    def bell_limit_text(fit):
        """Explanation of a fit that reduced to Bell-Evans."""
        if fit.get("model") == "fnd":
            return ("No plateau at low loading rates: feq = 0, the "
                    "Friddle-Noy-De Yoreo model is then Bell-Evans (same "
                    "curve).\nNo rebinding is seen in these data: "
                    "Bell-Evans is enough.")
        return ("No curvature: \u0394G\u2021 goes to its maximum, the DHS "
                "model is then Bell-Evans (same curve).\nThe spectrum is "
                "linear in ln(r): Bell-Evans is enough (a wider range of "
                "loading rates may show a curvature).")

    @staticmethod
    def fit_warning(fit):
        """Text if the fit does not describe the data (empty if fine)."""
        if fit.get("model", "bell") == "bell" and fit.get("a", 1) <= 0:
            return ("The force does not increase with the loading rate: no "
                    "Bell-Evans parameters.")
        if fit.get("at_bound"):
            return ("Parameter at the limit of its range (" +
                    ", ".join(fit["at_bound"]) + "): the model does not "
                    "describe these points (the force should increase with "
                    "the loading rate,\nwith a curvature for DHS or a "
                    "plateau at low loading rates for Friddle-Noy-De "
                    "Yoreo). The curve is not reliable.")
        r2 = fit.get("r2", numpy.nan)
        if numpy.isfinite(r2) and r2 < 0.5:
            return ("The curve describes the points poorly (R\u00b2 = %.2g): "
                    "the model does not fit these data (the force should "
                    "increase with the loading rate).\nThe parameters are "
                    "not reliable." % r2)
        return ""

    @staticmethod
    def tooltip(fit):
        """Details of a fit."""
        temps = fit["temperatures"]
        temp = number(fit["temperature"] - 273.15) + " °C"
        if temps[1] - temps[0] > 0.01:
            temp += " (mean of " + number(temps[0] - 273.15) + " to " + \
                number(temps[1] - 273.15) + " °C)"
        model = fit.get("model", "bell")
        x = number(fit["x"] * 1e9, fit["sx"] * 1e9)
        koff = number(fit["koff"], fit["skoff"])
        if model == "bell":
            text = ("Bell-Evans: F* = kBT/x ln(r x / (kBT koff))\n"
                    "Linear fit F = a ln(r) + b (F in N, r in N/s) of the "
                    "median forces:\na = " + number(fit["a"], fit["sa"]) +
                    " N, b = " + number(fit["b"], fit["sb"]) + " N\n")
            if fit.get("median_exact"):
                text += ("x and koff fitted with the exact median of the "
                         "Bell-Evans distribution\n(F = kBT/x ln(1 + ln2 "
                         "r x / (kBT koff)); the line gives koff / ln 2)\n")
            text += "x = " + x + " nm\nkoff = " + koff + " s⁻¹\n"
        elif model in dfs_tools.NU:
            text = ("DHS, \u03bd = %.3g, fitted on the median forces "
                    "(exact median of the model):\n"
                    "x = " % fit["nu"] + x + " nm\nkoff = " + koff +
                    " s⁻¹\n\u0394G\u2021 = " +
                    number(fit["dG"], fit["sdG"]) + " kBT\n")
        else:
            text = ("Friddle-Noy-De Yoreo, fitted on the median forces:\n"
                    "x = " + x + " nm\nkoff = " + koff + " s⁻¹\n"
                    "feq = " + number(fit["feq"], fit["sfeq"]) + " pN\n"
                    "\u0394Gbu = feq\u00b2 / (2 kc) = " +
                    number(fit["dGbu"]) + " kBT, with the spring constant "
                    "of the cantilever\n(kc = " + number(fit["kc"]) +
                    " N/m; the linker makes the effective kc softer and "
                    "\u0394Gbu larger)\n")
        text += ("R² = " + number(fit["r2"]) + ", T = " + temp + "\n" +
                 str(fit["nbr_points"]) + " points, " +
                 str(fit["nbr_events"]) + " events")
        if fit["nbr_negative"]:
            text += "\n" + str(fit["nbr_negative"]) + \
                " events with a loading rate ≤ 0 not used (log)"
        if model == "bell" and fit["a"] <= 0:
            text += ("\nThe force does not increase with the loading rate "
                     "(a ≤ 0): no x and koff")
        if fit.get("bell_limit"):
            text += "\n" + DFSWidget.bell_limit_text(fit)
        if fit.get("at_bound"):
            text += ("\nParameter at the limit of its range (" +
                     ", ".join(fit["at_bound"]) + "): the data do not "
                     "determine it (curvature or plateau not visible?)")
        if not numpy.isfinite(fit["sx"]):
            text += "\nNo standard errors (too few points)"
        return text

    def checkbox_clicked(self, checkbox, row):
        """Hides or displays a fit."""
        if checkbox == "display_fit":
            row = int(row)
            value = self.tableWidget.cellWidget(row, 0).checkbox.isChecked()
            self.fits()[row]["display"] = value
            self.update_plot()
