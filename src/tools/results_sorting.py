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

"""Tools used to fetch and sort the results."""

import numpy
from .. import shared
from ..tools import math_tools
from ..tools import curve_tools
from ..tools import event_filter_tools
from .. import widgets_list

# Results of the viscoelasticity (Ting fit): name in the lists, label of
# the plots (displayed values: value * factor), name and unit in the
# exports (SI), column name in the R export
VISCO_TYPES = {
    "visco_e0": {"name": "E\u2080", "label": "E\u2080 [kPa]",
                 "factor": 1e-3, "export": "E0 (Pa)", "column": "visco_e0"},
    # Storage and loss moduli of the power law, at the frequency of the maps
    # of each file (1 Hz by default)
    "visco_storage": {"name": "E\u2032", "label": "E\u2032 [kPa]",
                      "factor": 1e-3, "export": "Storage modulus E' (Pa)",
                      "column": "visco_storage"},
    "visco_loss": {"name": "E\u2033", "label": "E\u2033 [kPa]",
                   "factor": 1e-3, "export": "Loss modulus E'' (Pa)",
                   "column": "visco_loss"},
    "visco_fluidity": {"name": "Fluidity", "label": "Fluidity",
                       "factor": 1.0, "export": "Fluidity",
                       "column": "fluidity"},
    "visco_tan_delta": {"name": "Loss tangent",
                        "label": "tan \u03b4", "factor": 1.0,
                        "export": "Loss tangent (tan delta)",
                        "column": "tan_delta"},
}


# Breakthroughs of supported lipid bilayers (first one of each curve)
BREAKTHROUGH_TYPES = {
    "breakthrough_force": {"name": "Breakthrough force", "label": "Fb [nN]",
                           "factor": 1e9, "export": "Breakthrough force (N)",
                           "column": "breakthrough_force"},
    "breakthrough_thickness": {"name": "Breakthrough jump",
                               "label": "Jump [nm]", "factor": 1.0,
                               "export": "Breakthrough jump (nm)",
                               "column": "breakthrough_jump"},
}

# Indentation reached by the curves in the elasticity fit
INDENTATION_TYPES = {
    "indentation_depth": {"name": "Indentation", "label": "Indentation [nm]",
                          "factor": 1.0, "export": "Indentation (nm)",
                          "column": "indentation"},
}

# Brush model of the cells (with the elasticity)
BRUSH_TYPES = {
    "brush_modulus": {"name": "Elasticity (brush model)",
                      "label": "E [kPa]", "factor": 1e-3,
                      "export": "Elasticity of the body (Pa)",
                      "column": "brush_modulus"},
    "brush_length": {"name": "Brush length", "label": "Brush length [nm]",
                     "factor": 1.0, "export": "Brush length (nm)",
                     "column": "brush_length"},
    "brush_density": {"name": "Grafting density",
                      "label": "Grafting density [\u00b5m\u207b\u00b2]",
                      "factor": 1.0,
                      "export": "Grafting density (1/um2)",
                      "column": "grafting_density"},
}

# Microrheology, at the frequency of the maps of each file
MICRORHEO_TYPES = {
    "microrheo_storage": {"name": "G\u2032",
                          "label": "G\u2032 [kPa]", "factor": 1e-3,
                          "export": "Storage modulus G' (Pa)",
                          "column": "microrheo_storage"},
    "microrheo_loss": {"name": "G\u2033",
                       "label": "G\u2033 [kPa]", "factor": 1e-3,
                       "export": "Loss modulus G'' (Pa)",
                       "column": "microrheo_loss"},
    "microrheo_crossover": {"name": "Crossover frequency G\u2032 = G\u2033",
                            "label": "Crossover frequency [Hz]",
                            "factor": 1.0,
                            "export": "Crossover frequency (Hz)",
                            "column": "microrheo_crossover"},
    "microrheo_tan_delta": {"name": "Loss tangent (microrheology)",
                            "label": "tan \u03b4", "factor": 1.0,
                            "export": "Loss tangent G''/G'",
                            "column": "microrheo_tan_delta"},
}

# Plant cells (see compute_tools.plant)
PLANT_TYPES = {
    "plant_k_as": {"name": "Apparent stiffness k\u2090\u209b",
                   "label": "$k_\\mathrm{as}$ [N/m]",
                   "factor": 1.0, "export": "Apparent stiffness (N/m)",
                   "column": "plant_k_as"},
    "plant_modulus": {"name": "Wall modulus E (Yamasaki)",
                      "label": "E [MPa]", "factor": 1e-6,
                      "export": "Wall modulus (Pa)",
                      "column": "plant_wall_modulus"},
    "plant_pressure": {"name": "Turgor pressure P (Yamasaki)",
                       "label": "P [MPa]", "factor": 1e-6,
                       "export": "Turgor pressure (Pa)",
                       "column": "plant_pressure"},
    "plant_tau": {"name": "Dimensionless pressure \u03c4",
                  "label": "\u03c4", "factor": 1.0,
                  "export": "Dimensionless pressure tau",
                  "column": "plant_tau"},
    "plant_pressure_hertz": {"name": "Turgor pressure P (E Hertz)",
                             "label": "P [MPa]", "factor": 1e-6,
                             "export": "Turgor pressure from E Hertz (Pa)",
                             "column": "plant_pressure_hertz"},
    "plant_strain": {"name": "Wall strain \u03a3\u03b5",
                     "label": "\u03a3\u03b5", "factor": 1.0,
                     "export": "Wall strain (sum of the axes)",
                     "column": "plant_strain"},
}

# Results with one value per pixel (map), with the computation they need
PIXEL_TYPES = {**{name: dict(values, calculated="visco_calculated")
                  for name, values in VISCO_TYPES.items()},
               **{name: dict(values, calculated="microrheo_calculated")
                  for name, values in MICRORHEO_TYPES.items()},
               **{name: dict(values, calculated="breakthrough_calculated")
                  for name, values in BREAKTHROUGH_TYPES.items()},
               **{name: dict(values, calculated="brush_calculated")
                  for name, values in BRUSH_TYPES.items()},
               **{name: dict(values, calculated="stiffness_calculated")
                  for name, values in INDENTATION_TYPES.items()},
               **{name: dict(values, calculated="plant_calculated")
                  for name, values in PLANT_TYPES.items()}}



def summary(values):
    """Mean, median and standard deviation of the finite values (the
    curves without value, nan, are not counted, as in the violins); nan
    without finite value."""
    values = numpy.asarray(values, dtype=float).ravel()
    values = values[numpy.isfinite(values)]
    if values.size == 0:
        return [numpy.nan] * 3
    return [float(numpy.mean(values)), float(numpy.median(values)),
            float(numpy.std(values))]

class GetResults:
    """Results fetching class."""

    def __init__(self, export=None, force_type=None):
        # Can be set to "single" or "groups"
        self.export = export

        if force_type is not None:
            if not export:
                # Meshgrids
                self.type = force_type
        else:
            # Results (histograms)
            if shared.exp.results_type is not None:
                self.type = shared.exp.results_type
            else:
                self.type = None

        self.data = None

        self.roi_id = None
        self.slice_nbr = None
        self.corr = None
        self.select = None
        self.log = None

        self.filter_dist_min = None
        self.filter_dist_max = None
        self.filter_dist_keep = None

        self.filter_slope_min = None
        self.filter_slope_max = None
        self.filter_class = 0
        # Class filter used instead of the one of the file or of the row
        # (tethers of the DFS window)
        self.class_override = None

    def load_data(self, data_id=None, result_id=None):
        """Define some variables."""
        if data_id is not None and result_id is None:
            self.data = shared.exp.list[data_id]

            self.filter_dist_min = self.data.events_results_filter_dist_min
            self.filter_dist_max = self.data.events_results_filter_dist_max
            self.filter_dist_keep = self.data.events_results_filter_dist_keep

            self.filter_slope_min = self.data.events_results_filter_slope_min
            self.filter_slope_max = self.data.events_results_filter_slope_max
            self.filter_class = self.data.events_results_filter_class

            self.roi_id = 0  # No Roi
            self.slice_nbr = 0  # No slice

            if self.class_override is not None:
                self.filter_class = self.class_override

        elif data_id is None and result_id is not None:
            result = shared.exp.results_list[result_id]
            self.data = shared.exp.list[result.data_id]

            self.filter_dist_min = result.filter_dist_min
            self.filter_dist_max = result.filter_dist_max
            self.filter_dist_keep = result.filter_dist_keep

            self.filter_slope_min = result.filter_slope_min
            self.filter_slope_max = result.filter_slope_max
            # Rows of the projects saved before the class filter: all
            self.filter_class = getattr(result, "filter_class", 0)

            self.slice_nbr = result.slice
            self.roi_id = result.roi
            self.corr = result.sub_type
            self.select = result.dist_to_joc

            if self.class_override is not None:
                self.filter_class = self.class_override

    def get_results_single(
            self, data_id=None, result_id=None, force_type=None):
        """
        Get the results for a single file.

        """

        # Used by DFS widget and exporting
        if force_type is not None:
            self.type = force_type

        self.load_data(data_id, result_id)

        self.log = shared.exp.hist_log

        result = []
        forces = []
        lr = []

        if self.type == "stiffness":
            result = self.prepare_stiffness()
        elif self.type == "work":
            result = self.prepare_work()
        elif self.type == "rupture_force":
            result = self.prepare_rupture_force1()
        elif self.type == "events_forces":
            result = self.prepare_event_forces()
        elif self.type == "events_per_curve":
            result = self.prepare_events_per_curve()
        elif self.type == "events_rupture_force":
            result = self.prepare_rupture_force2()
        elif self.type == "loading_rates":
            forces, lr = self.prepare_loading_rates()
            if self.export in ("single", "r_format"):
                # Rows of the export
                result = forces
            else:
                result = [forces, lr]
        elif self.type == "events_distance":
            result = self.prepare_events_distance()
        elif self.type in PIXEL_TYPES:
            result = self.prepare_pixel_values()

        result = self.remove_zeros(result)

        if self.export == "r_format":
            return result

        if self.export == "single":
            # Return for single export function
            return result

        else:
            if self.type == "loading_rates":
                forces, lr = result[0], result[1]

        # Normal data fetching
        if self.type != "loading_rates":
            if len(result) == 0:
                val = numpy.nan
                return [[], [val, val, val, 0]]

            else:
                values = summary(result) + [0]

                return [numpy.array(result), values]

        elif self.type == "loading_rates":
            if len(forces) == 0:
                val = numpy.nan
                return [[[], []], [val, val, val, 0]]

            else:
                values = summary(lr) + [0]

                return [[forces, lr], values]

    def get_results_groups(self, force_type=None):
        """Gets the results for a group."""
        # Used by DFS widget and exporting
        if force_type is not None:
            self.type = force_type

        values = []
        groups = []
        groups_forces = []
        groups_lr = []
        for i in range(len(shared.exp.groups_list)):
            groups.append([])
            # For loading rates
            groups_forces.append([])
            groups_lr.append([])

        for i in range(len(shared.exp.results_list)):
            res = shared.exp.results_list[i]

            if res.group != 0:
                if self.export != "groups":
                    # Get the values from single_data which has already been
                    # prepared. Is really faster
                    if shared.single_data is not None:
                        result = shared.single_data[i]
                    else:
                        # When the refresh at load checkbox is unclicked,
                        # single data is still set to None. Return nothing
                        # in this case.
                        result = []
                else:
                    # Refetch the data for exporting
                    result = self.get_results_single(result_id=i)[0]

                if self.type != "loading_rates":
                    groups[res.group].extend(result)
                else:
                    groups_forces[res.group].extend(result[0])
                    groups_lr[res.group].extend(result[1])

                if widgets_list.widget_progressbar is not None:
                    widgets_list.widget_progressbar.update()

        # No values: NaN
        val = numpy.nan
        if self.type != "loading_rates":
            for i in range(len(groups)):
                if groups[i]:
                    values.append(summary(groups[i]) + [val])
                else:
                    values.append([val, val, val, val])

        elif self.type == "loading_rates":
            for i in range(len(groups)):
                if groups_forces[i]:
                    values.append(summary(groups_lr[i]) + [val])

                    groups[i] = numpy.array([groups_forces[i], groups_lr[i]])
                else:
                    values.append([val, val, val, val])
        # print(f"Groups:{[groups, values]}")
        return [groups, values]

    def prepare_stiffness(self):
        """Get the stiffness results."""
        dt = self.data

        if (not self.corr and dt.stiffness_calculated is False) or \
                (self.corr and dt.stiffness_corrected is False):
            return []

        if self.slice_nbr is not None:
            if self.slice_nbr == 0:
                slice_nbr = None
            else:
                slice_nbr = self.slice_nbr - 1

        if not self.log:
            if self.data.used_stiffness_model_selected == 3:
                factor = 1.0  # In N/m
            else:
                factor = 1e-3  # In kPa
        else:
            # Log(E [Pa])
            factor = 1.0

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                # Filter out discarded curves
                if dt.discarded_curves[i][j] == 0:
                    # Filter out by ROI
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        if not self.corr:
                            array_vals = dt.stiffness_array[i][j]
                        else:
                            array_vals = dt.stiffness_corrected_array[i][j]

                        # Filter by slice
                        if slice_nbr is None:
                            # Take all the slices
                            therange = list(range(0, len(array_vals)))

                        else:
                            # Take only one slice (if present)
                            if len(array_vals) > slice_nbr:
                                therange = list(range(slice_nbr, slice_nbr + 1))
                            else:
                                # Do nothing
                                therange = list(range(0))

                        # Take all the values
                        for k in therange:
                            # Fetch the data
                            found = False
                            if not self.log:
                                array.append(array_vals[k])
                                found = True
                            elif self.log:
                                if array_vals[k] > 0:
                                    array.append(array_vals[k])
                                    found = True

                            # To export the data to a file, prepare the array
                            if self.export == "single" and found:
                                export_array.append(
                                    [index, i, j, k, array[-1]])

                            if self.export == "r_format" and found:
                                export_array.append(
                                    [index, i, j, array[-1], k])

                    index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        # Returning for export function
        if self.export == "single" or self.export == "r_format":
            return export_array

        else:
            # Normal return
            if self.log:
                return numpy.log10(numpy.array(array) * factor)
            else:
                return numpy.array(array) * factor

    def prepare_work(self):
        """Get the work."""
        dt = self.data

        if dt.work_and_rupture_force1_calculated is False:
            return []

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        value = float(dt.work[i][j])
                        # No jump of contact found: exported as nan, not in
                        # the plots
                        if numpy.isfinite(value):
                            array.append(value)

                        if self.export == "single" or self.export == "r_format":
                            export_array.append([index, i, j, value])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        else:
            return numpy.array(array) * 1e15  # in fJ

    def prepare_pixel_values(self):
        """Results with one value per curve: viscoelasticity (E0, fluidity
        or loss tangent) or breakthrough (force or jump of the first
        breakthrough).

        The curves without value (fit failed, no breakthrough: nan) are not
        in the values of the plots; they are exported as nan.
        """
        dt = self.data
        settings = PIXEL_TYPES[self.type]

        if not getattr(dt, settings["calculated"]):
            return []

        values = getattr(dt, self.type)
        factor = settings["factor"]
        export = self.export in ("single", "r_format")
        if self.roi_id != 0:
            roi_vals = dt.roi_list[self.roi_id - 1].values

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0 and \
                        (self.roi_id == 0 or
                         math_tools.in_list(roi_vals, [i, j])):
                    value = float(values[i][j])
                    if export:
                        export_array.append([index, i, j, value])
                    elif numpy.isfinite(value):
                        array.append(value * factor)
                index += 1

        if export:
            return export_array
        return numpy.array(array)

    def prepare_rupture_force1(self):
        """Get the rupture forces."""
        dt = self.data

        if dt.work_and_rupture_force1_calculated is False:
            return []

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        val = float(dt.rupture_force1[i][j])
                        # No jump of contact found: exported as nan, not in
                        # the plots
                        if numpy.isfinite(val):
                            array.append(val)

                        if self.export == "single" or self.export == "r_format":
                            export_array.append([index, i, j, val])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        else:
            return numpy.array(array) * 1e12  # in pN

    def prepare_event_forces(self):
        """Get the event forces."""
        dt = self.data

        if dt.events_calculated is False:
            return []

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        forces = self.get_data_from_curve(
                            i, j, "forces_per_curve")

                        if forces:
                            array.extend(forces)

                        if self.export == "single" or self.export == "r_format":
                            events = self.get_data_from_curve(
                                i, j, "kept_events")
                            for force, z in zip(forces, events):
                                export_array.append([index, i, j, force, z])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        else:
            return numpy.array(array) * 1e12  # in pN

    def prepare_events_per_curve(self):
        """Get the number of events per curve."""
        dt = self.data

        if dt.events_calculated is False:
            return []

        tp = "events_per_curve"
        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        nbr = self.get_data_from_curve(i, j, tp)

                        array.append(nbr)

                        if self.export == "single" or self.export == "r_format":
                            export_array.append([index, i, j, nbr])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        return numpy.array(array)

    def prepare_rupture_force2(self):
        """Get the largest event force of each curve (the curves without
        events have no value)."""
        dt = self.data

        if dt.events_calculated is False:
            return []

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        forces = self.get_data_from_curve(
                            i, j, "forces_per_curve")

                        if forces:
                            array.append(max(forces))

                            if self.export in ("single", "r_format"):
                                export_array.append(
                                    [index, i, j, max(forces)])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        return numpy.array(array) * 1e12  # in pN

    def prepare_events_distance(self):
        """Get the distances to joc for the events."""
        dt = self.data

        if dt.events_calculated is False:
            return []

        array = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        res = self.get_data_from_curve(
                            i, j, "events_distance")

                        if res:
                            array.extend(res)

                        if self.export == "single" or self.export == "r_format":
                            events = self.get_data_from_curve(
                                i, j, "kept_events")
                            if self.select == 1:
                                # Only the last event
                                events = events[:1]
                            for dist, z in zip(res, events):
                                export_array.append([index, i, j, dist, z])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array

        else:
            return numpy.array(array) * 1e9  # in nm

    def prepare_loading_rates(self):
        """Get the loading rates."""
        dt = self.data

        if dt.loading_rates_calculated is False:
            return [], []

        array_forces = []
        array_lr = []
        export_array = []
        index = 0
        for i in range(dt.nbr_pixels_x):
            for j in range(dt.nbr_pixels_y):
                if dt.discarded_curves[i][j] == 0:
                    if self.roi_id != 0:
                        roi_vals = dt.roi_list[self.roi_id - 1].values
                        inlist = math_tools.in_list(roi_vals, [i, j])

                    if self.roi_id == 0 or inlist:
                        forces, lr = self.get_data_from_curve(i, j,
                                                              "loading_rates")

                        if lr:
                            array_forces.extend(forces)
                            array_lr.extend(lr)

                        if self.export == "single" or self.export == "r_format":
                            events = self.get_data_from_curve(
                                i, j, "kept_events")
                            for loading_rate, force, z in zip(
                                    lr, forces, events):
                                export_array.append(
                                    [index, i, j, loading_rate, z, force])

                index += 1

            if widgets_list.widget_progressbar is not None:
                widgets_list.widget_progressbar.update()

        if self.export == "single" or self.export == "r_format":
            # Returning for export function
            return export_array, []

        else:
            return numpy.array(
                array_forces) * 1e12, numpy.array(array_lr) * 1e12

    def get_data_from_curve(self, i, j, type_of_data):
        """Get the wanted data from a curve.

        Filtering can be done by slope or distance limit.
        """
        # No event: the curve is not needed (most of the curves of a map)
        if len(self.data.events_forces[i][j]) == 0:
            if type_of_data == "events_per_curve" or \
                    type_of_data == "events_rupture_force":
                return 0
            if type_of_data == "loading_rates":
                return [], []
            return []

        _, retraction, _, _,  _, _ = \
            curve_tools.get_curve(self.data, [i, j], mode="results_sorting")

        if retraction is None:
            if type_of_data == "kept_events":
                return []
            if type_of_data == "events_per_curve":
                return 0
            elif type_of_data == "forces_per_curve":
                return []
            elif type_of_data == "events_rupture_force":
                return 0
            elif type_of_data == "events_distance":
                return []
            elif type_of_data == "loading_rates":
                return [], []

        joc2_real = self.data.events_jocs2_real[i, j]

        re = curve_tools.get_force_curves(retraction[0], retraction[1],
                                          joc2_real, self.data.spring_constant)

        ret_pos = self.data.retraction_positions[i, j][0]

        # Get distance between two points on the curve
        xdist = math_tools.get_x_dist(re[0], ret_pos)

        if xdist is None:
            # Some corrupted curves have bad data with no distance between
            # points. Return default (empty) values.
            tp = type_of_data
            if tp == "forces_per_curve" or tp == "loading_rates":
                return [], []
            elif tp == "events_per_curve" or tp == "events_rupture_force":
                return 0
            elif tp == "events_distance" or tp == "kept_events":
                return []

        forces = self.data.events_forces[i][j]
        event_pos = self.data.events_positions_middle[i][j]
        dist_to_joc = self.data.events_forces_distance[i][j]
        slopes = self.data.events_slopes[i][j]
        classes = self.data.events_classes[i][j]

        # Make sure positions are integers.
        event_pos = event_pos.astype("uint32")

        def keep(z):
            """True if the event z of the curve passes the filters."""
            return self.filter_event(
                re[0][event_pos[z]], slopes[z], classes[z], z)

        if type_of_data == "kept_events":
            # Indexes of the events kept by the filters
            return [z for z in range(len(forces)) if keep(z)]

        if type_of_data == "events_per_curve":
            nbr_events = 0

            for z in range(len(forces)):
                if keep(z):
                    nbr_events += 1

            return nbr_events

        elif type_of_data == "forces_per_curve":
            resforces = []

            for z in range(len(forces)):
                if keep(z):
                    resforces.append(forces[z])

            return resforces

        elif type_of_data == "events_rupture_force":
            force = 0
            for z in range(len(forces)):
                if forces[z] > force:
                    if keep(z):
                        force = forces[z]

            return force

        elif type_of_data == "events_distance":
            result = []

            if self.select == 0:
                # All
                for z in range(len(dist_to_joc)):
                    if keep(z):
                        result.append(dist_to_joc[z])

            elif self.select == 1:
                # Last one
                for z in range(len(dist_to_joc)):
                    if keep(z):
                        result.append(dist_to_joc[z])
                if result:
                    result = [result[0]]

            return result

        elif type_of_data == "loading_rates":
            result_forces = []
            result_lr = []

            for z in range(len(self.data.events_forces[i][j])):
                if keep(z):
                    result_forces.append(self.data.events_forces[i][j][z])
                    result_lr.append(self.data.loading_rates[i][j][z])

            return result_forces, result_lr

    def remove_zeros(self, array):
        """Removes zeros and negatives from a results array."""
        if self.export != "single" and self.export != "r_format":
            if self.type == "loading_rates" and numpy.array(array).size == 0:
                return [[], []]
            elif self.type != "loading_rates" and numpy.array(array).size == 0:
                return []

        if shared.exp.hist_remove_zeros:
            if self.export == "single" or self.export == "r_format":
                # Column of the value in the rows of the export (the slice
                # comes before the elasticity in the txt export, the zeros of
                # the loading rates are removed with the forces as in the
                # plots)
                if self.type == "stiffness" and self.export == "single":
                    col = 4
                elif self.type == "loading_rates":
                    col = 5
                else:
                    col = 3

                array = [line for line in array if line[col] > 0]

            else:
                # For normal usage or group exports

                if self.type != "loading_rates":
                    array = array[array > 0]
                else:
                    new_f = []
                    new_lr = []

                    # Sort on array[0] == forces
                    for i in range(len(array[0])):
                        if array[0][i] > 0:
                            new_f.append(array[0][i])
                            new_lr.append(array[1][i])
                    array[0] = new_f
                    array[1] = new_lr

        return array

    def filter_event(self, pos, slope, event_class=None, index=0):
        """Cheks if an event on the curve can be kept or not.

        pos is the position of the event on the distance axis of the curve
        (negative: the events are situated before the joc2 == 0).

        slope is the value of the slope of the fit next to the event,
        event_class its class and index its position in the events of the
        curve (0: the last one).
        """
        return event_filter_tools.keep_event(
            -pos, slope, self.filter_dist_min, self.filter_dist_max,
            self.filter_dist_keep, self.filter_slope_min,
            self.filter_slope_max, self.filter_class, event_class, index)
