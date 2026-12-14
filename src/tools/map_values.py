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

"""Values of the maps of the results tab as 2D arrays ([x][y], raw units,
nan without value), their labels and display factors, and the maps computed
for a file (3D view)."""

import numpy

from . import planefit

# Name, color bar label and factor (displayed value = raw value * factor) of
# the maps that can be drawn as a surface (not the slices of the elasticity)
MAPS = {
    "piezo": ("Piezo height", "Piezo height [nm]", 1.0),
    "topo": ("Topography (zero force)", "Zero-force topography [nm]", 1.0),
    "stiffness": ("Elasticity", "E [kPa]", 1e-3),
    "stiffness_corr": ("Elasticity (BEC)", "E [kPa]", 1e-3),
    "work": ("Detachment work", "Detachment work [fJ]", 1e15),
    "rupture_force": ("Detachment force", "Detachment force [pN]", 1e12),
    "events_per_curve": ("Events per curve", "Events per curve", 1.0),
    "events_rupture_force": ("Event max. force", "Force [pN]", 1e12),
    "visco_e0": ("E₀", "E₀ [kPa]", 1e-3),
    "visco_fluidity": ("Fluidity", "Fluidity", 1.0),
    "visco_tan_delta": ("Loss tangent", "tan δ", 1.0),
    "visco_storage": ("Storage modulus E′", "E′ [kPa]", 1e-3),
    "visco_loss": ("Loss modulus E″", "E″ [kPa]", 1e-3),
    "microrheo_storage": ("Storage modulus G′ (microrheology)", "G′ [kPa]",
                          1e-3),
    "microrheo_loss": ("Loss modulus G″ (microrheology)", "G″ [kPa]", 1e-3),
    "microrheo_tan_delta": ("Loss tangent (microrheology)", "tan δ", 1.0),
    "microrheo_crossover": ("Crossover frequency G′ = G″",
                            "Crossover frequency [Hz]", 1.0),
    "breakthrough_force": ("Breakthrough force", "Fb [nN]", 1e9),
    "breakthrough_thickness": ("Breakthrough jump", "Jump [nm]", 1.0),
    "breakthrough_count": ("Breakthroughs per curve",
                           "Breakthroughs per curve", 1.0),
    "brush_modulus": ("Elasticity (brush model)", "E [kPa]", 1e-3),
    "brush_length": ("Brush length", "Brush length [nm]", 1.0),
    "brush_density": ("Grafting density", "Grafting density [µm⁻²]", 1.0),
    "plant_k_as": ("Apparent stiffness k\u2090\u209b",
                   "$k_\\mathrm{as}$ [N/m]", 1.0),
    "plant_modulus": ("Wall modulus E (Yamasaki)", "E [MPa]", 1e-6),
    "plant_pressure": ("Turgor pressure P (Yamasaki)", "P [MPa]", 1e-6),
    "plant_tau": ("Dimensionless pressure τ", "τ", 1.0),
    "plant_pressure_hertz": ("Turgor pressure P (E Hertz)", "P [MPa]",
                             1e-6),
    "plant_strain": ("Wall strain Σε", "Σε", 1.0),
    "indentation_depth": ("Indentation", "Indentation [nm]", 1.0),
    "fit_r2": ("Fit R²", "R² of the fit", 1.0),
    "fit_poc_fixed": ("Fit: fixed point of contact",
                      "Point of contact fixed (1)", 1.0),
}

# Elasticity maps (one value per indentation segment with the Tomography)
ELASTICITY_MAPS = ("stiffness", "stiffness_corr")


def available_maps(data):
    """Maps computed for a file, in the order of MAPS."""
    computed = {
        "piezo": True,
        "topo": data.stiffness_calculated,
        "stiffness": data.stiffness_calculated,
        "stiffness_corr": data.stiffness_corrected,
        "work": data.work_and_rupture_force1_calculated,
        "rupture_force": data.work_and_rupture_force1_calculated,
        "events_per_curve": data.events_calculated,
        "events_rupture_force": data.events_calculated,
        "breakthrough_force": data.breakthrough_calculated,
        "breakthrough_thickness": data.breakthrough_calculated,
        "breakthrough_count": data.breakthrough_calculated,
        "brush_modulus": data.brush_calculated,
        "brush_length": data.brush_calculated,
        "brush_density": data.brush_calculated,
        "plant_k_as": data.plant_calculated,
        "plant_modulus": data.plant_calculated,
        "plant_pressure": data.plant_calculated,
        "plant_tau": data.plant_calculated,
        "plant_pressure_hertz": data.plant_calculated,
        "plant_strain": data.plant_calculated,
        "microrheo_storage": data.microrheo_calculated,
        "microrheo_loss": data.microrheo_calculated,
        "microrheo_tan_delta": data.microrheo_calculated,
        "microrheo_crossover": data.microrheo_calculated,
        "indentation_depth": data.stiffness_calculated,
        "fit_r2": data.has_fit_quality(),
        "fit_poc_fixed": data.has_fit_quality()}
    return [mt for mt in MAPS
            if computed.get(mt, mt.startswith("visco_") and
                            data.visco_calculated)]


def label(data, map_type):
    """Color bar label of a map (stiffness in N/m with the slope model)."""
    if map_type in ELASTICITY_MAPS and \
            data.used_stiffness_model_selected == 3:
        return "Apparent stiffness [N/m]"
    return MAPS[map_type][1]


def factor(data, map_type):
    """Factor of the displayed values (raw value * factor)."""
    if map_type in ELASTICITY_MAPS and \
            data.used_stiffness_model_selected == 3:
        return 1.0
    return MAPS[map_type][2]


def values(data, map_type):
    """Raw values of a map ([x][y], nan without value). The elasticity at the
    indentation segment of the 3D view (stiffness_depth_view)."""
    nx, ny = data.nbr_pixels_x, data.nbr_pixels_y
    if map_type == "piezo":
        return numpy.array(planefit.piezo_map(data), dtype=float)
    if map_type == "topo":
        return planefit.topo_map(data)
    if map_type in ELASTICITY_MAPS:
        array = data.stiffness_corrected_array \
            if map_type == "stiffness_corr" else data.stiffness_array
        depth = data.stiffness_depth_view
        result = numpy.full((nx, ny), numpy.nan)
        for i in range(nx):
            for j in range(ny):
                if len(array[i][j]) > depth:
                    result[i, j] = array[i][j][depth]
        return result
    sources = {"work": "work", "rupture_force": "rupture_force1",
               "events_per_curve": "events_per_curve",
               "events_rupture_force": "rupture_force2"}
    result = getattr(data, sources.get(map_type, map_type))
    return numpy.array(numpy.ma.filled(numpy.ma.asarray(result, dtype=float),
                                       numpy.nan), dtype=float)


def height(data):
    """Height of the 3D surface [nm]: piezo height or zero-force
    topography (opengl_height), with the planefit. Pixels without height
    (no point of contact) at the lowest level, as VTK needs finite
    coordinates."""
    array = height_values(data)
    finite = has_height(data)
    array[~finite] = array[finite].min() if finite.any() else 0.0
    return array


def height_values(data):
    """Piezo height or zero-force topography (opengl_height) [nm], with the
    planefit, nan without point of contact."""
    use_topo = getattr(data, "opengl_height", "topo") == "topo" and \
        data.stiffness_calculated
    return values(data, "topo" if use_topo else "piezo")


def has_height(data):
    """Pixels with a height in the 3D view (boolean array [x][y]): inside
    the region of the map, with a point of contact for the topography."""
    finite = numpy.isfinite(height_values(data))
    inside = data.inside_region()
    if inside is not None:
        finite &= inside
    return finite


# Maps with the log color scale option (moduli)
LOG_MAPS = ("stiffness", "stiffness_slice", "stiffness_corr",
            "stiffness_corr_slice", "visco_e0", "visco_storage", "visco_loss",
            "microrheo_storage", "microrheo_loss")
# Bottom of a log scale starting at 0 or below: this percentile of the
# positive values (as the automatic scale of the elasticity)
LOG_BOTTOM_PERCENTILE = 2


def log_limits(data, map_type, values):
    """Limits (min, max) of the log color scale of a map, in the units of
    the values and of the color options, or None (linear scale: option off,
    not a modulus map, Rainbow 1 and Cool-Warm, no positive value). A log
    scale can not start at 0: the minimum is then the 2nd percentile of
    the positive values (the lowest value would let a noisy pixel squeeze
    the colors). Same scale in the 2D maps and the 3D view."""
    if not data.stiffness_color_log or map_type not in LOG_MAPS:
        return None
    opts = data.get_color_opts(map_type)
    if opts[0] in (1, 6):
        return None
    vmin, vmax = float(opts[1]), float(opts[2])
    if vmin <= 0:
        values = numpy.asarray(values, dtype=float)
        values = values[numpy.isfinite(values) & (values > 0)]
        if values.size == 0:
            return None
        vmin = float(numpy.percentile(values, LOG_BOTTOM_PERCENTILE))
    if vmax <= vmin:
        return None
    return vmin, vmax
