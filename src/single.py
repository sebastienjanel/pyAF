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
The Data class contains the data corresponding to a single file. Each time a
file is loaded, a Data object is created and saved in the experiment's **list**
variable. The **id_selected** variable in Experiment let's you know which file
is currently displayed in pyAF.

The **dontsave** variable in the Experiment and Data classes contain a list of
variables which will not be saved in .pyaf files. Instead of listing all the
variables to be automatically saved (there are too many), we exclude the few
ones which should not be saved. For example, the arrays with the data are
already saved in the temporary hdf5 file, so they do not need to be saved
again. For further informations take a look at the src/load_and_save/save.py
module.

The **tempfile** variable in the Experiment class contains references to the
current temporary hdf5 file. See the src/tools/temp_file.py for more details.

.. note::
   Variables starting with an underscore (_value) are reimplemented
   in the @property below (with getters and setters). See some intersting
   discussion about getters and setters in python here:
   <http://stackoverflow.com/questions/6618002/\
   python-property-versus-getters-and-setters>`_.
"""

import numpy
from . import widgets_list
from .tools import math_tools
from .tools import results_sorting
from .tools.breakthrough_tools import EVENT_VALUES

def finite_max(values):
    """Maximum of the finite values (0 without finite value)."""
    values = numpy.asarray(values, dtype=float)
    values = values[numpy.isfinite(values)]
    return float(values.max()) if values.size else 0.0


# Flatten of the zero-force topography not known: the current one
UNKNOWN_FLATTEN = "unknown"

# Maps of the plant cells (see compute_tools.plant)
PLANT_MAPS = ("plant_k_as", "plant_modulus", "plant_pressure", "plant_tau",
              "plant_pressure_hertz", "plant_strain")


# Upper limit of the automatic color scales: percentile of the values (the
# maximum would let a few outliers squeeze the colors of the other pixels,
# the values above are drawn with the saturation color)
SCALE_PERCENTILE = 95
# Automatic color scale of the elasticity: median of the values of the
# sample (substrate excluded) multiplied and divided by 10 ** (n sigma),
# sigma being the robust standard deviation of log10(E) (e.g. 0-240 kPa for
# a cell of 15-40 kPa next to glass, cone model); bottom at 0 if below this
# fraction of the top
ELASTICITY_SIGMAS = 4
ELASTICITY_ZERO_FRACTION = 0.1
# Bottom of a log scale starting at 0: this percentile of the positive
# values
ELASTICITY_PERCENTILES = (2, 98)

# Results of the viscoelasticity fit (index in data.visco_results)
VISCO_RESULTS = ("e0", "fluidity", "tc", "f0", "r2", "height")


def robust_max(values):
    """Upper limit of a color scale: percentile of the finite values (their
    maximum if the percentile is not positive), None without values."""
    values = numpy.asarray(values, dtype=float).ravel()
    values = values[numpy.isfinite(values)]
    if values.size == 0:
        return None
    high = float(numpy.percentile(values, SCALE_PERCENTILE))
    if high <= 0:
        high = float(values.max())
    return high

def robust_range(values, log=False):
    """Limits (low, high) of the automatic color scale of the elasticity,
    None without positive values: median of log10(E) +- ELASTICITY_SIGMAS
    robust standard deviations (1.4826 x median absolute deviation), not
    moved by the tail of the distribution and by a minority of other pixels
    (e.g. a substrate not excluded). On a linear scale, the bottom is 0 if
    it is below ELASTICITY_ZERO_FRACTION of the top.
    """
    values = numpy.asarray(values, dtype=float).ravel()
    values = values[numpy.isfinite(values) & (values > 0)]
    if values.size == 0:
        return None
    logs = numpy.log10(values)
    median = float(numpy.median(logs))
    sigma = 1.4826 * float(numpy.median(numpy.abs(logs - median)))
    if sigma == 0:
        # Uniform values: +- 10 %
        sigma = numpy.log10(1.1) / ELASTICITY_SIGMAS
    low = 10.0 ** (median - ELASTICITY_SIGMAS * sigma)
    high = 10.0 ** (median + ELASTICITY_SIGMAS * sigma)
    if not log and low < ELASTICITY_ZERO_FRACTION * high:
        low = 0.0
    return low, high


class SingleFile:
    """Objet containing the data and options for a single file."""

    def __init__(self, parent, filename, temp_file, unique_id):
        # List of things wich are note saved in the pickle dump
        self.dontsave = ["dontsave",
                         "parent",
                         "temp_file",
                         "datadict",
                         "_rupture_force2",
                         "_events_per_curve"]

        self.parent = parent
        self.temp_file = temp_file
        self.unique_id = unique_id

        # Define empty arrays, will be filled in the update method.
        self._rupture_force2 = None
        self._events_per_curve = None

        # A dictionnary containing references to all the data in the HDF5
        # file. Will be filled below.
        self.datadict = {}

        # ---- SAVED by pickle dump from here on ------------------------------
        self.filename = filename

        # Parameters of the dataset
        self._original_spring_constant = None
        self._spring_constant = None
        self._original_deflection_sensitivity = None
        self._deflection_sensitivity = None
        self._original_temperature = None
        self._temperature = None
        self._used_spring_constant = None

        # Define values to know what has been calculated
        self.stiffness_calculated = False
        self.stiffness_corrected = False
        # The B.E.C. maps no longer correspond to the elasticity or to the
        # substrate (computed again with them, see the B.E.C. box)
        self.bec_outdated = False
        self.work_and_rupture_force1_calculated = False
        self.loading_rates_calculated = False
        self.events_calculated = False
        self.visco_calculated = False
        # Microrheology (modulation segments in contact)
        self.microrheo_calculated = False
        # Breakthroughs of supported lipid bilayers (approach curves)
        self.breakthrough_calculated = False
        # Brush model of the cells (with the elasticity)
        self.brush_calculated = False
        # Plant cells: apparent stiffness, wall modulus and turgor pressure
        self.plant_calculated = False

        # --- Header informations ---------------------------------------------
        self.file_type = None
        # The file type can be one of the following :
        # Nanoscope (Single File)
        # Nanoscope (Force Volume)
        # Nanoscope (Peak Force)
        # JPK (Single File)
        # JPK (Force Map)
        # JPK (QI)
        # JPK (Smart Mapping)

        self.microscope_name = None
        self.version = None
        self.scanner_file = None  # Nanoscope
        # JPK (software 7 and later): cantilever of the calibration, and its
        # environment, e.g. "PFQNM-LC-A-CAL (water)"
        self.probe = None
        self.real_nbr_pixels = None  # For incomplete JPK files
        self.sens_z_scan = None  # Nanoscope
        self.scan_angle = None
        self.scan_size_x = None  # In nm
        self.scan_size_y = None  # In nm
        self.nbr_pixels_x = None
        self.nbr_pixels_y = None
        self.x_size = None
        self.y_size = None
        # True if the z values come from a height sensor, False if they are
        # calculated from the piezo
        self.zsensor_used = None
        # Note, z_size is not defined as it can be different for each pixel
        # in JPK files. Access this value by using the get_x_dist function
        # in the tools/math_tools module.
        self.nbr_points_per_curve_approach = None  # For example 512 or 1024
        self.nbr_points_per_curve_retraction = None
        self.nbr_points_per_curve_approach_real = None  # Less than 512 or 1024
        self.nbr_points_per_curve_retraction_real = None
        self.nbr_points_per_pause_curve = None
        self.nbr_points_per_modulation_curve = None
        self.image_number_lines = None
        self.number_curves = None
        self.ramp_size = None  # In nm
        self.scan_rate = None  # Speed of scan, in hertz
        self.approach_velocity = None
        self.retraction_velocity = None
        self.trig_threshold = None
        self.frame_direction = None  # Up or down
        self.date = None
        # Can be different than nbr_points_(xy)
        self.image_samps_per_line = None
        self.piezo_image_samps_per_line = None
        self.note = None
        self.z_closed_loop = None
        self.xy_closed_loop = None
        self.retracted_delay = None
        self.extended_delay = None
        self.plane_fit = None  # Nanoscope
        self.realtime_plane_fit = None  # Nanoscope
        self.offline_plane_fit = None  # Nanoscope
        self.x_factor = None  # Nanoscope
        self.matrix_length = None  # Nanoscope
        self.pause_duration = None  # JPK
        # PeakForce frequency (Hz) of the Nanoscope PeakForce files
        self.pft_freq = None
        self.segment_durations = None   # JPK
        # Sine modulations of the piezo in contact (JPK, microrheology):
        # frequency [Hz], amplitude [nm] and number of points of each
        # modulation segment (curves_modulation[i, j, segment])
        self.modulation_frequencies = None
        self.modulation_amplitudes = None
        self.modulation_nbr_points = None
        # Height of each modulation above the surface [nm] (0: in contact;
        # modulations at several heights: viscous drag of the cantilever)
        self.modulation_heights = None
        self.corrupted_curves = None

        # Color tables id's for the meshgrids (default)
        # First value is the id, second is min, third is max,
        # fourth is middle, fifth is extra if needed
        self.color_opts_piezo = [0, 0, 0, 0, 0]
        self.color_opts_topo = [0, 0, 0, 0, 0]
        self.color_opts_stiffness = [2, 0, 0, 0, 0]
        self.color_opts_work = [12, 0, 0, 0, 0]
        self.color_opts_rupture_force1 = [12, 0, 0, 0, 0]
        self.color_opts_events_per_curve = [6, 0, 0, 0, 0]
        self.color_opts_rupture_force2 = [12, 0, 0, 0, 0]
        # Viscoelasticity: E0 as the elasticity (Viridis), fluidity with
        # Inferno, loss tangent with a diverging scale centered on 1 (equal
        # storage and loss moduli: solid-like below, liquid-like above)
        self.color_opts_visco_e0 = [2, 0, 0, 0, 0]
        self.color_opts_visco_fluidity = [3, 0, 1, 0.5, 0]
        self.color_opts_visco_tan_delta = [6, 0, 2, 1, 0]
        # Storage (Viridis, as E0) and loss (Magma) moduli
        self.color_opts_visco_storage = [2, 0, 0, 0, 0]
        self.color_opts_visco_loss = [4, 0, 0, 0, 0]
        # Breakthroughs: force and jump (Gray: black to white), number per
        # curve (Cool-Warm, discrete, as the events per curve)
        self.color_opts_breakthrough_force = [12, 0, 0, 0, 0]
        self.color_opts_breakthrough_thickness = [12, 0, 0, 0, 0]
        self.color_opts_breakthrough_count = [6, 0, 0, 0, 0]
        # Brush model: modulus of the body (Viridis, as the elasticity),
        # length and grafting density of the brush (Gray: black to white)
        self.color_opts_brush_modulus = [2, 0, 0, 0, 0]
        self.color_opts_brush_length = [12, 0, 0, 0, 0]
        self.color_opts_brush_density = [12, 0, 0, 0, 0]
        # Plant cells: stiffness and modulus (Viridis), pressures (Magma),
        # dimensionless pressure (Gray)
        self.color_opts_plant_k_as = [2, 0, 0, 0, 0]
        self.color_opts_plant_modulus = [2, 0, 0, 0, 0]
        self.color_opts_plant_pressure = [4, 0, 0, 0, 0]
        self.color_opts_plant_tau = [12, 0, 0, 0, 0]
        self.color_opts_plant_pressure_hertz = [4, 0, 0, 0, 0]
        self.color_opts_plant_strain = [12, 0, 0, 0, 0]
        # Microrheology: storage and loss moduli and loss tangent at the
        # frequency of the maps (as the viscoelasticity)
        self.color_opts_microrheo_storage = [2, 0, 0, 0, 0]
        self.color_opts_microrheo_loss = [4, 0, 0, 0, 0]
        self.color_opts_microrheo_tan_delta = [6, 0, 2, 1, 0]
        # Crossover frequency G' = G'' (Gray: black to white)
        self.color_opts_microrheo_crossover = [12, 0, 0, 0, 0]
        # Quality of the elasticity fit: R^2 from 0.9 (white to red: the
        # bad fits in red, the good ones light), and the pixels with the
        # point of contact fixed (Reds: fixed in red)
        self.color_opts_fit_r2 = [14, 0.9, 1, 0.95, 0]
        # Indentation reached by the curves (automatic scale)
        self.color_opts_indentation_depth = [0, 0, 0, 0, 0]
        self.color_opts_fit_poc_fixed = [10, 0, 1, 0.5, 0]
        self.color_saturation = [1, 1, 1, 1]
        self.color_negative = [0, 0, 0, 1]
        self.color_nan = [0.8, 0.8, 0.8, 1]  # grey
        self.max_piezo = None
        self.max_piezo_display = None
        self.max_topo = None
        self.max_stiffness = None
        self.max_work = None
        self.max_rupture_force1 = None
        self.max_nbr_events = None
        self.max_rupture_force2 = None

        # Nan color in 3D can be transparent (is optional)
        self.nan_color_transparent = False

        # Color names
        names = ["Red", "Blue", "Green", "Yellow", "Orange", "Black", "White"]

        # Meshgrid
        self.discard_corrupted_curves_applied = False
        self.roi_list = []
        self.roi_color_names = names
        # Log color scale for the elasticity maps
        self.stiffness_color_log = False
        self.roi_selected_row = None

        # Profiles
        self.profile_list = []
        self.profile_starts = []
        self.profile_count = 0
        self.profiles_color_names = names

        # Smoothing
        self.sg_smoothing_enabled = False
        self.sg_smoothing_order = 3
        self.sg_smoothing_width = 9
        self.sg_smoothing_uniform = True
        self.used_sg_smoothing_enabled = None
        self.used_sg_smoothing_order = None
        self.used_sg_smoothing_width = None
        self.used_sg_smoothing_uniform = None

        # Fitting parameters for the pocs
        self.fitparam_poc_skip_start = 100  # nm
        self.fitparam_poc_fit_length = 500  # nm
        self.fitparam_poc_refit_option = 500  # nm
        self.fitparam_poc_noise_multiplicator = 5.0
        self.fitparam_poc_refit_times = 2
        # Fitting parameters for the jocs
        self.fitparam_joc_skip_start = 100  # nm
        self.fitparam_joc_fit_length = 500  # nm
        self.fitparam_joc_refit_option = 500  # nm
        self.fitparam_joc_noise_multiplicator = 5.0
        self.fitparam_joc_refit_times = 2
        # Fitting parameters for the jocs (events)
        self.fitparam_events_joc_skip_start = 100  # nm
        self.fitparam_events_joc_fit_length = 500  # nm
        self.fitparam_events_joc_refit_option = 500  # nm
        self.fitparam_events_joc_noise_multiplicator = 5.0
        self.fitparam_events_joc_refit_times = 2

        # Used values
        # Fitting parameters for the pocs
        self.used_fitparam_poc_skip_start = None
        self.used_fitparam_poc_fit_length = None
        self.used_fitparam_poc_refit_option = None
        self.used_fitparam_poc_noise_multiplicator = None
        self.used_fitparam_poc_refit_times = None
        # Fitting parameters for the jocs
        self.used_fitparam_joc_skip_start = None
        self.used_fitparam_joc_fit_length = None
        self.used_fitparam_joc_refit_option = None
        self.used_fitparam_joc_noise_multiplicator = None
        self.used_fitparam_joc_refit_times = None
        # Fitting parameters for the jocs (events)
        self.used_fitparam_events_joc_skip_start = None
        self.used_fitparam_events_joc_fit_length = None
        self.used_fitparam_events_joc_refit_option = None
        self.used_fitparam_events_joc_noise_multiplicator = None
        self.used_fitparam_events_joc_refit_times = None

        # Zooms on plots
        self.zoom_fit_preview_factor = 2
        self.auto_zoom_in = False

        # Stiffness
        self.max_indentation_index = 0

        # Events
        self.events_algorithm = "kernel"  # kernel or msf
        self.events_curve_type = "curve"  # curve or detection
        self.display_fit_events_joc2_preview = True
        self.events_kernel_detection_threshold = 5
        self.events_kernel_adaptive_threshold = 5
        self.events_msf_detection_threshold = 1
        self.events_msf_window_size = 60
        self.events_fit_size = 50
        self.display_fit_event = True
        self.display_fit_event_seg = True

        # Events kernels
        self.kernel_size = 2
        self.adaptive_threshold_option = False
        self.adaptive_smoothing_window = 100
        self.adaptive_smoothing_order = 2

        # Used params
        self.used_events_algorithm = None
        self.used_events_kernel_detection_threshold = None
        self.used_events_kernel_adaptive_threshold = None
        self.used_events_msf_detection_threshold = None
        self.used_events_msf_window_size = None
        self.used_events_fit_size = None
        self.used_kernel_size = None
        self.used_kernel = None
        self.used_adaptive_threshold_option = None
        self.used_adaptive_smoothing_window = None
        self.used_adaptive_smoothing_order = None

        self.events_results_display_annotations = 0
        # 0 = none, 1 = annotations
        self.events_display_results_filter_dist = False
        self.events_results_display_joc = False
        self.events_results_display_fit_joc = False
        # Distance filter (see tools.event_filter_tools)
        self.events_results_filter_dist_min = 0
        self.events_results_filter_dist_max = 0
        self.events_results_filter_dist_keep = False
        self.events_results_filter_slope_min = 0
        self.events_results_filter_slope_max = 0
        # Class filter of the events (tools.event_filter_tools: ALL, BONDS,
        # TETHERS)
        self.events_results_filter_class = 0

        # Information for the models
        # 0 Tomography, 1 Fit (perform_fit is derived from it)
        self.stiffness_mode = 1
        self.stiffness_model_selected = 0  # Select Hertz by default
        self.tip_radius = 75
        # Radius of the tip entered for each model (see
        # contact_models.DEFAULT_RADIUS for the others)
        self.tip_radii = {}
        # Half-opening angle, and the angle entered for each model (see
        # contact_models.DEFAULT_ANGLE for the others)
        self.tip_angle = 35
        self.tip_angles = {}
        # Thickness of the shell of the thin shell model [nm] (lipid
        # bilayer of the vesicles)
        self.shell_thickness = 4.0
        self.poisson_ratio = 0.5
        self.indentation_start = 0
        self.indentation_stop = 0
        self.indentation_step = 0
        self.force_start = 0
        self.force_stop = 100
        # Fit: no fit if the indentation is smaller than this percentage of
        # the piezo travel after the contact (sample too stiff for the
        # cantilever), and no value if the fit moves the point of contact by
        # more than this percentage of the indentation
        self.fit_min_indentation = 5
        self.fit_poc_window = 25
        self.tomography = 0
        self.lr_coef = 0.33
        #self.mfev = 50
        self.fit_range_type = 0

        # Store the parameters used for the computation
        self.used_deflection_sensitivity = None
        self.used_stiffness_model_selected = None
        # Tomography or Fitting, and fit range type (see
        # used_perform_fit and used_fit_range_type)
        self.used_stiffness_mode = None
        self.used_fit_range_type = None
        self.used_tip_radius = None
        self.used_tip_angle = None
        self.used_shell_thickness = None
        self.used_poisson_ratio = None
        self.used_indentation_start = None
        self.used_force_start = None
        self.used_fit_min_indentation = None
        self.used_fit_poc_window = None
        self.used_indentation_stop = None
        self.used_force_stop = None
        self.used_indentation_step = None
        self.used_tomography = None
        self.used_lr_coef = None

        # Viscoelasticity (Ting fit of the approach and the retraction,
        # power-law rheology, see compute_tools/viscoelasticity)
        # Solver: 0 analytical (constant indentation velocities), 1
        # numerical (measured indentation; always used with the bottom
        # effect correction)
        self.visco_solver = 1
        self.visco_bec = False
        # Part of the curve fitted: indentation > -contact offset [nm]
        self.visco_contact_offset = 100
        self.visco_nbr_points = 300
        # Fluidity: automatic initial value, or the given value
        self.visco_beta_auto = True
        self.visco_beta_init = 0.2
        # Offset of the retraction baseline (viscous drag) corrected
        self.visco_drag_correction = True
        # Frequency of the storage and loss moduli maps [Hz] (computed from
        # E0 and the fluidity, no new fit)
        self.visco_frequency = 1.0
        # Frequencies supported by the curves [Hz] (low, high), set by the
        # computation (see viscoelasticity.main.set_frequency_window)
        self.visco_frequency_window = None
        # The frequency was entered by the user (kept by the computations
        # if the curves support it)
        self.visco_frequency_user = False
        # Results [i, j, k], k: VISCO_RESULTS
        self.visco_results = None
        self.used_visco_solver = None
        self.used_visco_bec = None
        self.used_visco_contact_offset = None
        self.used_visco_nbr_points = None
        self.used_visco_beta_auto = None
        self.used_visco_beta_init = None
        self.used_visco_drag_correction = None

        # Breakthroughs (see tools.breakthrough_tools): jump of the
        # separation of at least n_sigma noise and min_thickness [nm], at a
        # force of at least min_force [nN], max_events per curve
        self.breakthrough_n_sigma = 6.0
        self.breakthrough_min_thickness = 1.0
        self.breakthrough_min_force = 0.2
        self.breakthrough_max_events = 5
        # Results [i, j, event, k], k: breakthrough_tools.EVENT_VALUES (nan
        # without event)
        self.breakthrough_results = None
        self.used_breakthrough_n_sigma = None
        self.used_breakthrough_min_thickness = None
        self.used_breakthrough_min_force = None
        self.used_breakthrough_max_events = None
        # Brush model (see compute_tools.stiffness.brush): computed with the
        # elasticity (paraboloid or sphere), the brush being squeezed near
        # the maximum load: cell body fitted above this percentage of the
        # maximum force of each curve
        self.brush_model = False
        self.brush_threshold_pct = 80.0
        # Results [i, j, k], k: brush.VALUES (nan when not fitted)
        self.brush_results = None
        self.used_brush_model = None
        self.used_brush_threshold_pct = None

        # Plant cells (see compute_tools.plant): apparent stiffness by the
        # derivative of the force (0, Yamasaki) or by a linear fit between
        # two percentages of the maximum force (1, Beauzamy), smoothing of
        # the derivative [% of the indentation], thickness of the wall [nm]
        # and strain of the wall (see plant_tools.STRAIN_METHODS), applied
        # when the values are used (see used_plant_wall_thickness)
        self.plant_method = 0
        self.plant_smoothing = 5.0
        self.plant_force_start = 75.0
        self.plant_force_stop = 100.0
        self.plant_wall_thickness = 500.0
        self.plant_strain_method = 0
        self.used_plant_method = None
        self.used_plant_smoothing = None
        self.used_plant_force_start = None
        self.used_plant_force_stop = None
        # Results [i, j, k], k: plant.CURVE_VALUES (nan when not found)
        self.plant_results = None
        # Microrheology (see compute_tools.microrheology): method of the
        # transfer function ("fft" or "sine"), viscous drag coefficient of
        # the cantilever b(0) [uN s/m], modulation segment of the maps (its
        # label, see microrheology.labels)
        self.microrheo_method = "fft"
        self.microrheo_drag = 0.0
        self.microrheo_frequency = None
        # Piezo characterization for the correction of the height (dict of
        # frequencies, phase [degrees], quotient and file, None: no
        # correction), see microrheology.piezo_characterization
        self.microrheo_piezo = None
        # Maximal frequency analysed [Hz] (0: all; limitation of the head)
        self.microrheo_max_freq = 0.0
        # Piezo correction of the amplitude too (else the phase lag only)
        self.microrheo_piezo_amplitude = False
        # Preview of the compute tab: the oscillations (raw data) instead of
        # G' and G''
        self.microrheo_preview_raw = False
        # Results [i, j, frequency (increasing), k], k: microrheology.VALUES
        self.microrheo_results = None
        self.used_microrheo_method = None
        self.used_microrheo_drag = None
        self.used_microrheo_piezo = None
        self.used_microrheo_max_freq = None
        self.used_microrheo_piezo_amplitude = None

        # Display options
        self.meshgrid_type = "piezo"
        self.display_curve_type = "defl_ext"

        self.display_trace_retrace = 2
        # 0 = Trace
        # 1 = Retrace
        # 2 = Both

        self.display_poc = False
        self.display_fit_poc = False
        self.display_segments = False
        self.display_fits_stiffness = False
        # Indentation depth for the stiffness meshgrid and the 3D
        self.stiffness_depth_view = 0
        # Depth for the stiffness (for a flat slice at a defined height)
        self.stiffness_slice_depth = 1000  # In nm
        # Display the point of jump of contact
        self.display_joc = False
        self.display_fit_joc = False
        self.display_surface = False
        self.display_force = False
        # Display the breakthroughs of the bilayers on the approach
        self.display_breakthrough = True
        # Display the joc determined by the events algorithm
        self.display_joc_events = False

        # Force units for the curve plot
        self.curve_force_units = "nN"
        self.curve_distance_units = "nm"
        # Meshgrid units
        self.meshgrid_units = "um"

        # Slices options
        self.slice_position_bottom = 0
        self.slice_position_top = 0
        self.slice_position_left = 0
        self.slice_position_right = 0
        self.slice_view_from_direction = 0
        # 0 = Top, 1 = Bottom, 2 = Left, 3 = Right, 4 = 1st Profile
        # The y min/max values let you define the size of the z scale
        self.slices_z_mode = "auto"
        self.slices_z_min = 0
        self.slices_z_max = 1000
        # Display slice without topography
        self.display_slice_with_topo = True
        # Set aspect ratio of the slices
        self.slice_aspect_ratio = True

        # Slices titles
        self.title_slice_top = "Top view, slice %i"
        self.title_slice_bottom = "Bottom view, slice %i"
        self.title_slice_left = "Left view, slice %i"
        self.title_slice_right = "Right view, slice %i"
        self.title_slice_profile = "Profile 1"

        # Slices options Opengl (will be reset after update is called)
        self.opengl_slice_top = 0
        self.opengl_slice_bottom = 0
        self.opengl_slice_left = 0
        self.opengl_slice_right = 0

        self.opengl_display_colorbar = False
        self.opengl_afm_flat_view = False
        # Not used anymore (Stiffness, squares, topography as points or
        # surface): replaced by opengl_map_type
        self.opengl_surf_type = "Stiffness"
        # 3D view: map drawn on the surface (see tools/map_values), height of
        # the surface ("topo" or "piezo")
        self.opengl_map_type = "stiffness"
        self.opengl_height = "topo"
        # 3D view: heights multiplied by this ratio (flat samples)
        self.opengl_z_ratio = 1.0

        # Smoothing of vtk tomographies (off by default)
        # Type : None or "loop"
        self.vtk_smoothing_type = None
        self.vtk_smoothing_iterations = 1
        self.vtk_decimate_target_reduction = 0.2

        # If the user has flattened the data in pyAF
        self.applied_flatten_order = None
        self.flatten_applied = False
        # Rectangles left out of the fits of the flatten (high features),
        # in pixels (x first, x last, y first, y last): drawn in the flatten
        # window, and applied
        self.flatten_excluded = []
        self.applied_flatten_excluded = ()
        # Offsets at the steps of the z motor removed with the flatten
        self.applied_flatten_motor = False
        # Flatten of the piezo height in the zero-force topography (see
        # flatten_state; UNKNOWN_FLATTEN: the current one), the topography
        # follows the flatten applied after the elasticity (see
        # sync_topography)
        self.topography_flatten = UNKNOWN_FLATTEN

        # Planefit of the height maps with a substrate ROI as zero plane (see
        # tools.planefit): index of the ROI in roi_list
        self.planefit_applied = False
        self.planefit_roi = None

        # Preview values for the tilt limits
        self.tilt_limit_1 = 200
        self.tilt_limit_2 = 600
        self.tilt_applied = False
        self.check_tilt_option = "nbr_points"  # nbr_points or slopes
        # Automatic tilt (default): baseline of each curve found, slope of
        # the file (from all the baselines, deflection in volts per nm, see
        # tilt_tools), None with the limits
        self.tilt_auto = True
        self.tilt_slope = None
        # Values applied
        self.used_tilt_limit_1 = None
        self.used_tilt_limit_2 = None
        self.used_tilt_applied = None
        self.used_tilt_slope = None

        # List of indentations to be displayed in the histogram tableview
        self.indentation_list = []

        # Indentation multiplicator (currently not used)
        self.height_multiplicator = 1.0

        # Height value inputed by the user for the stiffness correction
        self.user_h = None
        self.noise_floor = None

        # Which roi was used for the stiffness correction
        # 0 = None, 1 = first ROI, etc...
        self.roi_glass_id = 0

        self.discarded_curves = None
        # Pixels outside of the region of the map (JPK Smart Mapping: region
        # drawn by hand), 1 outside, None if the whole map was recorded.
        # These pixels have no curve, and are always discarded.
        self.outside_region = None
        # Parts of the map between the moves of the z motor (JPK Smart
        # Mapping, maps higher than the range of the piezo: number of the
        # part of each pixel, -1 without curve), None if the motor did not
        # move. See math_tools.level_steps.
        self.motor_parts = None

        # Plant cells (see tools/plant_tools): positions of the stage and of
        # the scanners (JPK files), position of a single curve on the sample
        # [x, y] (m), and grid of a map on the sample
        self.frame = None
        self.sample_position = None
        self.sample_grid = None

    def update_events_per_curve(self):
        """Fills the self._events_per_curve array with values.

        These have to be calculated by results utils each time because they
        depend on the distance limits and on the grades given by the user.
        Therefore self._events_per_curve can not be a static array and needs
        to be refilled each time.
        """
        force_type = "events_per_curve"
        results_util = results_sorting.GetResults(force_type=force_type)
        results_util.load_data(data_id=self.unique_id)

        empty = numpy.zeros((self.nbr_pixels_x, self.nbr_pixels_y), int)
        self._events_per_curve = empty

        name = "events_per_curve"
        for i in range(self.nbr_pixels_x):
            for j in range(self.nbr_pixels_y):
                value = results_util.get_data_from_curve(i, j, name)
                self._events_per_curve[i][j] = value

                widgets_list.widget_progressbar.update()

    def update_rupture_force2(self):
        """Fills the self._rupture_force2 array with values.

        These have to be calculated by results utils each time because they
        depend on the distance limits and on the grades given by the user.
        Therefore self._rupture_force2 can not be a static array and needs
        to be refilled each time.
        """
        # Biggest force event in curve (events)
        name = "events_rupture_force"
        results_util = results_sorting.GetResults(force_type=name)
        results_util.load_data(data_id=self.unique_id)

        empty = numpy.zeros(
            (self.nbr_pixels_x,
             self.nbr_pixels_y),
            numpy.float32)

        # Note : use numpy.float32 here, the other arrays for the meshgrids
        # also contain float32
        self._rupture_force2 = empty

        for i in range(self.nbr_pixels_x):
            for j in range(self.nbr_pixels_y):
                value = results_util.get_data_from_curve(i, j, name)
                self._rupture_force2[i][j] = value

    def get_node(self, name, condition=True, wrap=False):
        """Method used to load the HDF5 nodes to the datadict.

        Either the node is loaded into the datatict if it does not exist,
        or loaded from the datadict. This serves as a small cache for the
        nodes. The reason this implemented like this is that loading a lot
        of nodes inside the class directly slows a lot the loading when
        loading a lot of files (see #474). In this case, loading it to the
        datadict is much more efficient.
        """
        ret = None
        if condition:
            tf = self.temp_file.file
            if wrap:
                # HDF5 VLArrays need to be wrapped with singleToMultiWrapper
                # so they can be accessed as a normal 2D array
                try:
                    ret = self.datadict[name]
                except KeyError:
                    node = tf.get_node("/data/_" + str(self.unique_id) + name)
                    ret = singleToMultiWrapper(node, self.nbr_pixels_y)
                    self.datadict[name] = ret
            else:
                try:
                    ret = self.datadict[name]
                except KeyError:
                    # print("debug")
                    ret = tf.get_node("/data/_" + str(self.unique_id) + name)

        return ret

    @property
    def curves_approach(self):
        """Getter for the approach curve.

        piezo_extension = curves_approach[0] (nm)
        deflection = curves_approach[1] (nm)
        """
        return self.get_node("/curves/approach")

    @property
    def curves_retraction(self):
        """Getter for the retraction curve.

        piezo_extension = curves_retraction[0] (nm)
        deflection = curves_retraction[1] (nm)
        """
        return self.get_node("/curves/retraction")

    @property
    def curves_pause(self):
        """Getter for the pause curve.

        piezo_extension = curves_pause[0] (nm)
        deflection = curves_pause[1] (nm)
        """
        condition = self.nbr_points_per_pause_curve is not None
        return self.get_node("/curves/pause", condition)

    @property
    def curves_modulation(self):
        """Getter for the pause curve.

                piezo_extension = curves_pause[0] (nm)
                deflection = curves_pause[1] (nm)
                """
        condition = self.nbr_points_per_modulation_curve is not None
        return self.get_node("/curves/modulation", condition)

    @property
    def piezo_image(self):
        """Piezo image, last position of the fully extended piezo.

        Expressed in nm.
        """
        return self.get_node("/piezo_image/piezo_image")

    @property
    def approach_positions(self):
        """Array containing the position of corrupted parts of a curve.

        pos = approach_positions[i][j] (value for pixel i, j)
        print pos
        > [32, 512] for example
        This means that the data between the indices 0 and 32 should not
        be taken into account for the computations as they are
        corrupted.
        """
        return self.get_node("/positions/approach_positions")

    @property
    def retraction_positions(self):
        """Array containing the position of corrupted parts of a curve.

        > pos = retraction_positions[i][j] (value for pixel i, j)
        > pos
        > [32, 512] for example
        This means that the data between the indices 0 and 32 should not
        be taken into account for the computations as they are
        corrupted.
        """
        return self.get_node("/positions/retraction_positions")

    @property
    def pocs_indices(self):
        """Indice in the curve of the point of contact.

        See the pocs_real value for the real position of the point of
        contact, here it is just the indice of the point just BEFORE the
        real point of contact which is found by interpolation.

        > print pocs_indices[i][j]
        > 432 for example
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/pocs_indices", condition)

    @property
    def pocs_real(self):
        """Real position of the point of contact found by interpolation.

        For each pixel a list is returned, containing the piezo
        extension and the deflection.

        > print pocs_real[i][j]
        > [453.32, 1.43] (in nm)
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/pocs_real", condition)

    @property
    def fits_poc(self):
        """Parameters used to do the fit for the point of contact.

        Fit is defined by the following equation:
        y = a*x + b

        > print fits_poc[i][j]
        > [a, b, error]

        Error is the value used for the noise. (y+errror or y-error)
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/fits_poc", condition)
    
    @property
    def indentation(self):
        """Parameters used to do the fit for the point of contact.

        Fit is defined by the following equation:
        y = a*x + b

        > print fits_poc[i][j]
        > [a, b, error]

        Error is the value used for the noise. (y+errror or y-error)
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/indentation", condition)

    @property
    def stiffness_array(self):
        """Array containing the stiffness values in Pascal.

        Returns a list of values for each pixel. If the stiffness is
        computed with the Kasas model, the list contains the stiffness
        values for each indentation depth:
        > print stiffness_array[i][j]
        > [23455, 324543, 32425345, 423332]
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/stiffness_array", condition, True)

    @property
    def topography(self):
        """Topography is the z position of the point of contact in nm.

        > topography[i][j]
        > 1252.0
        """
        condition = self.stiffness_calculated
        return self.get_node("/results/topography", condition)

    @property
    def jocs1_indices(self):
        """Indice of the first jump of contact.

        This position is the real point where there is no more contact
        between the tip and the substrate (Joc on the left).

        This is the indice of the point before the real JOC1.

        ::
                                                  -
                                                 -
            ---------------------1              2
                                  ------      -
                                        ------
        """
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/jocs1_indices", condition)

    @property
    def jocs2_indices(self):
        """Indice of the second jump of contact.

        This position is the point where the attractive part of the
        retraction curve starts. It is more on the right.

        This is the indice of the point before the real JOC2.

        ::
                                                  -
                                                 -
            ---------------------1              2
                                  ------      -
                                        ------
        """
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/jocs2_indices", condition)

    @property
    def jocs1_real(self):
        """Real position of the jump of contact 1.

        This position is found by interpolation. See jocs1_indices for
        more details.
        For each pixel a list is returned, containing the piezo
        extension and the deflection.

        > print jocs1_real[i][j]
        [453.32, 1.43] (in nm)
        """
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/jocs1_real", condition)

    @property
    def jocs2_real(self):
        """Real position of the jump of contact 2.

        This position is found by interpolation. See jocs2_indices for
        more details.
        For each pixel a list is returned, containing the piezo
        extension and the deflection.

        > print jocs2_real[i][j]
        [123.76, 0.45] (in nm)
        """
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/jocs2_real", condition)

    @property
    def work(self):
        """Value of the work for each pixel (in J)."""
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/work", condition)

    @property
    def rupture_force1(self):
        """Value of maximal rupture force for each pixel."""
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/rupture_force1", condition)

    @property
    def fits_joc(self):
        """Fit parameters for the jump of contact detection.

        It is for each pixel.
        Fit is defined by the following equation:
        y = a*x + b

        > print fits_joc[i][j]
        [a, b, error]
        """
        condition = self.work_and_rupture_force1_calculated
        return self.get_node("/results/fits_joc", condition)

    @property
    def events_positions_middle(self):
        """Indice of the events for each pixel (middle position)"""
        condition = self.events_calculated
        return self.get_node(
            "/results/events_positions_middle", condition, True)

    @property
    def events_positions_start(self):
        """Indice of the events for each pixel (start position).

        This position can be used to define the beggining of an event
        but is only an estimation of this position.
        """
        condition = self.events_calculated
        return self.get_node(
            "/results/events_positions_start", condition, True)

    @property
    def events_positions_stop(self):
        """Indice of the events for each pixel (stop position).

        This position can be used to define the end of an event but is
        only an estimation of this position.
        """
        condition = self.events_calculated
        return self.get_node(
            "/results/events_positions_stop", condition, True)

    @property
    def events_forces(self):
        """Forces for all events for each pixel."""
        condition = self.events_calculated
        return self.get_node("/results/events_forces", condition, True)

    @property
    def events_slopes(self):
        """Slopes after each event (fit on the far side of the step), for
        each pixel, used by the slope filter.
        """
        condition = self.events_calculated
        return self.get_node("/results/events_slopes", condition, True)

    @property
    def events_classes(self):
        """Class of each event, for each pixel (tools.event_filter_tools:
        UNDETERMINED, BOND or TETHER), used by the class filter."""
        condition = self.events_calculated
        return self.get_node("/results/events_classes", condition, True)

    @property
    def events_jocs2_indices(self):
        """Indice of the "jump of contact" on the retraction curve.

        Used for the events.
        All the events on the right side of the joc2 are not saved
        during the computation. This position allows also to compute the
        distance between the joc2 and the event.
        It is called events_distance in pyAF.

        ::
                                                  -
                                                 -
            ----------------------              2
                                  ------      -
                                        ------
        """
        condition = self.events_calculated
        return self.get_node("/results/events_jocs2_indices", condition)

    @property
    def events_jocs2_real(self):
        """Real position of the "jump of contact".

        It is the position on the retraction curve.
        This value is the real joc2, and is found by interpolation.
        > print events_jocs2_real[i][j][0]
        > [342.31, 0.456] (in nm)
        """
        condition = self.events_calculated
        return self.get_node("/results/events_jocs2_real", condition)

    @property
    def events_forces_distance(self):
        """Distance between the event and the joc2.

        Expressed in meters, for each pixel.
        """
        condition = self.events_calculated
        return self.get_node(
            "/results/events_forces_distance", condition, True)

    @property
    def events_fits_joc(self):
        """Fit parameters for the jump of contact events detection.

        Fit is defined by the following equation:
        y = a*x + b

        > print events_fits_joc[i][j]
        [a, b, error]
        """
        condition = self.events_calculated
        return self.get_node("/results/events_fits_joc", condition)

    @property
    def stiffness_corrected_array(self):
        """Stiffness values corrected for the bottom effect."""
        condition = self.stiffness_corrected
        return self.get_node("/results/stiffness_corrected", condition, True)

    @property
    def loading_rates(self):
        """Loading rates values for each event and for each pixel."""
        condition = self.loading_rates_calculated
        return self.get_node("/results/loading_rates", condition, True)

    @property
    def perform_fit(self):
        """True if the stiffness is computed by fitting (Fitting selected),
        False for Tomography. Derived from stiffness_mode, so that
        the computation always matches the displayed choice."""
        return self.stiffness_mode == 1

    @perform_fit.setter
    def perform_fit(self, value):
        self.stiffness_mode = 1 if value else 0

    @property
    def used_perform_fit(self):
        """True if the stiffness was computed by fitting.

        Falls back on the current choice for the files saved before this
        value was stored.
        """
        if self.used_stiffness_mode is None:
            return self.perform_fit
        return self.used_stiffness_mode == 1

    def get_used_indentation(self):
        """Returns the (start, step, tomography) used for the stiffness
        computation, to describe the computed segments."""
        return (self.used_indentation_start, self.used_indentation_step,
                self.used_tomography)

    def reset_discarded(self):
        """Method used to reset the discarded curve array (the pixels
        outside of the region of the map stay discarded)."""
        empty = numpy.zeros((self.nbr_pixels_x, self.nbr_pixels_y))
        if self.outside_region is not None:
            empty[numpy.asarray(self.outside_region) != 0] = 1
        self.discarded_curves = empty

    def is_outside(self, i, j):
        """True if the pixel (i, j) is outside of the region of the map."""
        return self.outside_region is not None and \
            bool(self.outside_region[i][j])

    def flattened_piezo_image(self, order=None, motor=None, excluded=None):
        """Piezo image flattened with this order (the applied one by
        default), without the offsets at the steps of the z motor when motor
        is True (applied_flatten_motor by default), the rectangles excluded
        left out of the fits (applied_flatten_excluded by default)."""
        if order is None:
            order = self.applied_flatten_order
        if motor is None:
            motor = self.applied_flatten_motor
        if excluded is None:
            excluded = self.applied_flatten_excluded
        return self.piezo_for((order, bool(motor), tuple(excluded)))

    def excluded_mask(self, rectangles):
        """Pixels of rectangles (x first, x last, y first, y last), as a
        boolean array [x][y]; None without rectangle."""
        if not rectangles:
            return None
        mask = numpy.zeros((self.nbr_pixels_x, self.nbr_pixels_y), bool)
        for i0, i1, j0, j1 in rectangles:
            mask[i0:i1 + 1, j0:j1 + 1] = True
        return mask

    def flatten_state(self):
        """Flatten applied to the piezo height: None, or (order, motor
        steps levelled, rectangles excluded from the fits)."""
        if not self.flatten_applied:
            return None
        return (self.applied_flatten_order,
                bool(self.applied_flatten_motor and
                     self.motor_parts is not None),
                tuple(self.applied_flatten_excluded))

    def piezo_for(self, state):
        """Piezo height with a flatten state (see flatten_state); order None:
        only the z motor steps levelled, without flatten."""
        piezo = numpy.array(self.piezo_image, dtype=float)
        if state is None:
            return piezo
        # (order, motor steps levelled, rectangles excluded from the fits)
        order, motor = state[:2]
        excluded = state[2] if len(state) > 2 else ()
        parts = self.motor_parts if motor else None
        if order is None:
            if parts is None:
                return piezo
            return math_tools.level_steps(piezo, parts, self.inside_region())
        return math_tools.flatten(piezo, order, self.inside_region(), parts,
                                  self.excluded_mask(excluded))

    def topography_state(self):
        """Flatten of the piezo height in the zero-force topography (see
        flatten_state)."""
        if self.topography_flatten == UNKNOWN_FLATTEN:
            return self.flatten_state()
        return self.topography_flatten

    def sync_topography(self):
        """Zero-force topography with the flatten applied now: the
        topography is the piezo height at the point of contact, so the
        difference of the flattened piezo heights is added (no new
        computation). Returns True if it changed."""
        state = self.flatten_state()
        old = self.topography_state()
        self.topography_flatten = state
        if not self.stiffness_calculated or self.topography is None or \
                old == state:
            return False
        topo = numpy.array(self.topography, dtype=float)
        topo += self.piezo_for(state) - self.piezo_for(old)
        if numpy.isfinite(topo).any():
            topo -= numpy.nanmin(topo)
            self.max_topo = numpy.nanmax(topo)
        self.topography[:, :] = topo
        return True

    def inside_region(self):
        """Pixels of the region of the map (boolean array), None if the
        whole map was recorded."""
        if self.outside_region is None:
            return None
        return numpy.asarray(self.outside_region) == 0

    def nearest_inside(self, i, j):
        """Pixel of the region of the map nearest to the pixel (i, j)."""
        if not self.is_outside(i, j):
            return i, j
        inside = numpy.argwhere(numpy.asarray(self.outside_region) == 0)
        if len(inside) == 0:
            return i, j
        nearest = numpy.argmin((inside[:, 0] - i) ** 2 +
                               (inside[:, 1] - j) ** 2)
        return int(inside[nearest][0]), int(inside[nearest][1])

    def update(self, color=True):
        """Updates the color options and resets the datadict.

        The color arguments let's you decide if you want to reset the
        max value of the colorscales. This update is needed after a new
        computation.
        """
        # Reset nodes list, so that it will be repopulated
        self.datadict = {}

        if self.nbr_pixels_x is not None:
            self.opengl_slice_top = self.nbr_pixels_x - 1
            self.opengl_slice_right = self.nbr_pixels_y - 1

        # Piezo image
        # Piezo height: autoscale (0 to the maximum of the file)
        self.max_piezo = numpy.amax(self.piezo_image)
        if color:
            self.color_opts_piezo[2] = self.max_piezo
            self.color_opts_piezo[3] = self.max_piezo / 2

        if self.stiffness_calculated:
            # Update max_stiffness
            array_stiffness = []
            for i in range(self.nbr_pixels_x):
                for j in range(self.nbr_pixels_y):
                    for k in range(len(self.stiffness_array[i][j])):
                        array_stiffness.append(self.stiffness_array[i][j][k])

            self.max_stiffness = numpy.amax(array_stiffness)
            self.max_topo = numpy.nanmax(self.topography)
            if color:
                self.color_opts_topo[2] = self.max_topo
                self.color_opts_topo[3] = self.max_topo / 2.0
                limits = robust_range(self.sample_elasticity_values(),
                                      self.stiffness_color_log)
                if limits is not None:
                    self.color_opts_stiffness[1] = limits[0]
                    self.color_opts_stiffness[2] = limits[1]
                    self.color_opts_stiffness[3] = sum(limits) / 2.0

        # Jump of contact and work
        if self.work_and_rupture_force1_calculated:
            # Update max_work and rupture_force1 (nan: no jump of contact
            # found)
            self.max_work = finite_max(self.work)
            self.max_rupture_force1 = finite_max(self.rupture_force1)
            if color:
                self.color_opts_work[2] = self.max_work
                self.color_opts_work[3] = self.max_work / 2.0
                self.color_opts_rupture_force1[2] = self.max_rupture_force1
                self.color_opts_rupture_force1[3] = \
                    self.max_rupture_force1 / 2.0

        # Indentation reached by the curves: from the 2nd to the 98th
        # percentile
        if self.stiffness_calculated and color:
            values = self.indentation_depth
            values = values[numpy.isfinite(values)]
            if values.size:
                low, high = numpy.percentile(values, [2, 98])
                if high <= low:
                    high = low + 1e-12
                opts = self.color_opts_indentation_depth
                opts[1], opts[2] = float(low), float(high)
                opts[3] = float(low + high) / 2.0

        # Viscoelasticity
        if self.visco_calculated and color:
            # Moduli: same automatic scale as the elasticity
            for name in ("visco_e0", "visco_storage", "visco_loss"):
                limits = robust_range(getattr(self, name),
                                      self.stiffness_color_log)
                if limits is not None:
                    opts = getattr(self, "color_opts_" + name)
                    opts[1], opts[2] = limits
                    opts[3] = sum(limits) / 2.0

        # Microrheology: moduli with the automatic scale of the elasticity,
        # crossover frequency from the 2nd to the 98th percentile
        if self.microrheo_calculated and color:
            values = numpy.asarray(self.microrheo_crossover, dtype=float)
            values = values[numpy.isfinite(values)]
            if values.size:
                low, high = numpy.percentile(values, [2, 98])
                opts = self.color_opts_microrheo_crossover
                opts[1], opts[2] = float(low), float(max(high, low))
                opts[3] = (opts[1] + opts[2]) / 2.0
            for name in ("microrheo_storage", "microrheo_loss"):
                limits = robust_range(getattr(self, name),
                                      self.stiffness_color_log)
                if limits is not None:
                    opts = getattr(self, "color_opts_" + name)
                    opts[1], opts[2] = limits
                    opts[3] = sum(limits) / 2.0

        # Breakthroughs: force and thickness from the 2nd to the 98th
        # percentile, number from 0 to the maximum
        if self.breakthrough_calculated and color:
            for name in ("breakthrough_force", "breakthrough_thickness"):
                values = getattr(self, name)
                values = values[numpy.isfinite(values)]
                if values.size:
                    low, high = numpy.percentile(values, [2, 98])
                    if high <= low:
                        high = low + 1e-12
                    opts = getattr(self, "color_opts_" + name)
                    opts[1], opts[2] = float(low), float(high)
                    opts[3] = float(low + high) / 2.0
            count = numpy.nanmax(self.breakthrough_count)
            opts = self.color_opts_breakthrough_count
            opts[1], opts[2] = 0, float(max(count, 1))
            opts[3] = opts[2] / 2.0

        # Brush model: from the 2nd to the 98th percentile
        if self.brush_calculated and color:
            for name in ("brush_modulus", "brush_length", "brush_density"):
                values = getattr(self, name)
                values = values[numpy.isfinite(values)]
                if values.size:
                    low, high = numpy.percentile(values, [2, 98])
                    if high <= low:
                        high = low + 1e-12
                    opts = getattr(self, "color_opts_" + name)
                    opts[1], opts[2] = float(low), float(high)
                    opts[3] = float(low + high) / 2.0

        # Plant cells: from the 2nd to the 98th percentile
        if self.plant_calculated and color:
            for name in PLANT_MAPS:
                values = getattr(self, name)
                values = values[numpy.isfinite(values)]
                if values.size:
                    low, high = numpy.percentile(values, [2, 98])
                    if high <= low:
                        high = low + 1e-12
                    opts = getattr(self, "color_opts_" + name)
                    opts[1], opts[2] = float(low), float(high)
                    opts[3] = float(low + high) / 2.0

        # Events
        if self.events_calculated:
            # Note that here, unlike the conditions above, the
            # events arrays have already been updated by the load script

            # Update max_nbr_events
            array = []
            array_events_forces = []
            for i in range(self.nbr_pixels_x):
                for j in range(self.nbr_pixels_y):
                    array.append(len(self.events_forces[i][j]))
                    array_events_forces.append(self._rupture_force2[i][j])

            self.max_nbr_events = numpy.amax(array)
            self.max_rupture_force2 = numpy.amax(array_events_forces)
            if color:
                self.color_opts_events_per_curve[2] = self.max_nbr_events
                self.color_opts_events_per_curve[3] = \
                    int(self.max_nbr_events / 2.0)
                self.color_opts_rupture_force2[2] = self.max_rupture_force2
                self.color_opts_rupture_force2[3] = \
                    self.max_rupture_force2 / 2.0

    @property
    def calculated(self):
        """Checks if at least one computation has been done on the dataset."""
        if self.stiffness_calculated or self.events_calculated or \
                self.work_and_rupture_force1_calculated:
            return True

        else:
            return False

    @property
    def is_single(self):
        """Getter to check if the data is a force map or a single curve.

        If it is a single curve, will return True
        """
        ft = self.file_type

        if ft == "Nanoscope (Single File)" or ft == "JPK (Single File)":
            return True
        else:
            return False

    @property
    def spring_constant(self):
        """Returns the current spring constant.

        If the user has manually changed the spring constant of the cantilever
        we use this value (original value is never modified).
        1e-9 is for N/m to N/nm conversion

        The spring constant is returned in N/nm but stored in N/m
        """
        if self._spring_constant is None:
            return self._original_spring_constant * 1e-9
        else:
            return self._spring_constant * 1e-9

    @spring_constant.setter
    def spring_constant(self, value):
        """Setter for the spring constant."""
        self._spring_constant = value

    @property
    def used_spring_constant(self):
        """Returns the used spring constant.

        The spring constant is returned in N/nm but stored in N/m
        """
        if self._used_spring_constant is not None:
            return self._used_spring_constant * 1e-9
        else:
            return None

    @used_spring_constant.setter
    def used_spring_constant(self, value):
        """Sets the used spring constant."""
        self._used_spring_constant = value

    @property
    def deflection_sensitivity(self):
        """Getter for the deflection sensitivity."""
        if self._deflection_sensitivity is None:
            return self._original_deflection_sensitivity
        else:
            return self._deflection_sensitivity

    @deflection_sensitivity.setter
    def deflection_sensitivity(self, value):
        """Setter for the deflection sensitivity."""
        self._deflection_sensitivity = value

    @property
    def temperature(self):
        """Getter for the temperature."""
        default_temp = 21.0 + 273.15

        if self._original_temperature == -1 and self._temperature is None:
            temp = default_temp
        elif self._original_temperature != -1 and self._temperature is None:
            temp = self._original_temperature
        elif self._temperature is not None:
            temp = self._temperature

        return temp

    @temperature.setter
    def temperature(self, value):
        """Setter for the temperature."""
        self._temperature = value

    @property
    def events_per_curve(self):
        """Getter for the events_per_curve array."""
        return self._events_per_curve

    @property
    def rupture_force2(self):
        """Getter for the rupture_force2 array."""
        return self._rupture_force2

    def get_visco_result(self, name):
        """Map of a result of the viscoelasticity fit (nan if not
        computed)."""
        if not self.visco_calculated or self.visco_results is None:
            return numpy.full((self.nbr_pixels_x, self.nbr_pixels_y),
                              numpy.nan)
        return self.visco_results[:, :, VISCO_RESULTS.index(name)]

    @property
    def visco_e0(self):
        """Scaling modulus E0 of the power law [Pa]: E(t) = E0 / Gamma(1 - b)
        (t / t0)^-b, t0 = 1 s (Tejedor & Garcia 2025)."""
        return self.get_visco_result("e0")

    @property
    def visco_fluidity(self):
        """Fluidity (exponent of the power law, 0: solid, 1: liquid)."""
        return self.get_visco_result("fluidity")

    @property
    def visco_tan_delta(self):
        """Loss tangent of the power law: tan(pi * fluidity / 2)."""
        return numpy.tan(numpy.pi * self.visco_fluidity / 2)

    def visco_modulus(self):
        """Complex modulus of the power law at visco_frequency [Pa]:
        E*(w) = E0 (i w t0) ** b (t0 = 1 s), derived from E0 and the fluidity
        b (no measure at this frequency)."""
        beta = self.visco_fluidity
        omega = 2 * numpy.pi * self.visco_frequency
        return self.visco_e0 * omega ** beta

    @property
    def visco_storage(self):
        """Storage modulus E' at visco_frequency [Pa]."""
        return self.visco_modulus() * \
            numpy.cos(numpy.pi * self.visco_fluidity / 2)

    @property
    def visco_loss(self):
        """Loss modulus E'' at visco_frequency [Pa]."""
        return self.visco_modulus() * \
            numpy.sin(numpy.pi * self.visco_fluidity / 2)

    def get_breakthrough_result(self, name, event=0):
        """Map of a value of a breakthrough (the first one by default) of
        the curves (nan without breakthrough)."""
        nx, ny = self.nbr_pixels_x, self.nbr_pixels_y
        results = self.breakthrough_results
        if not self.breakthrough_calculated or results is None or \
                event >= results.shape[2]:
            return numpy.full((nx, ny), numpy.nan)
        return numpy.array(results[:, :, event, EVENT_VALUES.index(name)],
                           dtype=float)

    def get_brush_result(self, name):
        """Map of a value of the brush model of the curves (nan when not
        fitted)."""
        # Not imported at the top (the module imports the computations)
        from .compute_tools.stiffness import brush
        if not self.brush_calculated or self.brush_results is None:
            return numpy.full((self.nbr_pixels_x, self.nbr_pixels_y),
                              numpy.nan)
        return numpy.array(self.brush_results[:, :,
                                              brush.VALUES.index(name)],
                           dtype=float)

    @property
    def brush_modulus(self):
        """Modulus of the cell body of the brush model [Pa]."""
        return self.get_brush_result("modulus")

    @property
    def brush_length(self):
        """Length of the brush [nm]."""
        return self.get_brush_result("length")

    @property
    def brush_density(self):
        """Grafting density of the brush [1/um^2]."""
        return self.get_brush_result("density")

    def get_plant_result(self, name):
        """Map of a value of the plant cells (see compute_tools.plant.VALUES),
        nan when not found."""
        from .compute_tools import plant
        if not self.plant_calculated or self.plant_results is None:
            return numpy.full((self.nbr_pixels_x, self.nbr_pixels_y),
                              numpy.nan)
        if name in plant.CELL_VALUES:
            # From the current cells (ROIs) and wall thickness
            return numpy.array(plant.cell_values(self)[name], dtype=float)
        return numpy.array(self.plant_results[
            :, :, plant.CURVE_VALUES.index(name)], dtype=float)

    @property
    def used_plant_wall_thickness(self):
        """Thickness of the wall of the plant cells used for the values
        [nm]: the current one (applied when the values are used)."""
        return self.plant_wall_thickness

    @property
    def plant_k_as(self):
        """Apparent stiffness of the cells [N/m]."""
        return self.get_plant_result("k_as")

    @property
    def plant_modulus(self):
        """Modulus of the cell wall (Yamasaki) [Pa]."""
        return self.get_plant_result("modulus")

    @property
    def plant_pressure(self):
        """Turgor pressure (Yamasaki) [Pa]."""
        return self.get_plant_result("pressure")

    @property
    def plant_tau(self):
        """Dimensionless pressure (Yamasaki)."""
        return self.get_plant_result("tau")

    @property
    def plant_strain(self):
        """Strain of the wall used for E and P (Yamasaki), sum of the two
        axes (see plant_tools.STRAIN_METHODS)."""
        return self.get_plant_result("strain")

    @property
    def plant_pressure_hertz(self):
        """Turgor pressure from the elasticity of the Hertz fit
        (Beauzamy) [Pa]."""
        return self.get_plant_result("pressure_hertz")

    def get_microrheo_result(self, name, label=None):
        """Map of a result of the microrheology for a modulation segment
        (its label, see microrheology.labels: "10 Hz", "10 Hz (2)"; the
        segment of the maps by default), nan when not computed."""
        from .compute_tools import microrheology
        nx, ny = self.nbr_pixels_x, self.nbr_pixels_y
        if not self.microrheo_calculated or self.microrheo_results is None:
            return numpy.full((nx, ny), numpy.nan)
        names = microrheology.labels(self)
        if label is None:
            label = microrheology.map_label(self)
        if label not in names:
            return numpy.full((nx, ny), numpy.nan)
        return numpy.array(
            self.microrheo_results[:, :, names.index(label),
                                   microrheology.VALUES.index(name)],
            dtype=float)

    @property
    def microrheo_storage(self):
        """Storage modulus G' at the frequency of the maps [Pa]."""
        return self.get_microrheo_result("storage")

    @property
    def microrheo_loss(self):
        """Loss modulus G'' at the frequency of the maps [Pa]."""
        return self.get_microrheo_result("loss")

    @property
    def microrheo_crossover(self):
        """Crossover frequency G' = G'' of the curves [Hz]."""
        from .compute_tools import microrheology
        return microrheology.crossover_map(self)

    @property
    def microrheo_tan_delta(self):
        """Loss tangent G'' / G' at the frequency of the maps."""
        with numpy.errstate(divide="ignore", invalid="ignore"):
            return self.microrheo_loss / self.microrheo_storage

    @property
    def breakthrough_force(self):
        """Force of the first breakthrough of the curves [N]."""
        return self.get_breakthrough_result("force")

    @property
    def breakthrough_thickness(self):
        """Jump of the separation at the first breakthrough of the curves
        [nm] (thickness of the compressed bilayer)."""
        return self.get_breakthrough_result("thickness")

    @property
    def breakthrough_count(self):
        """Number of breakthroughs of the curves (nan if not computed)."""
        if not self.breakthrough_calculated or \
                self.breakthrough_results is None:
            return numpy.full((self.nbr_pixels_x, self.nbr_pixels_y),
                              numpy.nan)
        forces = self.breakthrough_results[:, :, :,
                                           EVENT_VALUES.index("force")]
        return numpy.isfinite(forces).sum(axis=2).astype(float)

    def sample_elasticity_values(self, corrected=False):
        """Elasticity values of the sample, for the automatic color scale:
        without the substrate, i.e. the pixels where the point of contact
        of the fit was fixed (sample too stiff for the cantilever, failed
        fit) and the pixels of the substrate ROIs. All the values if no
        pixel is left."""
        array = self.stiffness_corrected_array if corrected \
            else self.stiffness_array
        exclude = numpy.zeros((self.nbr_pixels_x, self.nbr_pixels_y), bool)
        if self.has_fit_quality():
            exclude |= self.fit_poc_fixed == 1
        for roi in self.roi_list:
            if roi.glass_coeffs is not None:
                for i, j in roi.values:
                    exclude[i, j] = True
        values = [v for i in range(self.nbr_pixels_x)
                  for j in range(self.nbr_pixels_y) if not exclude[i, j]
                  for v in array[i][j]]
        if not numpy.any(numpy.isfinite(values)):
            values = [v for i in range(self.nbr_pixels_x)
                      for j in range(self.nbr_pixels_y) for v in array[i][j]]
        return values

    def get_fit_quality(self, index):
        """Map of the quality of the elasticity fit: R^2 (index 0), or 1 if
        the point of contact was fixed and 0 if fitted (index 1); nan if
        not computed (Tomography)."""
        values = numpy.full((self.nbr_pixels_x, self.nbr_pixels_y),
                            numpy.nan)
        if self.stiffness_calculated and self.has_fit_quality():
            values = numpy.asarray(
                self.get_node("/results/fit_quality")[:, :, index], float)
        return values

    def has_fit_quality(self):
        """True if the quality of the elasticity fit is stored (Fitting)."""
        return bool(self.stiffness_calculated and self.used_perform_fit)

    @property
    def indentation_depth(self):
        """Maximum indentation reached by each curve in the elasticity fit
        [nm] ([x][y], nan without value)."""
        values = numpy.full((self.nbr_pixels_x, self.nbr_pixels_y), numpy.nan)
        if self.stiffness_calculated:
            values = numpy.asarray(self.indentation[:], dtype=float).copy()
            values[values <= 0] = numpy.nan
        return values

    @property
    def fit_r2(self):
        """R^2 of the elasticity fit (fitted points after the contact)."""
        return self.get_fit_quality(0)

    def poc_detected(self, i, j):
        """Detected point of contact of a curve (threshold above the noise
        of the baseline, before the fit) [z, deflection] in nm, from the
        point of contact of the fit and its shift; None if unknown (not
        fitted)."""
        if not self.has_fit_quality():
            return None
        shift = float(self.get_node("/results/fit_quality")[i, j, 2])
        poc = self.pocs_real[i][j]
        a, b, error = [float(v) for v in self.fits_poc[i][j][:3]]
        if not (numpy.isfinite(shift) and numpy.isfinite(poc[0])):
            return None
        z = float(poc[0]) - shift
        return [z, a * z + b + error]

    def poc_is_fixed(self, i, j):
        """True if the point of contact of the fit of a curve was fixed
        (fallback): the detected point, not moved by the fit."""
        if not self.has_fit_quality():
            return False
        return float(self.get_node("/results/fit_quality")[i, j, 1]) == 1

    @property
    def fit_poc_fixed(self):
        """1 where the point of contact of the elasticity fit was fixed
        (fallback), 0 where it was fitted."""
        return self.get_fit_quality(1)

    def get_color_opts(self, meshgrid_type=None):
        """Color options (list) of a meshgrid type (the current one by
        default)."""
        mt = self.meshgrid_type if meshgrid_type is None else meshgrid_type
        if mt in ("stiffness", "stiffness_slice", "stiffness_corr",
                  "stiffness_corr_slice"):
            return self.color_opts_stiffness
        names = {"piezo": "color_opts_piezo",
                 "topo": "color_opts_topo",
                 "work": "color_opts_work",
                 "rupture_force": "color_opts_rupture_force1",
                 "events_per_curve": "color_opts_events_per_curve",
                 "events_rupture_force": "color_opts_rupture_force2",
                 "visco_e0": "color_opts_visco_e0",
                 "visco_fluidity": "color_opts_visco_fluidity",
                 "visco_tan_delta": "color_opts_visco_tan_delta",
                 "visco_storage": "color_opts_visco_storage",
                 "visco_loss": "color_opts_visco_loss",
                 "breakthrough_force": "color_opts_breakthrough_force",
                 "breakthrough_thickness":
                 "color_opts_breakthrough_thickness",
                 "breakthrough_count": "color_opts_breakthrough_count",
                 "brush_modulus": "color_opts_brush_modulus",
                 "brush_length": "color_opts_brush_length",
                 "brush_density": "color_opts_brush_density",
                 "plant_k_as": "color_opts_plant_k_as",
                 "plant_modulus": "color_opts_plant_modulus",
                 "plant_pressure": "color_opts_plant_pressure",
                 "plant_tau": "color_opts_plant_tau",
                 "plant_pressure_hertz": "color_opts_plant_pressure_hertz",
                 "plant_strain": "color_opts_plant_strain",
                 "microrheo_storage": "color_opts_microrheo_storage",
                 "microrheo_loss": "color_opts_microrheo_loss",
                 "microrheo_tan_delta": "color_opts_microrheo_tan_delta",
                 "microrheo_crossover": "color_opts_microrheo_crossover",
                 "fit_r2": "color_opts_fit_r2",
                 "indentation_depth": "color_opts_indentation_depth",
                 "fit_poc_fixed": "color_opts_fit_poc_fixed"}
        return getattr(self, names[mt])

    @property
    def colortableid(self):
        """Gets the id of the current colortable."""
        return self.get_color_opts()[0]

    @colortableid.setter
    def colortableid(self, value):
        """Sets the id of the current colortable."""
        self.get_color_opts()[0] = value

    @property
    def colortable_min_value(self):
        """Gets the min value of the current colortable."""
        return self.get_color_opts()[1]

    @colortable_min_value.setter
    def colortable_min_value(self, value):
        """Sets the min value of the current colortable."""
        self.get_color_opts()[1] = value

    @property
    def colortable_max_value(self):
        """Gets the max value of the current colortable."""
        return self.get_color_opts()[2]

    @colortable_max_value.setter
    def colortable_max_value(self, value):
        """Sets the max value of the current colortable."""
        self.get_color_opts()[2] = value

    @property
    def colortable_middle_value(self):
        """Gets the middle value of the current colortable."""
        return self.get_color_opts()[3]

    @colortable_middle_value.setter
    def colortable_middle_value(self, value):
        """Sets the middle value of the current colortable."""
        self.get_color_opts()[3] = value

    @property
    def fit_params_poc(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "poc_skip_start": self.fitparam_poc_skip_start,
            "poc_fit_length": self.fitparam_poc_fit_length,
            "poc_refit_option": self.fitparam_poc_refit_option,
            "poc_noise_multiplicator": self.fitparam_poc_noise_multiplicator,
            "poc_refit_times": self.fitparam_poc_refit_times}

        return fit_params

    @property
    def fit_params_joc(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "joc_skip_start": self.fitparam_joc_skip_start,
            "joc_fit_length": self.fitparam_joc_fit_length,
            "joc_refit_option": self.fitparam_joc_refit_option,
            "joc_noise_multiplicator": self.fitparam_joc_noise_multiplicator,
            "joc_refit_times": self.fitparam_joc_refit_times}

        return fit_params

    @property
    def fit_params_joc_events(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "joc_skip_start": self.fitparam_events_joc_skip_start,
            "joc_fit_length": self.fitparam_events_joc_fit_length,
            "joc_refit_option": self.fitparam_events_joc_refit_option,
            "joc_noise_multiplicator":
            self.fitparam_events_joc_noise_multiplicator,
            "joc_refit_times": self.fitparam_events_joc_refit_times}

        return fit_params

    @property
    def used_fit_params_poc(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "poc_skip_start": self.used_fitparam_poc_skip_start,
            "poc_fit_length": self.used_fitparam_poc_fit_length,
            "poc_refit_option": self.used_fitparam_poc_refit_option,
            "poc_noise_multiplicator":
            self.used_fitparam_poc_noise_multiplicator,
            "poc_refit_times": self.used_fitparam_poc_refit_times}

        return fit_params

    @property
    def used_fit_params_joc(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "joc_skip_start": self.used_fitparam_joc_skip_start,
            "joc_fit_length": self.used_fitparam_joc_fit_length,
            "joc_refit_option": self.used_fitparam_joc_refit_option,
            "joc_noise_multiplicator":
            self.used_fitparam_joc_noise_multiplicator,
            "joc_refit_times": self.used_fitparam_joc_refit_times}

        return fit_params

    @property
    def used_fit_params_joc_events(self):
        """Convenient getter for the fit parameters."""
        fit_params = {
            "joc_skip_start": self.used_fitparam_events_joc_skip_start,
            "joc_fit_length": self.used_fitparam_events_joc_fit_length,
            "joc_refit_option": self.used_fitparam_events_joc_refit_option,
            "joc_noise_multiplicator":
            self.used_fitparam_events_joc_noise_multiplicator,
            "joc_refit_times": self.used_fitparam_events_joc_refit_times}

        return fit_params


class singleToMultiWrapper:
    """Class used for the wrapping of one dimensional arrays to two dimensions."""

    def __init__(self, data, nbr_pixels_y):
        """Init as an emtpy array and fill with data."""
        self.array = []
        self.nbr_pixels_y = nbr_pixels_y

        for row in data.iterrows():
            self.array.append(row)

    def __len__(self):
        """Define the __len__, the returned array should have this."""
        return self.nbr_pixels_y

    def __getitem__(self, key):
        """Return the row, depending on the position."""
        return (
            self.array[key * self.nbr_pixels_y:(key + 1) * self.nbr_pixels_y]
        )
