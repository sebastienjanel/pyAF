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

"""Loads Nanosurf force maps (.nhf, Nanosurf Studio).

These are HDF5 files. A spectroscopy grid is a group (group_type
"spectroscopy") with the grid as attributes (rect_axis_size: number of
curves in x and y, rect_axis_range: distance between the first and the last
curves in m, rect_rotation), the probe and its calibration, and the position
of each curve (datasets coordinates_x and coordinates_y, in m).

Each segment of the curves (Advance to Setpoint, Retract...) is a subgroup,
with the segment as JSON (segment_configuration) and one dataset per signal
(signal_id: in_deflection, in_position_z...): the curves one after the
other, their number of points in a block size dataset (named by the
dataset_block_size_source of the signal; the approach stops at the setpoint,
its curves are shorter or longer). The int32 values are converted with
signal_calibration_min and max (for signal_minmax), in the unit of the
signal (V for the deflection, m for the positions). The curves are recorded
back and forth from the bottom left (snake_bottom_left).

The curves are stored like the ones of the JPK files (see LoaderJPK).
"""

import datetime
import json

import h5py
import numpy

from .jpk import LoaderJPK, probe_text

FILE_TYPE = "Nanosurf (Force Map)"
# Height: the z sensor, else the command of the z piezo
HEIGHT_SIGNALS = ("in_position_z", "ctrl_z_pid_command")
DEFLECTION_SIGNAL = "in_deflection"
# Style of a segment from the id of its type (see segment_style)
SEGMENT_STYLES = (("advance", "extend"), ("approach", "extend"),
                  ("retract", "retract"), ("pause", "pause"),
                  ("hold", "pause"), ("wait", "pause"))


def text(value):
    """Attribute as a string."""
    if isinstance(value, (bytes, numpy.bytes_)):
        return value.decode("utf-8", "replace")
    return str(value)


def spectroscopy_grid(h5file):
    """First spectroscopy grid of the file (group), or None."""
    for name in sorted(h5file):
        group = h5file[name]
        if isinstance(group, h5py.Group) and \
                text(group.attrs.get("group_type", "")) == "spectroscopy" \
                and "rect_axis_size" in group.attrs:
            return group
    return None


def segment_style(group):
    """Style of a segment (extend, retract, pause), from the id of its type
    (e.g. ramp_with_setpoint_advance), None for the other segments."""
    segment_id = text(group.attrs.get("segment_id", "")).lower()
    for word, style in SEGMENT_STYLES:
        if word in segment_id:
            return style
    return None


def segment_settings(group):
    """Settings of a segment ({name: value as float, or text})."""
    try:
        config = json.loads(text(group.attrs["segment_configuration"]))
    except (KeyError, ValueError):
        return {}
    settings = {}
    for name, item in config.get("property", {}).items():
        value = item.get("value") if isinstance(item, dict) else item
        try:
            settings[name] = float(value)
        except (TypeError, ValueError):
            settings[name] = value
    return settings


def segment_groups(grid):
    """Segments of the grid, in their order: [(group, style)]."""
    segments = []
    for name in grid:
        group = grid[name]
        if isinstance(group, h5py.Group):
            index = int(group.attrs.get("segment_index", len(segments)))
            segments.append((index, group, segment_style(group)))
    return [(group, style) for _, group, style in sorted(
        segments, key=lambda item: item[0])]


def signals(group):
    """Signals of a segment ({signal_id: (dataset, number of points of each
    curve)})."""
    sizes = {}
    for dataset in group.values():
        block = dataset.attrs.get("dataset_block_size_id")
        if block is not None:
            sizes[text(block)] = numpy.asarray(dataset[:], int)
    found = {}
    for dataset in group.values():
        signal_id = dataset.attrs.get("signal_id")
        block = dataset.attrs.get("dataset_block_size_source")
        if signal_id is not None and block is not None and \
                text(block) in sizes:
            found[text(signal_id)] = (dataset, sizes[text(block)])
    return found


def calibrate(dataset, raw):
    """Values of a signal in its unit, from its raw values (see the
    module)."""
    raw = numpy.asarray(raw, float)
    if "signal_calibration_min" not in dataset.attrs or \
            "signal_minmax" not in dataset.attrs:
        return raw
    low, high = (float(v) for v in dataset.attrs["signal_minmax"])
    cal_min = float(dataset.attrs["signal_calibration_min"])
    cal_max = float(dataset.attrs["signal_calibration_max"])
    return cal_min + (raw - low) * (cal_max - cal_min) / (high - low)


def check_nanosurf(path):
    """(error, number of curves) of a Nanosurf file, for the pre_check:
    error is "" if the file can be loaded."""
    try:
        h5file = h5py.File(path, "r")
    except OSError:
        return "Corrupted file", 0
    try:
        grid = spectroscopy_grid(h5file)
        if grid is None:
            return "Not a Nanosurf force map", 0
        styles = set()
        for group, style in segment_groups(grid):
            found = signals(group)
            if DEFLECTION_SIGNAL in found and \
                    any(name in found for name in HEIGHT_SIGNALS):
                styles.add(style)
        if "extend" not in styles or "retract" not in styles:
            return "No force curves in the file", 0
        size = grid.attrs["rect_axis_size"]
        return "", int(size[0]) * int(size[1])
    except (KeyError, ValueError, TypeError):
        return "Corrupted file", 0
    finally:
        h5file.close()


def nanosurf_date(path):
    """Date of the acquisition ("YYYY-MM-DD HH:MM:SS"), "" if not known."""
    with h5py.File(path, "r") as h5file:
        grid = spectroscopy_grid(h5file)
        created = grid.attrs.get("created") if grid is not None else None
        if created is None:
            created = h5file.attrs.get("created")
        if created is None:
            return ""
        date = datetime.datetime.fromisoformat(
            text(created).replace("Z", "+00:00"))
        return str(date.replace(tzinfo=None)).split(".")[0]


class LoaderNanosurf(LoaderJPK):
    """Class used to load Nanosurf force maps (see LoaderJPK, the curves are
    stored the same way)."""

    def __init__(self, file_info, unique_id):
        h5file = h5py.File(file_info["path"], "r")
        try:
            self.afm_file = h5file
            self.grid_group = spectroscopy_grid(h5file)
            # Signals of each segment, start of each curve in the signals
            self.signals_of = {}
            self.starts_of = {}
            super().__init__(file_info, unique_id)
        finally:
            h5file.close()

    def open_file(self):
        """The file is opened in __init__ (see LoaderJPK)."""

    def fetch_header(self):
        """Saves all the informations in the header."""
        attrs = self.grid_group.attrs

        def value(key, default=None):
            return text(attrs[key]) if key in attrs else default

        def number(key, default=None):
            return float(attrs[key]) if key in attrs else default

        serials = {}
        try:
            serials = json.loads(value("system_serial_numbers", "{}"))
        except ValueError:
            pass
        controller = serials.get("controller")
        self.data.microscope_name = "Nanosurf " + controller if controller \
            else "Nanosurf"
        self.data.version = " ".join(
            part for part in (value("software_name"),
                              value("software_version")) if part)
        probe = " ".join(part for part in (
            value("spm_probe_model_vendor"), value("spm_probe_model_name"))
            if part)
        self.data.probe = probe_text(probe, value("measurement_environment"))
        created = value("created")
        if created:
            date = datetime.datetime.fromisoformat(
                created.replace("Z", "+00:00"))
            self.data.date = str(date.replace(tzinfo=None)).split(".")[0]

        # Grid: rect_axis_range is the distance between the first and the
        # last curves, the pixels are this distance / (number - 1)
        size = [int(n) for n in attrs["rect_axis_size"]]
        extent = [float(r) for r in attrs["rect_axis_range"]]
        self.data.nbr_pixels_x, self.data.nbr_pixels_y = size
        lengths = [r * n / (n - 1) if n > 1 else r
                   for r, n in zip(extent, size)]
        self.data.scan_size_x = lengths[0] * 1e9
        self.data.scan_size_y = lengths[1] * 1e9
        self.data.scan_angle = number("rect_rotation", 0.0)
        self.grid = {"xcenter": number("scanner_offset_x"),
                     "ycenter": number("scanner_offset_y"),
                     "ulength": lengths[0], "vlength": lengths[1],
                     "theta": self.data.scan_angle}
        pattern = None

        if "z_closed_loop_enabled" in attrs:
            self.data.z_closed_loop = "On" if number(
                "z_closed_loop_enabled") else "Off"

        # Segments: the signals of the deflection and of the height
        self.segments_types = []
        self.segments = {"extend": None, "retract": None, "pause": None,
                         "modulation": []}
        settings_of = {}
        for number_segment, (group, style) in enumerate(
                segment_groups(self.grid_group)):
            segment = str(number_segment)
            self.segments_types.append([number_segment, style or "other"])
            found = signals(group)
            self.signals_of[segment] = found
            settings_of[segment] = segment_settings(group)
            if style in ("extend", "retract") and \
                    self.segments[style] is None and \
                    DEFLECTION_SIGNAL in found:
                self.segments[style] = segment
                if pattern is None:
                    pattern = text(found[DEFLECTION_SIGNAL][0].attrs.get(
                        "signal_data_pattern", ""))
        self.nbr_segments = len(self.segments_types)
        if self.segments["extend"] is None or \
                self.segments["retract"] is None:
            raise ValueError("No approach or retraction in the file")
        extend = self.segments["extend"]
        retract = self.segments["retract"]
        for name in HEIGHT_SIGNALS:
            if all(name in self.signals_of[s] for s in (extend, retract)):
                self.height_channel_name = name
                break
        else:
            raise ValueError("No height signal in the file")
        self.data.zsensor_used = self.height_channel_name == "in_position_z"

        # Curves recorded back and forth from the bottom left
        if pattern not in ("", "snake_bottom_left"):
            raise ValueError("Unknown order of the curves: " + pattern)
        self.numbering = "back-and-forth"

        # Number of points of each curve, start of each curve in the
        # signals
        nbr_points = {}
        for segment in (extend, retract):
            sizes = self.signals_of[segment][DEFLECTION_SIGNAL][1]
            nbr_points[segment] = sizes
            self.starts_of[segment] = numpy.r_[0, numpy.cumsum(sizes)[:-1]]
        approach, retraction = nbr_points[extend], nbr_points[retract]
        nbr_curves = min(len(approach), len(retraction),
                         size[0] * size[1])
        approach, retraction = approach[:nbr_curves], retraction[:nbr_curves]
        self.data.real_nbr_pixels = nbr_curves
        valid_curves = (approach > 0) & (retraction > 0)
        if not valid_curves.any():
            raise ValueError("No curve in the file")
        self.corrupted_pixel = [int(flag) for flag in valid_curves]
        self.nbr_points_array_approach = \
            [int(n) if ok else 1 for n, ok in zip(approach, valid_curves)]
        self.nbr_points_array_retraction = \
            [int(n) if ok else 1 for n, ok in zip(retraction, valid_curves)]
        self.nbr_points_array_modulation = []
        self.data.nbr_points_per_curve_approach = \
            int(max(self.nbr_points_array_approach))
        self.data.nbr_points_per_curve_retraction = \
            int(max(self.nbr_points_array_retraction))
        self.data.nbr_points_per_pause_curve = None
        self.data.nbr_points_per_modulation_curve = None

        # Position index and position of each curve
        self.position_indexes = list(range(nbr_curves))
        coordinates = {}
        for dataset in self.grid_group.values():
            if isinstance(dataset, h5py.Dataset):
                coordinates[text(dataset.attrs.get("name", ""))] = dataset
        x = coordinates.get("coordinates_x")
        y = coordinates.get("coordinates_y")
        if x is not None and y is not None:
            self.positions = [[float(a), float(b)] for a, b in
                              zip(x[:nbr_curves], y[:nbr_curves])]
        else:
            self.positions = [[None, None]] * nbr_curves

        # Ramp: speed and length of the segments, the approach stops at the
        # setpoint (duration from its longest curve and its sampling rate)
        app = settings_of[extend]
        ret = settings_of[retract]
        self.data.trig_threshold = app.get("setpoint")
        length = ret.get("length") or app.get("distance_to_record")
        self.data.ramp_size = length * 1e9 if length else 0
        speed_app, speed_ret = app.get("speed"), ret.get("speed")
        if speed_app and speed_ret:
            self.data.approach_velocity = speed_app * 1e9
            self.data.retraction_velocity = speed_ret * 1e9
            if self.data.ramp_size:
                self.data.scan_rate = 1.0 / (
                    self.data.ramp_size / self.data.approach_velocity +
                    self.data.ramp_size / self.data.retraction_velocity)
        else:
            self.data.approach_velocity = 0
            self.data.retraction_velocity = 0
        self.segment_durations = []
        for number_segment, _ in self.segments_types:
            segment = str(number_segment)
            settings = settings_of[segment]
            rate = settings.get("sampling_rate")
            if segment in (extend, retract) and rate:
                points = self.data.nbr_points_per_curve_approach \
                    if segment == extend else \
                    self.data.nbr_points_per_curve_retraction
                self.segment_durations.append(points / rate)
            else:
                self.segment_durations.append(
                    settings.get("duration") or 0.0)
        self.data.segment_durations = self.segment_durations
        self.data.retracted_delay = None
        self.data.extended_delay = None
        for (number_segment, style), duration in zip(
                self.segments_types, self.segment_durations):
            if style == "pause" and number_segment > int(extend) and \
                    self.data.extended_delay is None:
                self.data.extended_delay = duration
        self.data.pause_duration = self.data.extended_delay

        # Deflection: in V, sensitivity [nm/V] and spring constant [N/m] of
        # the calibration of the probe
        sensitivity = number("spm_probe_calibration_deflection_sensitivity")
        spring = number("spm_probe_calibration_spring_constant")
        if not sensitivity or not spring:
            raise ValueError("No calibration of the probe in the file")
        self.data._original_deflection_sensitivity = sensitivity * 1e9
        self.data._original_spring_constant = spring
        self.data._original_temperature = -1

        # General data
        self.data.x_size = self.data.scan_size_x / self.data.nbr_pixels_x
        self.data.y_size = self.data.scan_size_y / self.data.nbr_pixels_y
        self.data.frame = {}

        # Pixel of each curve on the map
        self.place_curves()
        outside = numpy.ones((self.data.nbr_pixels_x,
                              self.data.nbr_pixels_y), int)
        for pixel in self.pixels:
            outside[pixel] = 0
        self.data.outside_region = outside if outside.any() else None

    def fetch_frame(self):
        """No positions of a stage in the Nanosurf files."""

    def read_segment(self, index_nbr, segment, nbr_points):
        """Height [m] and deflection [V] of a segment of a curve (see
        convert_height and convert_deflection)."""
        start = int(self.starts_of[segment][index_nbr])
        values = []
        for name in (self.height_channel_name, DEFLECTION_SIGNAL):
            dataset = self.signals_of[segment][name][0]
            values.append(calibrate(dataset,
                                    dataset[start:start + nbr_points]))
        return values

    def convert_height(self, values):
        """Height [nm] from the height [m] (see read_segment)."""
        return values * 1e9

    def convert_deflection(self, values):
        """Deflection [V] (see read_segment)."""
        return values
