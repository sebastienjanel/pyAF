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

"""Plant cells: position of the force curves on a map, and geometry of the
cells (ROIs drawn on the topography).

Positions (JPK files). The microscope records the position of the tip
scanner, of the sample scanner and of the motorized stage. The position of a
curve on the sample is

    position = tip scanner + base of the tip scanner + scanner motor
               - stage - sample scanner

(missing terms are 0, e.g. without motorized stage), so that single curves
recorded after a map can be placed on it, as long as the stage did not move.
Only files of the same microscope, recorded less than SAME_SESSION hours
apart, are compared (unrelated files without motorized stage would be at
the same positions). A sample moved by hand can not be detected.

Cell geometry (Yamasaki et al. 2025, Planta 261:131; Beauzamy et al. 2015,
Biophys J 108:2448): the axes of the cell are the principal axes of its ROI,
and the half-lengths L are the distances from the centre to the walls along
these axes (Yamasaki Fig. 2b), at the bottoms of the grooves of the
topography. The height of the centre of the cell (ellipse of FIT_FRACTION of
the half-lengths) is fitted with a quadratic surface
z = a x² + b y² + c xy + d x + e y + g, and the curvatures
along the axes, at a point, are the normal curvatures of this surface
(positive for a dome). The mean and Gaussian curvatures are
kM = (k_major + k_minor) / 2 and kG = k_major k_minor (Yamasaki Eq. 13-14),
and f is the structural factor (Eq. 15, 1 for a sphere).
"""

import datetime
import math

import numpy

from .. import shared

# Distance between the stages of two files to consider them at the same
# place [m]
SAME_STAGE = 1e-7
# Maximum time between a map and a single curve recorded on it [h]
SAME_SESSION = 12.0


def frame_from_header(header):
    """Positions of the stage and of the scanners in a JPK header (dict of
    strings): {"tip", "sample", "stage": [x, y] in m or None, "z_motor": m
    or None, "coordinates": name of the frame of the grid or None}."""

    def pair(suffix_x, suffix_y):
        x = y = None
        for key, value in header.items():
            if x is None and key.endswith(suffix_x):
                x = value
            if y is None and key.endswith(suffix_y):
                y = value
        if x in (None, "") or y in (None, ""):
            return None
        return [float(x), float(y)]

    frame = {
        "tip": pair("tip-scanner.scanner-displacement.x",
                    "tip-scanner.scanner-displacement.y"),
        "sample": pair("sample-scanner.scanner-displacement.x",
                       "sample-scanner.scanner-displacement.y"),
        "stage": pair("motor-stage-moved.parameters.transform.translatex",
                      "motor-stage-moved.parameters.transform.translatey"),
        # Base of the tip scanner on the scanner motor, and position of the
        # scanner motor (e.g. 125 um with the HybridStage)
        "tip_base": pair("tip-scanner-base.parameters.transform.translatex",
                         "tip-scanner-base.parameters.transform.translatey"),
        "scanner_motor": pair(
            "scanner-motor-moved.parameters.transform.translatex",
            "scanner-motor-moved.parameters.transform.translatey"),
        "z_motor": None, "coordinates": None}
    for key, value in header.items():
        if frame["z_motor"] is None and \
                key.endswith("z-scanner-map.z-motors.position"):
            frame["z_motor"] = float(value)
        if frame["coordinates"] is None and \
                key.endswith("position-pattern.coordinates.name"):
            frame["coordinates"] = value
    return frame


def sample_position(tip, frame):
    """Position [x, y] (m) on the sample of a point at the position tip of
    the tip scanner (see the module)."""
    x, y = tip
    for name in ("tip_base", "scanner_motor"):
        if frame.get(name) is not None:
            x += frame[name][0]
            y += frame[name][1]
    for name in ("stage", "sample"):
        if frame.get(name) is not None:
            x -= frame[name][0]
            y -= frame[name][1]
    return [x, y]


def map_grid(grid, frame):
    """Grid of a map (xcenter, ycenter, ulength, vlength, theta in m and
    rad) on the sample (see sample_position)."""
    grid = dict(grid)
    if frame.get("coordinates") != "surface":
        grid["xcenter"], grid["ycenter"] = sample_position(
            [grid["xcenter"], grid["ycenter"]], frame)
    return grid


def same_stage(frame_1, frame_2):
    """True if the stages of the two files are at the same position (or if
    both files have no stage)."""
    stage_1, stage_2 = frame_1.get("stage"), frame_2.get("stage")
    if stage_1 is None or stage_2 is None:
        return stage_1 is None and stage_2 is None
    return math.hypot(stage_1[0] - stage_2[0],
                      stage_1[1] - stage_2[1]) < SAME_STAGE


def same_session(data_1, data_2):
    """True if two files were recorded with the same microscope, less than
    SAME_SESSION hours apart (the positions of files without motorized stage
    can not be compared otherwise)."""
    if not data_1.microscope_name or \
            data_1.microscope_name != data_2.microscope_name:
        return False
    try:
        delay = abs((datetime.datetime.fromisoformat(str(data_1.date)) -
                     datetime.datetime.fromisoformat(str(data_2.date)))
                    .total_seconds())
    except ValueError:
        return False
    return delay <= SAME_SESSION * 3600.0


def locate(curve_data, map_data):
    """Position of a single curve on a map: {"x", "y": position on the map
    in nm (as on the plots, from the corner), "i", "j": pixel}, or None if
    the curve is not on the map (other microscope or session, other stage
    position, outside of the map, rotated map, or positions not known)."""
    position = getattr(curve_data, "sample_position", None)
    grid = getattr(map_data, "sample_grid", None)
    if position is None or grid is None or curve_data is map_data:
        return None
    if not same_session(curve_data, map_data):
        return None
    if not same_stage(curve_data.frame or {}, map_data.frame or {}):
        return None
    if abs(grid.get("theta", 0.0)) > 1e-9:
        return None
    x = (position[0] - grid["xcenter"] + grid["ulength"] / 2) * 1e9
    y = (position[1] - grid["ycenter"] + grid["vlength"] / 2) * 1e9
    if not (0 <= x < map_data.scan_size_x and 0 <= y < map_data.scan_size_y):
        return None
    i = int(x / map_data.scan_size_x * map_data.nbr_pixels_x)
    j = int(y / map_data.scan_size_y * map_data.nbr_pixels_y)
    return {"x": x, "y": y, "i": i, "j": j}


def curves_on_map(map_data):
    """Single curves loaded on a map: [(index of the file, data, position
    (see locate))]."""
    located = []
    for index, data in enumerate(shared.exp.list):
        if data.is_single:
            position = locate(data, map_data)
            if position is not None:
                located.append((index, data, position))
    return located


def map_of_curve(curve_data):
    """Loaded map on which a single curve was recorded: (index of the file,
    data, position (see locate)), or None. With several maps at the same
    place (e.g. before and after a plasmolysis), the last one recorded
    before the curve, else the closest one after it."""
    best, best_rank = None, None
    for index, data in enumerate(shared.exp.list):
        if not data.is_single:
            position = locate(curve_data, data)
            if position is None:
                continue
            # (the dates are valid, see same_session)
            delay = (datetime.datetime.fromisoformat(str(curve_data.date)) -
                     datetime.datetime.fromisoformat(str(data.date))
                     ).total_seconds()
            rank = (delay < 0, abs(delay))
            if best is None or rank < best_rank:
                best, best_rank = (index, data, position), rank
    return best


def map_heights(data):
    """Heights of a map [nm] for the cell geometry: the zero-force
    topography when the elasticity is computed, else the piezo height (at
    the setpoint), without flatten (the flatten of each line removes the
    curvature of the cell along the lines), with the z motor steps levelled
    if they are. (array [x][y], name)."""
    state = data.flatten_state()
    level = (None, True) if state is not None and state[1] else None
    if data.stiffness_calculated and data.topography is not None:
        topo = numpy.array(data.topography, dtype=float)
        used = data.topography_state()
        if used != level:
            topo += data.piezo_for(level) - data.piezo_for(used)
        return topo, "zero-force topography"
    return data.piezo_for(level), "piezo height"


def structural_factor(kappa_m, kappa_g):
    """Structural factor f of an ellipsoidal shell (Yamasaki Eq. 15,
    Beauzamy Eq. 1), 1 for a sphere."""
    ratio = kappa_g / kappa_m ** 2
    if abs(ratio) < 1e-12:
        # Limit of a cylinder (kG = 0)
        return 0.75
    root = math.sqrt(max(1.0 - ratio, 0.0))
    return (2.0 + (root - 1.0) / ratio) / (root + 1.0)


# Search of the walls of a cell along its axes: up to this number of times
# the largest distance from the centre to the edge of the ROI, and the rise
# of the height after the bottom of the groove: at least WALL_RISE [µm] and
# WALL_NOISE times the noise of the heights (else the noise makes grooves)
WALL_SEARCH = 4.0
WALL_RISE = 0.02
WALL_NOISE = 4.0
# Local depth of the groove at a wall (height at WALL_SIDE pixels on both
# sides, minus the bottom; the tilt does not count): along the major axis, at
# least this fraction of the shallowest groove of the minor axis (else a
# change of slope of a long cell, minus the tilt of its centre, is a wall)
WALL_SIDE = 2
WALL_DEPTH = 0.2
# Groups of missing pixels filled for the search of the walls and for the
# height profiles: up to this number of pixels
WALL_HOLES = 2


def height_noise(heights):
    """Noise of a height map (same unit), from the third differences along
    the lines: 0 on a quadratic surface (the curvature of the cells is no
    noise), variance 20 sigma² for a white noise; robust (median absolute
    deviation: the grooves and the edges are outliers). 0 if there are too
    few values."""
    third = numpy.diff(numpy.asarray(heights, dtype=float), 3, axis=0)
    third = third[numpy.isfinite(third)]
    if third.size < 10:
        return 0.0
    spread = 1.4826 * numpy.median(numpy.abs(third - numpy.median(third)))
    return float(spread / math.sqrt(20.0))
# Part of the cell where its surface is fitted: ellipse of this fraction of
# the half-lengths
FIT_FRACTION = 0.7


def fill_holes(heights):
    """Heights with the small groups of missing pixels (up to WALL_HOLES,
    not at the edge of the map) replaced by the mean of their neighbours: a
    failed curve does not stop the search of the walls, nor the profiles."""
    from scipy import ndimage
    missing = ~numpy.isfinite(heights)
    filled = heights.copy()
    labels, _ = ndimage.label(missing, numpy.ones((3, 3)))
    for k, (rows, columns) in enumerate(ndimage.find_objects(labels), 1):
        i, j = numpy.nonzero(labels[rows, columns] == k)
        i, j = i + rows.start, j + columns.start
        if len(i) > WALL_HOLES or i.min() == 0 or j.min() == 0 or \
                i.max() == heights.shape[0] - 1 or \
                j.max() == heights.shape[1] - 1:
            continue
        for a, b in zip(i, j):
            filled[a, b] = numpy.nanmean(
                heights[a - 1:a + 2, b - 1:b + 2])
    return filled


def groove_depth(profile, index, side):
    """Local depth of a groove: mean of the heights at side points on both
    sides of its bottom, minus the bottom (largest value within 2 points of
    index). nan too close to the ends of the profile."""
    depths = [(profile[k - side] + profile[k + side]) / 2.0 - profile[k]
              for k in range(max(index - 2, side),
                             min(index + 3, len(profile) - side))]
    return float(max(depths)) if depths else float("nan")


def find_wall(heights, sizes, centre, direction, edge, tilt, search,
              rise=WALL_RISE, min_depth=0.0):
    """(distance [µm] from the centre to the wall, local depth of its groove
    [µm], see groove_depth) along a direction (unit): first bottom of the
    height profile (minus the tilt of the surface at the centre), beyond 30 %
    of the distance to the edge of the ROI (edge) and up to search [µm],
    followed by a rise of rise [µm] and with a local depth of at least
    min_depth [µm]. heights in µm, sizes of the pixels [µm]. None without
    groove (edge of the map, or a cell without neighbours)."""
    from scipy import ndimage
    size_x, size_y = sizes
    step = min(size_x, size_y) / 4.0
    side = int(round(WALL_SIDE * max(size_x, size_y) / step))
    distances = numpy.arange(0.0, search, step)
    points = centre[None, :] + distances[:, None] * direction[None, :]
    inside = (points[:, 0] >= 0) & (points[:, 1] >= 0) & \
        (points[:, 0] <= heights.shape[0] * size_x) & \
        (points[:, 1] <= heights.shape[1] * size_y)
    # Stop at the edge of the map
    last = len(inside) if inside.all() else int(numpy.argmin(inside))
    distances, points = distances[:last], points[:last]
    if len(distances) < 3:
        return None
    profile = ndimage.map_coordinates(
        heights, [points[:, 0] / size_x - 0.5, points[:, 1] / size_y - 0.5],
        order=1, mode="nearest") - (tilt @ direction) * distances
    # Stop at the first pixel without height (outside of the region of the
    # map), as at the edge of the map
    valid = numpy.isfinite(profile)
    if not valid.all():
        last = int(numpy.argmin(valid))
        distances, profile, valid = distances[:last], profile[:last], \
            valid[:last]
        if len(distances) < 3:
            return None
    for k in range(1, len(profile) - 1):
        if distances[k] < 0.3 * edge or not valid[k]:
            continue
        if profile[k] > profile[k - 1] or profile[k] > profile[k + 1]:
            continue
        after = profile[k + 1:][valid[k + 1:]]
        if not len(after) or after.max() - profile[k] < rise:
            continue
        # The bottom: lowest point before the profile rises again
        above = numpy.nonzero(profile[k:] >= profile[k] + rise)[0]
        segment = profile[k:k + above[0]] if len(above) else profile[k:]
        index = k + int(numpy.nanargmin(segment))
        depth = groove_depth(profile, index, side)
        if depth < min_depth:
            continue
        # Parabola through the three points around the bottom
        if 0 < index < len(profile) - 1:
            low, mid, high = profile[index - 1:index + 2]
            curvature = low - 2 * mid + high
            if curvature > 0:
                return float(distances[index] + step * (low - high) /
                             (2 * curvature)), depth
        return float(distances[index]), depth
    return None


# Wall strain of the Yamasaki equations (Eq. 9 convention: 2 (Q - L) / L
# per axis, Q the length of the wall, 2 L its chord): circular arcs of the
# half-length and of the curvature of the cell (Yamasaki), or the length of
# the height profile between the walls
STRAIN_METHODS = ("Circular arcs (Yamasaki)", "Height profile")


def profile_strains(heights, sizes, walls):
    """Strains of the wall along the major and minor axes (Yamasaki
    convention, see STRAIN_METHODS), from the height profile between the two
    walls of each axis: 2 (length of the profile / chord - 1), the chord in
    3D between the bottoms of the grooves (no assumption on the shape of
    the wall, the tilt of the sample does not count). heights in µm (nan
    outside of the map), sizes of the pixels [µm], walls: the 4 ends of the
    axes [x, y] in µm (major then minor). nan where the profile has no
    height. The pixels round the bottoms of the grooves: the strain is
    underestimated with large pixels (caps of spheres of 30 µm: -7 % with
    pixels of 1 µm, -17 % with 2 µm)."""
    from scipy import ndimage
    size_x, size_y = sizes
    step = min(size_x, size_y) / 4.0
    # Cubic interpolation (the linear one cuts the arcs between the pixels),
    # on the heights with the pixels without value filled by the nearest
    # ones; the profiles over these pixels have no strain
    finite = numpy.isfinite(heights)
    if not finite.any():
        return [float("nan")] * 2
    filled = heights
    if not finite.all():
        nearest = ndimage.distance_transform_edt(
            ~finite, return_distances=False, return_indices=True)
        filled = heights[tuple(nearest)]
    strains = []
    for start, end in ((walls[0], walls[1]), (walls[2], walls[3])):
        start, end = numpy.asarray(start), numpy.asarray(end)
        length = float(numpy.linalg.norm(end - start))
        count = max(int(math.ceil(length / step)), 2) + 1
        t = numpy.linspace(0.0, 1.0, count)
        points = start[None, :] + t[:, None] * (end - start)[None, :]
        coordinates = [points[:, 0] / size_x - 0.5,
                       points[:, 1] / size_y - 0.5]
        z = ndimage.map_coordinates(filled, coordinates, order=3,
                                    mode="nearest")
        valid = ndimage.map_coordinates(finite.astype(float), coordinates,
                                        order=1, mode="nearest") > 0.99
        if not valid.all() or length <= 0:
            strains.append(float("nan"))
            continue
        arc = numpy.sum(numpy.hypot(numpy.diff(t * length), numpy.diff(z)))
        chord = math.hypot(length, z[-1] - z[0])
        strains.append(2.0 * (arc / chord - 1.0))
    return strains


def fit_surface(x, y, z, centre):
    """Quadratic surface z = a dx² + b dy² + c dx dy + d dx + e dy + g
    around the centre (least squares): (coefficients, RMS in units of z)."""
    dx, dy = x - centre[0], y - centre[1]
    matrix = numpy.column_stack([dx ** 2, dy ** 2, dx * dy, dx, dy,
                                 numpy.ones_like(dx)])
    coeffs, *_ = numpy.linalg.lstsq(matrix, z, rcond=None)
    rms = float(numpy.sqrt(numpy.mean((matrix @ coeffs - z) ** 2)))
    return coeffs, rms


def cell_geometry(data, pixels, points=None):
    """Geometry of a cell from the pixels [[i, j], ...] of its ROI.

    The ROI gives the cell (centre and axes); its size is measured on the
    topography, so that it does not depend on how the ROI is drawn: the
    walls are the bottoms of the grooves along the axes (see find_wall; the
    edge of the ROI where none is found), and the surface is fitted on the
    pixels of the map in the ellipse of FIT_FRACTION of the half-lengths.

    points: positions [[x, y], ...] (nm, as on the plots) where the
    curvatures are computed, after the centre of the ROI.

    Returns a dict (lengths in µm, curvatures in 1/µm): pixels, area,
    centre, angle (of the major axis, degrees from x), L_major, L_minor
    (half-lengths), walls (positions [x, y] of the 4 ends of the axes, major
    then minor), walls_found (number of walls found in the topography, of
    4), strains_profile (strains along the major and minor axes from the
    height profile, see profile_strains), fitted (number of pixels of the
    fit), rms (of the fit, nm), heights (name of the map), and points: for
    each point, x, y, k_major, k_minor, kM, kG, f, k1, k2 (principal
    curvatures), dome (both principal curvatures positive), strains_arcs
    (strains of the circular arcs, Yamasaki Eq. 9). None if there are less
    than 6 pixels."""
    pixels = numpy.array(pixels, dtype=int).reshape(-1, 2)
    if len(pixels) < 6:
        return None
    heights, name = map_heights(data)
    heights = numpy.asarray(heights, dtype=float) / 1000.0
    size_x = data.scan_size_x / data.nbr_pixels_x / 1000.0
    size_y = data.scan_size_y / data.nbr_pixels_y / 1000.0
    usable = numpy.isfinite(heights)
    inside = data.inside_region()
    if inside is not None:
        usable &= inside
    # Pixels outside of the region (smart shapes: at 0) are no grooves
    heights = numpy.where(usable, heights, numpy.nan)

    # Centres of the pixels [µm]
    used = usable[pixels[:, 0], pixels[:, 1]]
    x = (pixels[used, 0] + 0.5) * size_x
    y = (pixels[used, 1] + 0.5) * size_y
    z = heights[pixels[used, 0], pixels[used, 1]]
    if len(x) < 6:
        return None
    centre = numpy.array([x.mean(), y.mean()])

    # Axes of the cell: principal axes of the pixels of the ROI
    values, vectors = numpy.linalg.eigh(numpy.cov(numpy.vstack(
        [x - centre[0], y - centre[1]])))
    major = vectors[:, numpy.argmax(values)]
    if major[0] < 0:
        major = -major
    minor = numpy.array([-major[1], major[0]])

    # Distances from the centre to the edge of the ROI
    roi = numpy.zeros((data.nbr_pixels_x, data.nbr_pixels_y), bool)
    roi[pixels[:, 0], pixels[:, 1]] = True
    step = min(size_x, size_y) / 4.0

    def roi_edge(direction):
        distance = 0.0
        while True:
            point = centre + (distance + step) * direction
            i = int(math.floor(point[0] / size_x))
            j = int(math.floor(point[1] / size_y))
            if not (0 <= i < roi.shape[0] and 0 <= j < roi.shape[1]) \
                    or not roi[i, j]:
                break
            distance += step
        return distance + step / 2.0

    # Half-lengths: from the centre to the walls, mean of the two directions
    # (tilt of the sample: slope of the surface of the ROI at the centre)
    # (searched up to WALL_SEARCH times the largest distance to the edge of
    # the ROI: the first groove is the wall, also with a narrow ROI)
    tilt = fit_surface(x, y, z, centre)[0][3:5]
    directions = [major, -major, minor, -minor]
    edges = [roi_edge(direction) for direction in directions]
    search = WALL_SEARCH * max(edges)
    rise = max(WALL_RISE, WALL_NOISE * height_noise(heights))
    searched = fill_holes(heights)
    half_lengths, walls, found, min_depth = [0.0] * 2, [None] * 4, 0, 0.0
    # Minor axis first: its grooves give the depth expected on the major one
    for axis in (2, 0):
        lengths, depths = [], []
        for k in (axis, axis + 1):
            # Without groove on the heights minus the tilt, the heights as
            # they are: far from the centre, its slope can hide a groove
            wall = None
            for slope in (tilt, numpy.zeros(2)):
                wall = find_wall(searched, (size_x, size_y), centre,
                                 directions[k], edges[k], slope, search,
                                 rise, min_depth)
                if wall is not None:
                    break
            if wall is not None:
                found += 1
                depths.append(wall[1])
            lengths.append(edges[k] if wall is None else wall[0])
            walls[k] = (centre + lengths[-1] * directions[k]).tolist()
        half_lengths[axis // 2] = sum(lengths) / 2.0
        depths = [depth for depth in depths if depth > 0]
        if axis == 2 and depths:
            min_depth = WALL_DEPTH * min(depths)

    # Quadratic surface, in µm, on the centre of the cell (pixels of the
    # map in the ellipse), the ROI if too few pixels
    grid_i, grid_j = numpy.nonzero(usable)
    gx, gy = (grid_i + 0.5) * size_x, (grid_j + 0.5) * size_y
    along = (gx - centre[0]) * major[0] + (gy - centre[1]) * major[1]
    across = (gx - centre[0]) * minor[0] + (gy - centre[1]) * minor[1]
    central = (along / (FIT_FRACTION * half_lengths[0])) ** 2 + \
        (across / (FIT_FRACTION * half_lengths[1])) ** 2 <= 1.0
    if central.sum() >= 6:
        x_fit, y_fit = gx[central], gy[central]
        z_fit = heights[grid_i[central], grid_j[central]]
    else:
        x_fit, y_fit, z_fit = x, y, z
    coeffs, rms = fit_surface(x_fit, y_fit, z_fit, centre)
    a, b, c, d, e, _ = coeffs
    hessian = numpy.array([[2 * a, c], [c, 2 * b]])

    points = [[centre[0] * 1000.0, centre[1] * 1000.0]] + list(points or [])
    results = []
    for point in points:
        px, py = point[0] / 1000.0 - centre[0], point[1] / 1000.0 - centre[1]
        gradient = numpy.array([2 * a * px + c * py + d,
                                c * px + 2 * b * py + e])
        norm = 1.0 + gradient @ gradient

        def normal_curvature(direction):
            # Normal curvature along the direction (unit, in the plane of
            # the map), positive for a dome
            slope = gradient @ direction
            return float(-(direction @ hessian @ direction) /
                         (math.sqrt(norm) * (1.0 + slope ** 2)))

        k_major = normal_curvature(major)
        k_minor = normal_curvature(minor)
        kappa_m = (k_major + k_minor) / 2.0
        kappa_g = k_major * k_minor
        # Principal curvatures (shape operator of the surface)
        metric = numpy.eye(2) + numpy.outer(gradient, gradient)
        shape = numpy.linalg.solve(metric, -hessian / math.sqrt(norm))
        k1, k2 = sorted(numpy.real(numpy.linalg.eigvals(shape)),
                        reverse=True)
        results.append({
            "x": float(point[0]), "y": float(point[1]),
            "k_major": k_major, "k_minor": k_minor, "kM": kappa_m,
            "kG": kappa_g,
            "f": structural_factor(kappa_m, kappa_g)
            if kappa_m != 0 else float("nan"),
            "k1": float(k1), "k2": float(k2),
            "dome": bool(k1 > 0 and k2 > 0),
            "strains_arcs": [wall_strain(half_lengths[0], k_major),
                             wall_strain(half_lengths[1], k_minor)]})

    return {"pixels": int(len(x)),
            "area": float(len(x) * size_x * size_y),
            "centre": [float(centre[0]), float(centre[1])],
            "angle": float(math.degrees(math.atan2(major[1], major[0]))),
            "L_major": half_lengths[0], "L_minor": half_lengths[1],
            "walls": walls, "walls_found": found,
            "strains_profile": profile_strains(searched, (size_x, size_y),
                                               walls),
            "fitted": int(len(x_fit)), "rms": rms * 1000.0,
            "heights": name, "points": results}


# Apparent stiffness of the cell (slope of the force vs the indentation at
# large indentation): Yamasaki et al. 2025 (Eq. 16), the derivative of the
# force is fitted with k = k_as (1 - exp(-alpha (delta - beta))); Beauzamy
# et al. 2015, linear fit of the force between 75 and 100 % of the maximum.
STIFFNESS_METHODS = ("Derivative (Yamasaki)", "Force range (Beauzamy)")


# The derivative is fitted from this distance before the point of contact of
# the elasticity [m] (negative indentation): the part without contact is in
# the fit, and beta does not depend on the point of contact, which moves with
# the range of the Hertz fit
BEFORE_CONTACT = 500e-9


def force_indentation(data, i, j, method=0):
    """Indentation [m] and force [N] of the loading (approach) and of the
    unloading (retraction) of a curve, from its point of contact (elasticity
    computed), or from BEFORE_CONTACT before it for the derivative (method, see
    STIFFNESS_METHODS): ((delta, force) of the loading, (delta, force) of the
    unloading), each in the order of the indentation, or None."""
    from ..compute_tools.viscoelasticity.main import prepare_curve
    if not data.stiffness_calculated:
        return None
    curve = prepare_curve(data, i, j, {"drag_correction": False},
                          whole=True)
    if curve is None:
        return None
    delta, force, k_tm = curve
    before = BEFORE_CONTACT if method == 0 else 0.0
    parts = []
    for part in (slice(0, k_tm + 1), slice(k_tm, None)):
        d, f = numpy.asarray(delta[part]), numpy.asarray(force[part])
        inside = numpy.isfinite(d) & numpy.isfinite(f) & (d > -before)
        d, f = d[inside], f[inside]
        order = numpy.argsort(d, kind="stable")
        parts.append((d[order], f[order]))
    if min(numpy.count_nonzero(part[0] > 0) for part in parts) < 10:
        return None
    return parts


def derivative(delta, force, nbr_points=200, window=0.05):
    """Derivative dF/ddelta [N/m] on a regular grid of the indentation
    (mean of the force in nbr_points bins, then a Savitzky-Golay filter of
    the given width, fraction of the indentation range): (delta, k)."""
    from scipy.signal import savgol_filter
    edges = numpy.linspace(delta[0], delta[-1], nbr_points + 1)
    index = numpy.clip(numpy.searchsorted(edges, delta, side="right") - 1,
                       0, nbr_points - 1)
    counts = numpy.bincount(index, minlength=nbr_points)
    sums = numpy.bincount(index, weights=force, minlength=nbr_points)
    filled = counts > 0
    centres = (edges[:-1] + edges[1:]) / 2.0
    grid, values = centres[filled], sums[filled] / counts[filled]
    if len(grid) < 7:
        return None
    length = max(5, int(round(window * len(grid))) | 1)
    length = min(length, len(grid) - (1 - len(grid) % 2))
    step = (grid[-1] - grid[0]) / (len(grid) - 1)
    slope = savgol_filter(numpy.interp(
        numpy.linspace(grid[0], grid[-1], len(grid)), grid, values),
        length, 2, deriv=1, delta=step)
    return numpy.linspace(grid[0], grid[-1], len(grid)), slope


# End of the indentation not fitted (fraction of the range): the derivative
# is not reliable where the piezo turns back (edge of the filter)
END_EXCLUDED = 0.03


def stiffness_derivative(delta, force, window=0.05):
    """Apparent stiffness from the derivative of the force (Yamasaki Eq.
    16, with k = 0 before beta, which can be before the point of contact,
    at a negative indentation): {"k_as" [N/m], "alpha" [1/m], "beta" [m],
    "r2" (after beta only), "delta", "k" (derivative), "fit" (fitted
    derivative)}, or None."""
    from scipy.optimize import curve_fit
    curve = derivative(delta, force, window=window)
    if curve is None:
        return None
    grid, slope = curve
    kept = grid <= grid[0] + (grid[-1] - grid[0]) * (1.0 - END_EXCLUDED)
    grid, slope = grid[kept], slope[kept]
    if len(grid) < 7:
        return None

    def model(d, k_as, alpha, beta):
        return k_as * (1.0 - numpy.exp(-alpha * numpy.maximum(d - beta,
                                                               0.0)))

    top = slope[int(len(slope) * 0.75):]
    k0 = float(numpy.median(top)) if len(top) else float(slope.max())
    if not k0 > 0:
        return None
    # Start of the rise: after the last low value (noise of the baseline)
    low = numpy.nonzero(slope[:int(len(slope) * 0.75)] <= 0.1 * k0)[0]
    beta0 = float(grid[low[-1]]) if len(low) else float(grid[0])
    guess = [k0, 3.0 / (grid[-1] - beta0), beta0]
    try:
        params, _ = curve_fit(
            model, grid, slope, p0=guess,
            bounds=([0.0, 0.0, grid[0]], [numpy.inf, numpy.inf, grid[-1]]),
            maxfev=5000)
    except (RuntimeError, ValueError):
        return None
    fit = model(grid, *params)
    # R^2 after beta only: the flat part without contact would raise it
    contact = grid > params[2]
    r2 = float("nan")
    if contact.sum() >= 3:
        residual = numpy.sum((slope - fit)[contact] ** 2)
        total = numpy.sum((slope[contact] - slope[contact].mean()) ** 2)
        if total > 0:
            r2 = float(1.0 - residual / total)
    return {"k_as": float(params[0]), "alpha": float(params[1]),
            "beta": float(params[2]), "r2": r2, "delta": grid,
            "k": slope, "fit": fit}


def stiffness_force_range(delta, force, start=75.0, stop=100.0):
    """Apparent stiffness: slope of a linear fit of the force between start
    and stop % of its maximum (Beauzamy et al. 2015): {"k_as" [N/m], "r2",
    "delta", "force" (fitted part), "fit"}, or None."""
    maximum = force.max()
    used = (force >= maximum * start / 100.0) & \
        (force <= maximum * stop / 100.0)
    if used.sum() < 5:
        return None
    d, f = delta[used], force[used]
    slope, intercept = numpy.polyfit(d, f, 1)
    fit = slope * d + intercept
    total = numpy.sum((f - f.mean()) ** 2)
    return {"k_as": float(slope),
            "r2": float(1.0 - numpy.sum((f - fit) ** 2) / total)
            if total > 0 else float("nan"),
            "delta": d, "force": f, "fit": fit}


def stiffness_of_curves(curves, method=0, window=0.05, start=75.0,
                        stop=100.0):
    """Apparent stiffness of the loading and of the unloading (curves, see
    force_indentation): {"approach", "retraction", "k_as"} (see
    apparent_stiffness)."""
    results = {}
    for name, (delta, force) in zip(("approach", "retraction"), curves):
        if method == 0:
            results[name] = stiffness_derivative(delta, force, window)
        else:
            results[name] = stiffness_force_range(delta, force, start, stop)
    found = [results[name]["k_as"] for name in ("approach", "retraction")
             if results[name] is not None]
    results["k_as"] = float(numpy.mean(found)) if found else float("nan")
    return results


def stiffness_task(task):
    """Apparent stiffness of curves, in a process of the computation (see
    multiproc.compute_curves). task: settings of stiffness_of_curves
    ("common") and list of (i, j, curves) ("curves"). Returns the list of
    (i, j, values): k_as, k and R^2 of the approach and of the
    retraction (nan when not found)."""
    results = []
    for i, j, curves in task["curves"]:
        result = stiffness_of_curves(curves, **task["common"])
        values = [result["k_as"]]
        for key in ("k_as", "r2"):
            for name in ("approach", "retraction"):
                part = result[name]
                values.append(part[key] if part else float("nan"))
        results.append((i, j, values))
    return results


def apparent_stiffness(data, i, j, method=0, window=0.05, start=75.0,
                       stop=100.0):
    """Apparent stiffness of the curve (i, j), loading and unloading (see
    STIFFNESS_METHODS): {"approach": result or None, "retraction": result
    or None, "k_as": mean of the two (or the one found), "curves":
    (loading, unloading) from force_indentation}, or None without point of
    contact."""
    curves = force_indentation(data, i, j, method)
    if curves is None:
        return None
    results = stiffness_of_curves(curves, method, window, start, stop)
    results["curves"] = curves
    return results


# The shell formulas are valid for a large dimensionless pressure (tau >> 1,
# Yamasaki Eq. 2): below this value the curves are reported (warning)
TAU_MIN = 5.0


# Turgor pressure and modulus of the cell wall, shell of thickness t and
# mean curvature kM indented at a point (Vella et al. 2012; Beauzamy et al.
# 2015; Yamasaki et al. 2025, Eq. 1):
#
#     k_as = pi P f / (kM log(P f c / (E t^2 kM^2))),  c = sqrt(3 (1 - nu^2))
#
# valid for a large dimensionless pressure tau = P f c / (2 E t^2 kM^2)
# (Eq. 2, tau >> 1).
# Yamasaki: the strain of the wall, from its curvature (Eq. 9), gives the
# second equation (Eq. 6, P = E t kM (e_major + e_minor) / f), and E and P
# are explicit (Eq. 10-11).
# Beauzamy: E is the elasticity of the Hertz fit (shallow indentation, below
# the thickness of the wall), and P is the root of Eq. 1.


def wall_strain(half_length, curvature):
    """Strain of the cell wall along an axis (Yamasaki Eq. 9), from its
    half-length L [m] and its curvature [1/m]: 2 (asin(L k) / (L k) - 1),
    nan if L k is not in ]0, 1]."""
    product = half_length * curvature
    if not 0 < product <= 1:
        return float("nan")
    return 2.0 * (math.asin(product) / product - 1.0)


def pressure_yamasaki(k_as, geometry, thickness, poisson_ratio):
    """Modulus E [Pa], pressure P [Pa] and dimensionless pressure tau of the
    wall (Yamasaki Eq. 10, 11 and 2) from the apparent stiffness [N/m], the
    geometry of the cell at the curve (lengths [m], curvatures [1/m]:
    L_major, L_minor, k_major, k_minor, kM, f; strain: the sum of the
    strains of the two axes, by default from the circular arcs, Eq. 9) and
    the thickness of the wall [m]. nan without solution (saddle, flat or
    too curved wall)."""
    nan = (float("nan"),) * 3
    kappa_m, f = geometry["kM"], geometry["f"]
    strain = geometry.get("strain")
    if strain is None:
        strain = wall_strain(geometry["L_major"], geometry["k_major"]) + \
            wall_strain(geometry["L_minor"], geometry["k_minor"])
    if not (kappa_m > 0 and f > 0 and numpy.isfinite(strain) and
            strain > 0 and k_as > 0):
        return nan
    c = math.sqrt(3.0 * (1.0 - poisson_ratio ** 2))
    argument = strain * c / (thickness * kappa_m)
    if argument <= 1:
        return nan
    log = math.log(argument)
    modulus = k_as * log / (math.pi * thickness * strain)
    pressure = k_as * kappa_m * log / (math.pi * f)
    return modulus, pressure, argument / 2.0


def pressure_beauzamy(k_as, modulus, geometry, thickness, poisson_ratio):
    """Pressure P [Pa] and dimensionless pressure tau, root of Eq. 1 with
    the modulus E [Pa] of the wall (Hertz fit). With u = P f c / (E t^2
    kM^2) = 2 tau, Eq. 1 is u / log(u) = k_as c / (pi E t^2 kM), solved on
    the branch u > e (large pressures). nan without solution."""
    from scipy.special import lambertw
    nan = (float("nan"),) * 2
    kappa_m, f = geometry["kM"], geometry["f"]
    if not (kappa_m > 0 and f > 0 and k_as > 0 and modulus > 0):
        return nan
    c = math.sqrt(3.0 * (1.0 - poisson_ratio ** 2))
    ratio = k_as * c / (math.pi * modulus * thickness ** 2 * kappa_m)
    if ratio <= math.e:
        # u / log(u) >= e: k_as too small for this modulus
        return nan
    u = float(numpy.real(-ratio * lambertw(-1.0 / ratio, -1)))
    pressure = u * modulus * thickness ** 2 * kappa_m ** 2 / (f * c)
    return pressure, u / 2.0
