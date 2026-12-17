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


"""Checks of the calculations of pyAF on synthetic data with known results
(no file, no window): flatten and levelling of the z motor steps,
zero-force topography after a flatten, contact models and bottom effect
correction (docs/models.md, sections 3 and 5), adhesion (section 9),
dynamic force spectroscopy (section 11), plant cells (section 13), the
order of the files of the loading window, the pixels sorted into the ROIs
by ROI assistance, the curves sorted from a few marked curves, and the
automatic tilt correction.

Usage (from the pyAF folder):
    .venv/bin/python -m unittest discover tests
"""

import math
import os
import re
import sys
import types
import unittest
from unittest import mock

import numpy

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.compute_tools.stiffness import bec  # noqa: E402
from src.compute_tools.stiffness import contact_models  # noqa: E402
from src.compute_tools.work_and_rupture_force import \
    work_and_rupture_force_compute as work  # noqa: E402
from src.load_and_save.pre_check import sort_infos  # noqa: E402
from src.single import SingleFile, UNKNOWN_FLATTEN  # noqa: E402
from src.tools import auto_roi  # noqa: E402
from src.tools import curve_sorting  # noqa: E402
from src.tools import dfs_tools  # noqa: E402
from src.tools import math_tools  # noqa: E402
from src.tools import search_joc  # noqa: E402
from src.tools import tilt_tools  # noqa: E402
from src.tools.results_sorting import summary  # noqa: E402
from src.tools import plant_tools  # noqa: E402
from src.load_and_save.file_loader import nanosurf  # noqa: E402
from src.tools import pickle_tools, project_codec  # noqa: E402
from src import experiment  # noqa: E402

NX, NY = 40, 30


def grids(nx=NX, ny=NY):
    """Pixel coordinates x, y of a map [x][y]."""
    return numpy.meshgrid(numpy.arange(nx, dtype=float),
                          numpy.arange(ny, dtype=float), indexing="ij")


def surface(nx=NX, ny=NY):
    """Smooth sample: a bump on a gentle slope [nm]."""
    x, y = grids(nx, ny)
    return 800.0 * numpy.exp(-((x - nx / 2) ** 2 + (y - ny / 2) ** 2) /
                             (2 * 8.0 ** 2)) + 3.0 * x + 2.0 * y


def scan_parts(nx, ny, lengths):
    """Parts of a map between the moves of the z motor: runs of curves of
    the given lengths, in the order of a back-and-forth scan (lines along
    x)."""
    parts = numpy.zeros((nx, ny), int)
    order = []
    for j in range(ny):
        line = range(nx) if j % 2 == 0 else range(nx - 1, -1, -1)
        order += [(i, j) for i in line]
    position = 0
    for number, length in enumerate(lengths):
        for pixel in order[position:position + length]:
            parts[pixel] = number
        position += length
    for pixel in order[position:]:
        parts[pixel] = len(lengths)
    return parts


class Flatten(unittest.TestCase):
    """math_tools.flatten: along the scan lines (x, for each y)."""

    def test_order_0_removes_the_offset_of_each_line(self):
        data = surface() + numpy.linspace(0, 5000, NY)[None, :]
        flat = math_tools.flatten(data, 0)
        medians = numpy.median(flat, axis=0)
        self.assertLess(numpy.ptp(medians), 1e-9)

    def test_lines_are_along_x(self):
        # Offsets between the lines (y) are removed, not between the
        # columns (x)
        offsets = numpy.random.default_rng(1).normal(0, 1000, NY)
        flat = math_tools.flatten(numpy.zeros((NX, NY)) + offsets, 0)
        self.assertLess(numpy.ptp(flat), 1e-9)

    def test_excluded_feature(self):
        # A high feature (cell) on a tilted substrate: left out of the fits,
        # the substrate is flat; in the fits, it tilts the lines
        x, y = grids()
        data = 3.0 * x + 50.0 * y + 7.0
        cell = (x < NX // 2) & (y > NY // 4) & (y < 3 * NY // 4)
        data = data + numpy.where(cell, 2000.0, 0.0)
        excluded = numpy.zeros((NX, NY), bool)
        excluded[:NX // 2 + 2, NY // 4 - 1:3 * NY // 4 + 2] = True
        substrate = ~excluded
        flat = math_tools.flatten(data, 1, excluded=excluded)
        self.assertLess(numpy.ptp(flat[substrate]), 1e-6)
        # The excluded pixels are flattened with their line
        self.assertAlmostEqual(float(numpy.median(flat[cell])), 2000.0,
                               delta=1e-6)
        biased = math_tools.flatten(data, 1)
        self.assertGreater(numpy.ptp(biased[substrate]), 100)

    def test_order_1_removes_the_tilt_of_each_line(self):
        x, y = grids()
        data = (2.0 + 0.1 * y) * x + 50.0 * y + 7.0
        self.assertLess(numpy.ptp(math_tools.flatten(data, 1)), 1e-6)

    def test_order_2_removes_the_curvature_of_each_line(self):
        x, y = grids()
        data = 0.3 * x ** 2 - 4.0 * x + 10.0 * y
        self.assertLess(numpy.ptp(math_tools.flatten(data, 2)), 1e-6)

    def test_pixels_outside_the_region(self):
        x, y = grids()
        data = 2.0 * x + 10.0 * y
        inside = numpy.ones((NX, NY), bool)
        inside[:5, :] = False
        data[~inside] = 1e9
        flat = math_tools.flatten(data, 1, inside)
        # The fit ignores them, and they are set to the minimum (0)
        self.assertLess(numpy.ptp(flat[inside]), 1e-6)
        self.assertTrue(numpy.all(flat[~inside] == 0))
        self.assertEqual(flat.min(), 0)


class MotorSteps(unittest.TestCase):
    """math_tools.level_steps: offsets of the parts between the moves of
    the z motor, also in the middle of the lines."""

    def setUp(self):
        rng = numpy.random.default_rng(2)
        self.surface = surface()
        lengths = rng.integers(15, 90, 25)
        self.parts = scan_parts(NX, NY, lengths)
        self.offsets = rng.normal(0, 3000, self.parts.max() + 1)
        self.data = self.surface + self.offsets[self.parts]

    def test_mid_line_steps(self):
        # At least one part starts in the middle of a line
        starts = numpy.diff(self.parts, axis=0) != 0
        self.assertTrue(starts.any())

    def test_offsets_removed(self):
        levelled = math_tools.level_steps(self.data, self.parts)
        error = levelled - self.surface
        self.assertLess(numpy.ptp(error), 5.0)

    def test_reference_is_the_largest_part(self):
        levelled = math_tools.level_steps(self.data, self.parts)
        largest = numpy.argmax(numpy.bincount(self.parts.ravel()))
        mask = self.parts == largest
        numpy.testing.assert_allclose(levelled[mask], self.data[mask])

    def test_pixels_without_curve_are_kept(self):
        parts = self.parts.copy()
        parts[:3, :3] = -1
        levelled = math_tools.level_steps(self.data, parts)
        numpy.testing.assert_array_equal(levelled[:3, :3],
                                         self.data[:3, :3])

    def test_flatten_after_levelling(self):
        flat = math_tools.flatten(self.data, 0, None, self.parts)
        expected = math_tools.flatten(self.surface, 0)
        self.assertLess(numpy.abs(flat - expected).max(), 5.0)


class FakeFile:
    """The attributes of a file (SingleFile) used by the flatten of the
    piezo height and by the zero-force topography."""

    flatten_state = SingleFile.flatten_state
    piezo_for = SingleFile.piezo_for
    excluded_mask = SingleFile.excluded_mask
    topography_state = SingleFile.topography_state
    sync_topography = SingleFile.sync_topography

    def __init__(self, piezo, parts=None):
        self.piezo_image = piezo
        self.motor_parts = parts
        self.flatten_applied = False
        self.applied_flatten_order = None
        self.applied_flatten_motor = False
        self.applied_flatten_excluded = ()
        self.stiffness_calculated = False
        self.topography = None
        self.topography_flatten = UNKNOWN_FLATTEN
        self.max_topo = None
        self.outside_region = None
        self.scan_size_x = self.scan_size_y = 0.0
        self.nbr_pixels_x, self.nbr_pixels_y = piezo.shape

    @staticmethod
    def inside_region():
        return None

    def compute_topography(self, contact):
        """Topography as computed by the elasticity: piezo height (with the
        flatten applied) plus the height of the point of contact of each
        curve, minimum at 0."""
        topo = self.piezo_for(self.flatten_state()) + contact
        self.topography = topo - topo.min()
        self.topography_flatten = self.flatten_state()
        self.stiffness_calculated = True

    def set_flatten(self, order, motor=False):
        self.flatten_applied = order is not None
        self.applied_flatten_order = order
        self.applied_flatten_motor = motor


class TopographyFollowsTheFlatten(unittest.TestCase):
    """SingleFile.sync_topography: the same topography as a new computation
    with the flatten applied."""

    def setUp(self):
        rng = numpy.random.default_rng(3)
        parts = scan_parts(NX, NY, rng.integers(20, 80, 15))
        piezo = surface() + rng.normal(0, 2000, parts.max() + 1)[parts]
        self.contact = rng.normal(0, 50, (NX, NY))
        self.file = FakeFile(piezo, parts)
        self.recomputed = FakeFile(piezo, parts)

    def check(self, order, motor):
        self.file.set_flatten(order, motor)
        self.assertTrue(self.file.sync_topography())
        self.recomputed.set_flatten(order, motor)
        self.recomputed.compute_topography(self.contact)
        numpy.testing.assert_allclose(self.file.topography,
                                      self.recomputed.topography,
                                      atol=1e-6)
        self.assertEqual(self.file.topography_state(),
                         self.file.flatten_state())

    def test_flatten_after_the_elasticity(self):
        self.file.compute_topography(self.contact)
        for order, motor in ((0, False), (1, True), (2, True), (None, False)):
            with self.subTest(order=order, motor=motor):
                self.check(order, motor)

    def test_unchanged_flatten(self):
        self.file.set_flatten(1)
        self.file.compute_topography(self.contact)
        before = self.file.topography.copy()
        self.assertFalse(self.file.sync_topography())
        numpy.testing.assert_array_equal(self.file.topography, before)

    def test_unknown_flatten_is_the_current_one(self):
        # Topography of an older save: the flatten in place is assumed
        self.file.set_flatten(0)
        self.file.compute_topography(self.contact)
        self.file.topography_flatten = UNKNOWN_FLATTEN
        self.assertFalse(self.file.sync_topography())
        self.assertEqual(self.file.topography_flatten, (0, False, ()))


class ContactModels(unittest.TestCase):
    """contact_models.unit_force and bec_factor (docs/models.md, sections 3
    and 5)."""

    R = 50e-9
    NU = 0.5

    def test_paraboloid(self):
        delta = numpy.array([10e-9, 40e-9])
        expected = 4.0 / 3.0 * math.sqrt(self.R) * delta ** 1.5 / \
            (1 - self.NU ** 2)
        numpy.testing.assert_allclose(contact_models.unit_force(
            contact_models.PARABOLOID, self.R, 0, self.NU, delta), expected)

    def test_four_sided_pyramid(self):
        delta = numpy.array([100e-9])
        expected = math.tan(math.radians(35)) / math.sqrt(2) * delta ** 2 / \
            (1 - self.NU ** 2)
        numpy.testing.assert_allclose(contact_models.unit_force(
            contact_models.PYRAMID, self.R, 35, self.NU, delta), expected)

    def test_no_force_before_the_contact(self):
        force = contact_models.unit_force(contact_models.CONE, self.R, 20,
                                          self.NU, numpy.array([-1e-9, 0.0]))
        numpy.testing.assert_array_equal(force, 0)

    def test_sphere_tends_to_hertz(self):
        delta = numpy.array([0.5e-9, 1e-9])
        sphere = contact_models.unit_force(contact_models.SPHERE, self.R, 0,
                                           self.NU, delta)
        hertz = contact_models.unit_force(contact_models.PARABOLOID, self.R,
                                          0, self.NU, delta)
        numpy.testing.assert_allclose(sphere, hertz, rtol=0.02)

    def test_needle_and_nanowire_are_continuous(self):
        tan = math.tan(math.radians(20))
        for model, critical in ((contact_models.NEEDLE,
                                 math.pi * self.R / (2 * tan)),
                                (contact_models.NANOWIRE, self.R)):
            with self.subTest(model=model):
                force = contact_models.unit_force(
                    model, self.R, 20, self.NU,
                    critical * numpy.array([1 - 1e-6, 1 + 1e-6]))
                self.assertAlmostEqual(force[1] / force[0], 1.0, places=4)

    def test_bottom_effect_polynomial(self):
        # Paraboloid, chi = sqrt(R delta) / h = 0.5
        height = 1e-6
        delta = (0.5 * height) ** 2 / self.R
        x = 0.5
        expected = 1 + 1.133 * x + 1.497 * x ** 2 + 1.469 * x ** 3 + \
            0.755 * x ** 4
        factor = contact_models.bec_factor(numpy.array([delta]),
                                           contact_models.PARABOLOID,
                                           self.R, 0, height)
        self.assertAlmostEqual(float(factor[0]), expected, places=9)

    def test_sphere_limit(self):
        # Contact radius equal to the radius: about 14 R
        self.assertAlmostEqual(
            contact_models.sphere_max_indentation(1.0), 14.16, delta=0.01)

    def test_bottom_effect_without_height(self):
        for height in (None, 0.0, float("nan")):
            factor = contact_models.bec_factor(
                numpy.array([1e-8]), contact_models.CONE, self.R, 20, height)
            self.assertEqual(float(factor[0]), 1.0)

    def test_nanowire_correction_of_its_cap(self):
        # Below the critical indentation: the correction of the paraboloid
        delta = numpy.array([0.3 * self.R])
        height = 2e-6
        self.assertAlmostEqual(
            float(contact_models.bec_factor(
                delta, contact_models.NANOWIRE, self.R, 0, height)[0]),
            float(contact_models.bec_factor(
                delta, contact_models.PARABOLOID, self.R, 0, height)[0]),
            places=12)


class Adhesion(unittest.TestCase):
    """Jumps of contact, work and rupture force of a retraction curve
    (deflection [nm] vs distance [nm])."""

    PARAMS = {"joc_skip_start": 20, "joc_fit_length": 200,
              "joc_refit_option": 0, "joc_noise_multiplicator": 5,
              "joc_refit_times": 0}
    K = 0.05e-9   # N/nm

    def curve(self, dip):
        """Baseline, adhesion of 20 nm from 600 to 800 nm (dip), contact
        after 800 nm."""
        rng = numpy.random.default_rng(0)
        x = numpy.linspace(0, 1000, 1001)
        y = rng.normal(0, 0.05, x.size)
        if dip:
            part = (x > 600) & (x <= 800)
            y[part] -= 20 * (x[part] - 600) / 200
        contact = x > 800
        y[contact] += x[contact] - 800
        return [x, y]

    def compute(self, curve):
        joc = search_joc.get_JOC(curve, [0, len(curve[0])], self.PARAMS)
        if not search_joc.joc_found(joc[1], curve):
            return None
        return work.get_surface_and_force(curve[0], curve[1], joc[0],
                                          joc[1], joc[2], joc[3], self.K)

    def test_rupture_force(self):
        found = self.compute(self.curve(True))
        self.assertIsNotNone(found)
        work_value, force = found
        self.assertGreater(work_value, 0)
        # 20 nm of deflection x 0.05 N/m = 1 nN
        self.assertAlmostEqual(force / 1e-9, 1.0, delta=0.05)

    def test_no_jump_found_is_not_a_work_of_0(self):
        self.assertIsNone(self.compute(self.curve(False)))


class ForceSpectroscopy(unittest.TestCase):
    """dfs_tools.get_points: the events with a loading rate <= 0 (not
    fitted) are not used, with both methods."""

    def items(self):
        forces = numpy.array([100.0, 110.0, 120.0, 130.0, 10.0, 10.0, 10.0])
        rates = numpy.array([1e4, 2e4, 3e4, 4e4, 0.0, 0.0, 0.0])
        return [("file", forces, rates, "k", [300.0])]

    def test_medians_per_file(self):
        with mock.patch.object(dfs_tools, "get_items",
                               return_value=self.items()):
            points_r, points_f, used, negative, *_ = dfs_tools.get_points(
                "single", "medians")
        self.assertEqual(float(points_r[0]), 2.5e4)
        self.assertEqual(float(points_f[0]), 115.0)
        self.assertEqual((used, negative), (4, 3))

    def test_median_point_of_the_plot(self):
        _, forces, rates, _, _ = self.items()[0]
        r, f, _, _ = dfs_tools.median_point(forces, rates)
        self.assertEqual((float(r), float(f)), (2.5e4, 115.0))
        self.assertIsNone(dfs_tools.median_point(forces[4:], rates[4:]))


class CantileverOfTheBEC(unittest.TestCase):
    """bec.cantilever_changed: the B.E.C. corrects the elasticity with its
    spring constant and deflection sensitivity."""

    def file(self, k, used_k, sensitivity=10.0, used_sensitivity=10.0):
        return mock.Mock(spring_constant=k, used_spring_constant=used_k,
                         deflection_sensitivity=sensitivity,
                         used_deflection_sensitivity=used_sensitivity)

    def test_same_values(self):
        self.assertFalse(bec.cantilever_changed(self.file(5e-11, 5e-11)))

    def test_changed_values(self):
        self.assertTrue(bec.cantilever_changed(self.file(6e-11, 5e-11)))
        self.assertTrue(bec.cantilever_changed(
            self.file(5e-11, 5e-11, 12.0, 10.0)))

    def test_not_computed(self):
        self.assertFalse(bec.cantilever_changed(
            self.file(5e-11, None, 10.0, None)))


class CurvesOnMaps(unittest.TestCase):
    """Position on the sample of a single curve (plant_tools)."""

    def test_base_of_the_tip_scanner(self):
        # HybridStage: the base of the tip scanner is offset on the scanner
        # motor (JPK file of a Smart Mapping map and its single curves)
        tip_base = "tip-scanner-base.parameters.transform.translate"
        stage = "motor-stage-moved.parameters.transform.translate"
        scanner = "xy-scanner.tip-scanner.scanner-displacement."
        sample = "xy-scanner.sample-scanner.scanner-displacement."
        header = {tip_base + "x": "-9.7e-6", tip_base + "y": "124.8e-6",
                  stage + "x": "217.3e-6", stage + "y": "2344.6e-6",
                  scanner + "x": "43.6e-6", scanner + "y": "-2.0e-6",
                  sample + "x": "10.6e-6", sample + "y": "-5.5e-6"}
        frame = plant_tools.frame_from_header(header)
        x, y = plant_tools.sample_position(frame["tip"], frame)
        self.assertAlmostEqual(x, -194.0e-6, places=10)
        self.assertAlmostEqual(y, -2216.3e-6, places=10)


class PlantCells(unittest.TestCase):
    """plant_tools: apparent stiffness, geometry and shell models
    (docs/models.md, section 13)."""

    GEOMETRY = {"L_major": 30e-6, "L_minor": 12e-6, "k_major": 1 / 60e-6,
                "k_minor": 1 / 15e-6}
    THICKNESS = 0.5e-6
    NU = 0.5

    def geometry(self):
        geometry = dict(self.GEOMETRY)
        geometry["kM"] = (geometry["k_major"] + geometry["k_minor"]) / 2
        kappa_g = geometry["k_major"] * geometry["k_minor"]
        geometry["f"] = plant_tools.structural_factor(geometry["kM"],
                                                      kappa_g)
        return geometry

    def test_structural_factor(self):
        # 1 for a sphere, 3/4 for a cylinder
        self.assertAlmostEqual(plant_tools.structural_factor(2.0, 4.0), 1.0)
        self.assertAlmostEqual(plant_tools.structural_factor(2.0, 0.0), 0.75)

    def test_wall_strain(self):
        product = 0.4
        self.assertAlmostEqual(plant_tools.wall_strain(1.0, product),
                               2 * (math.asin(product) / product - 1))
        # Small L kappa: (L kappa)^2 / 3
        self.assertAlmostEqual(plant_tools.wall_strain(1.0, 1e-3) / 1e-6,
                               1 / 3, places=4)
        for product in (0.0, -0.1, 1.2):
            self.assertTrue(math.isnan(plant_tools.wall_strain(1.0,
                                                               product)))

    def test_yamasaki(self):
        geometry = self.geometry()
        k_as = 2.0
        modulus, pressure, tau = plant_tools.pressure_yamasaki(
            k_as, geometry, self.THICKNESS, self.NU)
        strain = plant_tools.wall_strain(geometry["L_major"],
                                         geometry["k_major"]) + \
            plant_tools.wall_strain(geometry["L_minor"], geometry["k_minor"])
        c = math.sqrt(3 * (1 - self.NU ** 2))
        argument = strain * c / (self.THICKNESS * geometry["kM"])
        self.assertAlmostEqual(tau, argument / 2)
        self.assertAlmostEqual(
            modulus, k_as * math.log(argument) /
            (math.pi * self.THICKNESS * strain))
        # P / E = t sum(epsilon) kM / f (eqs. 10 and 11)
        self.assertAlmostEqual(
            pressure / modulus,
            self.THICKNESS * strain * geometry["kM"] / geometry["f"])

    def test_yamasaki_without_solution(self):
        geometry = self.geometry()
        geometry["kM"] = -1e4
        self.assertTrue(all(math.isnan(value) for value in
                            plant_tools.pressure_yamasaki(
                                2.0, geometry, self.THICKNESS, self.NU)))

    def test_beauzamy_with_the_modulus_of_yamasaki(self):
        # Eq. 1 of Beauzamy with the modulus of Yamasaki gives the pressure
        # of Yamasaki (same shell equations, Lambert W on its branch -1)
        geometry = self.geometry()
        modulus, pressure, tau = plant_tools.pressure_yamasaki(
            2.0, geometry, self.THICKNESS, self.NU)
        pressure_b, tau_b = plant_tools.pressure_beauzamy(
            2.0, modulus, geometry, self.THICKNESS, self.NU)
        self.assertAlmostEqual(pressure_b / pressure, 1.0, places=9)
        self.assertAlmostEqual(tau_b / tau, 1.0, places=9)

    def test_stiffness_from_a_force_range(self):
        delta = numpy.linspace(0, 1e-6, 500)
        force = 0.8 * delta + 1e-9
        result = plant_tools.stiffness_force_range(delta, force)
        self.assertAlmostEqual(result["k_as"], 0.8, places=9)

    def test_stiffness_from_the_derivative(self):
        # Force whose derivative is k_as (1 - exp(-alpha (delta - beta)))
        k_as, alpha, beta = 0.5, 5e6, 0.2e-6
        delta = numpy.linspace(0, 2e-6, 2000)
        d = numpy.maximum(delta - beta, 0)
        force = k_as * (d - (1 - numpy.exp(-alpha * d)) / alpha)
        result = plant_tools.stiffness_derivative(delta, force)
        self.assertAlmostEqual(result["k_as"] / k_as, 1.0, delta=0.03)

    def test_derivative_from_before_the_contact(self):
        # Rise 60 nm before the point of contact given (as with a Hertz fit
        # of the first 300 nm), noise on the force: k_as, alpha and beta
        # (negative) found
        k_as, alpha, beta = 16.0, 5e6, -60e-9
        delta = numpy.linspace(-plant_tools.BEFORE_CONTACT, 4e-6, 4000)
        d = numpy.maximum(delta - beta, 0)
        force = k_as * (d - (1 - numpy.exp(-alpha * d)) / alpha) + \
            numpy.random.default_rng(0).normal(0, 5e-9, len(delta))
        result = plant_tools.stiffness_derivative(delta, force)
        self.assertAlmostEqual(result["k_as"] / k_as, 1.0, delta=0.01)
        self.assertAlmostEqual(result["beta"] * 1e9, beta * 1e9, delta=30)
        self.assertGreater(result["r2"], 0.98)
        # R^2 after beta only, not on the flat part without contact
        contact = result["delta"] > result["beta"]
        k, fit = result["k"][contact], result["fit"][contact]
        self.assertAlmostEqual(result["r2"], 1 - numpy.sum((k - fit) ** 2) /
                               numpy.sum((k - k.mean()) ** 2))

    def test_geometry_of_a_spherical_cap(self):
        # Cap of a sphere of radius 50 um, ROI of radius 15 um, pixels of
        # 1 um: curvatures 1 / R, half-lengths 15 um, f = 1
        radius, roi_radius, n = 50.0, 15.0, 60
        x, y = grids(n, n)
        r2 = (x + 0.5 - n / 2) ** 2 + (y + 0.5 - n / 2) ** 2
        heights = numpy.sqrt(numpy.maximum(radius ** 2 - r2, 0)) * 1000.0
        cell = FakeFile(heights)
        cell.scan_size_x = cell.scan_size_y = n * 1000.0
        pixels = numpy.argwhere(r2 <= roi_radius ** 2)
        geometry = plant_tools.cell_geometry(cell, pixels.tolist())
        centre = geometry["points"][0]
        for name in ("k_major", "k_minor"):
            self.assertAlmostEqual(centre[name] * radius, 1.0, delta=0.05)
        self.assertAlmostEqual(centre["f"], 1.0, delta=0.01)
        for name in ("L_major", "L_minor"):
            self.assertAlmostEqual(geometry[name], roi_radius, delta=0.75)

    def test_geometry_does_not_depend_on_the_roi(self):
        # Cells: caps of spheres of radius 40 um every 30 um (grooves at
        # 15 um from the centres), tilted sample, pixels of 1 um. ROIs of
        # radius 5 to 18 um around a cell: walls at 15 um, curvatures 1 / R
        radius, spacing, n = 40.0, 30.0, 90
        x, y = grids(n, n)
        px, py = x + 0.5, y + 0.5
        heights = numpy.full((n, n), -numpy.inf)
        for cx in numpy.arange(15.0, n, spacing):
            for cy in numpy.arange(15.0, n, spacing):
                r2 = (px - cx) ** 2 + (py - cy) ** 2
                heights = numpy.maximum(heights, numpy.sqrt(
                    numpy.maximum(radius ** 2 - r2, 0)))
        heights = (heights + 0.05 * px) * 1000.0
        cell = FakeFile(heights)
        cell.scan_size_x = cell.scan_size_y = n * 1000.0
        r2 = (px - 45) ** 2 + (py - 45) ** 2
        for roi_radius in (5.0, 10.0, 18.0):
            pixels = numpy.argwhere(r2 <= roi_radius ** 2)
            geometry = plant_tools.cell_geometry(cell, pixels.tolist())
            self.assertEqual(geometry["walls_found"], 4)
            for name in ("L_major", "L_minor"):
                self.assertAlmostEqual(geometry[name], 15.0, delta=0.5)
            centre = geometry["points"][0]
            self.assertAlmostEqual(centre["kM"] * radius, 1.0, delta=0.05)

    def test_walls_of_a_long_cell(self):
        # Cell of 120 x 24 um (pixels of 2 um) higher at one end: its slope
        # changes 20 um after the centre (no groove, but a minimum once the
        # tilt at the centre is removed), walls at 60 um. Also with a failed
        # curve on the major axis
        nx, ny = 70, 36
        x, y = grids(nx, ny)
        px, py = 2.0 * x + 1.0, 2.0 * y + 1.0
        along = numpy.interp(px, [0, 10, 60, 90, 115, 130, 140],
                             [2, 0, 7.5, 10.2, 13.5, 11, 12.5])
        across = (numpy.mod(py, 24.0) - 12.0) ** 2 / 30.0
        heights = (along - across) * 1000.0
        pixels = numpy.argwhere((px > 12) & (px < 128) &
                                (py > 26) & (py < 46))
        for missing in (False, True):
            if missing:
                heights[60, 17] = numpy.nan
                heights[36, 24] = numpy.nan
            cell = FakeFile(heights)
            cell.scan_size_x, cell.scan_size_y = nx * 2000.0, ny * 2000.0
            geometry = plant_tools.cell_geometry(cell, pixels.tolist())
            self.assertEqual(geometry["walls_found"], 4)
            self.assertAlmostEqual(geometry["L_major"], 60.0, delta=1.0)
            self.assertAlmostEqual(geometry["L_minor"], 12.0, delta=1.0)
            # The missing pixels do not remove the strains of the profiles
            self.assertTrue(numpy.isfinite(geometry["strains_profile"]).all())
            # Ends of the major axis first
            self.assertAlmostEqual(geometry["walls"][0][0], 130.0, delta=2.0)
            self.assertAlmostEqual(geometry["walls"][1][0], 10.0, delta=2.0)

    def test_map_of_a_curve(self):
        # Maps at the same place (before and after a plasmolysis): the last
        # one before the curve, else the closest one after it
        def file(hour, single=False):
            return types.SimpleNamespace(
                date="2026-05-22 %02d:00:00" % hour, is_single=single,
                microscope_name="A", frame={}, scan_size_x=1e4,
                scan_size_y=1e4, nbr_pixels_x=10, nbr_pixels_y=10,
                sample_position=[0.0, 0.0] if single else None,
                sample_grid=None if single else {
                    "xcenter": 0.0, "ycenter": 0.0, "ulength": 1e-5,
                    "vlength": 1e-5})
        maps = [file(10), file(12), file(14)]
        with mock.patch.object(plant_tools.shared, "exp",
                               types.SimpleNamespace(list=maps)):
            for hour, expected in ((9, 0), (11, 0), (12, 1), (13, 1),
                                   (15, 2)):
                found = plant_tools.map_of_curve(file(hour, True))
                self.assertEqual(found[0], expected)
            far = file(13, True)
            far.sample_position = [1.0, 0.0]
            self.assertIsNone(plant_tools.map_of_curve(far))

    def test_strains_of_spherical_cells(self):
        # Caps of spheres (R 40 um, walls at 15 um), pixels of 1 um: the
        # profile between the walls is the circular arc of Eq. 9, the two
        # strains agree (2 (asin(L/R) R/L - 1) = 0.050)
        radius, spacing, n = 40.0, 30.0, 120
        x, y = grids(n, n)
        px, py = x + 0.5, y + 0.5
        heights = numpy.full((n, n), -numpy.inf)
        for cx in numpy.arange(15.0, n, spacing):
            for cy in numpy.arange(15.0, n, spacing):
                heights = numpy.maximum(heights, numpy.sqrt(numpy.maximum(
                    radius ** 2 - (px - cx) ** 2 - (py - cy) ** 2, 0)))
        cell = FakeFile(heights * 1000.0)
        cell.scan_size_x = cell.scan_size_y = n * 1000.0
        pixels = numpy.argwhere((px - 75) ** 2 + (py - 75) ** 2 <= 100)
        geometry = plant_tools.cell_geometry(cell, pixels.tolist())
        # (the pixels round the bottoms of the grooves: profile -7 %)
        expected = 2 * (math.asin(15 / radius) * radius / 15 - 1)
        for strain in geometry["strains_profile"]:
            self.assertAlmostEqual(strain / expected, 1.0, delta=0.1)
        for strain in geometry["points"][0]["strains_arcs"]:
            self.assertAlmostEqual(strain / expected, 1.0, delta=0.1)

    def test_strain_given_to_yamasaki(self):
        # The strain given (e.g. from the height profile) replaces the one
        # of the circular arcs: E scales as log(A) / strain
        geometry = self.geometry()
        arcs = plant_tools.wall_strain(geometry["L_major"],
                                       geometry["k_major"]) + \
            plant_tools.wall_strain(geometry["L_minor"], geometry["k_minor"])
        default = plant_tools.pressure_yamasaki(
            2.0, geometry, self.THICKNESS, self.NU)
        same = plant_tools.pressure_yamasaki(
            2.0, dict(geometry, strain=arcs), self.THICKNESS, self.NU)
        numpy.testing.assert_allclose(same, default)
        half = plant_tools.pressure_yamasaki(
            2.0, dict(geometry, strain=arcs / 2), self.THICKNESS, self.NU)
        self.assertGreater(half[0], 1.5 * default[0])
        self.assertLess(half[1], default[1])

    def test_strain_method_of_the_file(self):
        # The values of a curve in a cell use the strain of the method of
        # the file (circular arcs or height profile)
        from src.compute_tools import plant
        geometry = {"L_major": 15.0, "L_minor": 10.0,
                    "strains_profile": [0.02, 0.05]}
        point = {"f": 0.9, "dome": True, "k_major": 0.02, "k_minor": 0.04,
                 "kM": 0.03, "strains_arcs": [0.03, 0.08]}
        cell = (plant.in_si(geometry, point), None, 0)
        data = type("D", (), {"plant_wall_thickness": 500.0,
                              "used_poisson_ratio": 0.5})()
        results = []
        for method, strain in ((0, 0.11), (1, 0.07)):
            data.plant_strain_method = method
            values = {"k_as": 2.0, "modulus_hertz": float("nan")}
            plant.cell_mechanics(data, values, cell)
            self.assertAlmostEqual(values["strain"], strain)
            results.append(values["modulus"])
        self.assertGreater(results[1], results[0])

    def test_walls_with_noise(self):
        # The same cells with a noise of 200 nm: the walls are not taken at
        # the noise (rise of the groove above 4 times the noise)
        radius, spacing, n = 40.0, 30.0, 120
        x, y = grids(n, n)
        px, py = x + 0.5, y + 0.5
        heights = numpy.full((n, n), -numpy.inf)
        for cx in numpy.arange(15.0, n, spacing):
            for cy in numpy.arange(15.0, n, spacing):
                heights = numpy.maximum(heights, numpy.sqrt(numpy.maximum(
                    radius ** 2 - (px - cx) ** 2 - (py - cy) ** 2, 0)))
        noise = numpy.random.default_rng(2).normal(0, 0.2, heights.shape)
        self.assertAlmostEqual(plant_tools.height_noise(noise), 0.2,
                               delta=0.02)
        cell = FakeFile((heights + noise) * 1000.0)
        cell.scan_size_x = cell.scan_size_y = n * 1000.0
        pixels = numpy.argwhere((px - 75) ** 2 + (py - 75) ** 2 <= 100)
        geometry = plant_tools.cell_geometry(cell, pixels.tolist())
        self.assertEqual(geometry["walls_found"], 4)
        for name in ("L_major", "L_minor"):
            self.assertAlmostEqual(geometry[name], 15.0, delta=1.0)


class NanosurfFiles(unittest.TestCase):
    """Nanosurf force maps (.nhf): conversion of the raw values and check
    of a small file written like the ones of Nanosurf Studio."""

    def write_map(self, path):
        import json
        import h5py
        sizes = numpy.array([3, 2, 2, 3], numpy.uint64)
        with h5py.File(path, "w") as h5file:
            grid = h5file.create_group("group_0000")
            grid.attrs["group_type"] = "spectroscopy"
            grid.attrs["rect_axis_size"] = numpy.array([2, 2], numpy.uint64)
            grid.attrs["rect_axis_range"] = numpy.array([1e-6, 1e-6])
            grid.attrs["created"] = "2026-01-15T14:34:32.461Z"
            for index, (name, segment_id) in enumerate(
                    (("Advance", "ramp_with_setpoint_advance"),
                     ("Retract", "ramp_with_fixed_length_retract"))):
                group = grid.create_group("subgroup_%04d" % index)
                group.attrs["segment_index"] = numpy.uint64(index)
                group.attrs["segment_id"] = segment_id
                group.attrs["segment_configuration"] = json.dumps(
                    {"id": segment_id, "property": {}})
                for number, signal in enumerate(("in_deflection",
                                                 "in_position_z")):
                    data = group.create_dataset(
                        "dataset_%04d" % (2 * number),
                        data=numpy.zeros(int(sizes.sum()), numpy.int32))
                    data.attrs["signal_id"] = signal
                    data.attrs["dataset_block_size_source"] = "block"
                    block = group.create_dataset(
                        "dataset_%04d" % (2 * number + 1), data=sizes)
                    block.attrs["dataset_block_size_id"] = "block"

    def test_calibration(self):
        # int32 range to the calibration range of the signal
        dataset = mock.Mock()
        dataset.attrs = {"signal_minmax": numpy.array([-2.0 ** 31,
                                                       2.0 ** 31]),
                         "signal_calibration_min": -5.0,
                         "signal_calibration_max": 5.0}
        values = nanosurf.calibrate(dataset, [-2 ** 31, 0, 2 ** 30])
        numpy.testing.assert_allclose(values, [-5.0, 0.0, 2.5])

    def test_check_file(self):
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "map.nhf")
            self.write_map(path)
            self.assertEqual(nanosurf.check_nanosurf(path), ("", 4))
            self.assertEqual(nanosurf.nanosurf_date(path),
                             "2026-01-15 14:34:32")


def same_value(a, b):
    """True if two settings are identical (types included, nan equal)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, numpy.ndarray):
        return a.dtype == b.dtype and a.shape == b.shape and \
            numpy.array_equal(a, b, equal_nan=a.dtype.kind in "fc")
    if isinstance(a, (float, numpy.floating)):
        return (math.isnan(a) and math.isnan(b)) or a == b
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same_value(a[k], b[k])
                                            for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(same_value(x, y)
                                        for x, y in zip(a, b))
    if hasattr(a, "__dict__") and type(a).__module__.endswith("experiment"):
        return same_value(a.__dict__, b.__dict__)
    return a == b


class ProjectFormat(unittest.TestCase):
    """Projects: settings as JSON and arrays in HDF5 (project_codec), and
    the restricted reading of the projects of format 5 (pickle_tools)."""

    def settings(self):
        roi = experiment.ROI(3)
        roi.values = [[1, 2], [3, 4]]
        roi.glass_coeffs = numpy.array([0.1, -0.2, 3.0])
        group = experiment.ResultGroup(2)
        group.color = (0.1, 0.2, 0.3)
        return {
            "none": None, "flag": True, "count": 3, "name": "é µm",
            "real": 1.5, "nan": float("nan"), "inf": float("-inf"),
            "f32": numpy.float32(2.5), "f64nan": numpy.float64("nan"),
            "i64": numpy.int64(7), "b": numpy.bool_(True),
            "list": [1, [2.0, None], "x"], "tuple": ((1, 5, 2, 8),),
            "set": {2, 1}, "int_keys": {1: "a", (2, 3): [4]},
            "map": numpy.arange(12, dtype=numpy.float32).reshape(3, 4),
            "mask": numpy.zeros((2, 2), bool),
            "empty": numpy.zeros((0,)), "scalar_array": numpy.array(4.0),
            "names": numpy.array(["a", "bc"]),
            "objects": [roi, group, experiment.ConditionGroup(1),
                        experiment.SampleGroup(0), experiment.Result(0, 1)],
        }

    def test_round_trip(self):
        import tempfile
        import tables
        settings = self.settings()
        files = [{"probe": "LS03 (air)", "frame": {"tip": [1e-6, None]}},
                 {}]
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "project.pyaf")
            with tables.open_file(path, "w") as h5file:
                h5file.create_group("/", "data")
                project_codec.write_project(h5file, "test", settings, files)
            self.assertTrue(project_codec.is_hdf5(path))
            with tables.open_file(path, "r") as h5file:
                info = project_codec.project_info(h5file)
                read, read_files = project_codec.read_project(h5file)
        self.assertEqual(info, {"format": project_codec.PROJECT_FORMAT,
                                "version": "test", "nbr_files": 2})
        for key in settings:
            self.assertTrue(same_value(settings[key], read[key]), key)
        self.assertTrue(same_value(files, read_files))

    def test_scene_json(self):
        # 3D scenes: one JSON text, arrays included, readable objects
        import json
        scene = {"format": 1, "camera_pos": (10.0, -5.0, 300.0),
                 "layers": [{"pos_z": numpy.float64("nan"),
                             "values": numpy.array([0.5, numpy.nan]),
                             "lut_min_color": (0, 0, 255)}]}
        text = project_codec.dumps(scene)
        self.assertIn("layers", json.loads(text))
        self.assertTrue(same_value(scene, project_codec.loads(text)))

    def test_standard_json(self):
        # No NaN in the text: standard JSON
        text = project_codec.to_json(project_codec.Encoder().encode(
            {"a": float("nan"), "b": numpy.float32("inf")}))
        self.assertNotIn(b"NaN", text)
        self.assertNotIn(b"Infinity", text)

    def test_unsupported_value(self):
        # Reported with its name, nothing silently dropped
        with self.assertRaises(project_codec.UnsupportedValue) as context:
            project_codec.Encoder().encode({"widget": object()}, "file 1")
        self.assertIn("file 1['widget']", str(context.exception))

    def test_unknown_class(self):
        decoder = project_codec.Decoder(lambda index: None)
        with self.assertRaises(ValueError):
            decoder.decode({"__object__": "Popen", "state": {"__dict__": []}})

    def test_restricted_pickle(self):
        import pickle
        # pyAF classes and numpy values of the projects are read
        value = {"group": experiment.ResultGroup(1),
                 "array": numpy.arange(3.0), "scalar": numpy.float32(1.0),
                 "set": {1, 2}}
        read = pickle_tools.loads_project(pickle.dumps(value))
        self.assertTrue(same_value(value, read))

        # Anything else is refused (here a call of os.system)
        class Attack:
            def __reduce__(self):
                return (os.system, ("echo hacked",))
        with self.assertRaises(pickle.UnpicklingError):
            pickle_tools.loads_project(pickle.dumps(Attack()))


class FileOrder(unittest.TestCase):
    """pre_check.sort_infos: order of the files of the loading window."""

    INFOS = [{"filename": "map10.jpk-force-map", "date": "2026-01-03 10:00:00"},
             {"filename": "project.pyaf", "date": ""},
             {"filename": "Map2.jpk-force-map", "date": "2026-01-01 10:00:00"},
             {"filename": "map1.jpk-force-map", "date": "2026-01-02 10:00:00"}]

    def names(self, infos):
        return [info["filename"].split(".")[0] for info in infos]

    def test_natural_order_of_the_names(self):
        self.assertEqual(self.names(sort_infos(self.INFOS, "name")),
                         ["map1", "Map2", "map10", "project"])
        self.assertEqual(self.names(sort_infos(self.INFOS, "name", True)),
                         ["project", "map10", "Map2", "map1"])

    def test_dates_and_files_without_date(self):
        self.assertEqual(self.names(sort_infos(self.INFOS, "date")),
                         ["Map2", "map1", "map10", "project"])
        # Without date: at the end in both orders
        self.assertEqual(self.names(sort_infos(self.INFOS, "date", True)),
                         ["map10", "map1", "Map2", "project"])


def domains_map(nx=64, ny=64, seed=0):
    """Supported lipid bilayer: round domains 1 nm higher and stiffer than
    the rest, noise on both maps; the topography, the elasticity [Pa] and
    the domains (boolean [x][y])."""
    rng = numpy.random.default_rng(seed)
    x, y = grids(nx, ny)
    domains = numpy.zeros((nx, ny), dtype=bool)
    for cx, cy, radius in ((16, 16, 9), (45, 20, 7), (30, 47, 11)):
        domains |= (x - cx) ** 2 + (y - cy) ** 2 < radius ** 2
    topo = numpy.where(domains, 1.0, 0.0) + rng.normal(0, 0.4, (nx, ny))
    stiffness = numpy.where(domains, 40e3, 20e3) * \
        rng.lognormal(0, 0.3, (nx, ny))
    return topo, stiffness, domains


class AutoRoi(unittest.TestCase):
    """Pixels sorted into the ROIs from a few marked pixels."""

    def test_classify_threshold_and_size(self):
        proba = numpy.zeros((6, 6, 2))
        proba[..., 0] = 0.9
        proba[..., 1] = 0.1
        # One pixel of the second ROI (too small), one uncertain
        proba[1, 1] = (0.2, 0.8)
        proba[4, 4] = (0.55, 0.45)
        proba[5, 5] = numpy.nan
        marks = numpy.full((6, 6), -1)
        marks[0, 0] = 1
        result = auto_roi.classify(proba, marks, 0.7, 2)
        self.assertEqual(result[1, 1], -1)
        self.assertEqual(result[4, 4], -1)
        self.assertEqual(result[5, 5], -2)
        # The marks stay in their ROI
        self.assertEqual(result[0, 0], 1)
        self.assertEqual(result[3, 3], 0)
        result = auto_roi.classify(proba, marks, 0.5, 1)
        self.assertEqual(result[1, 1], 1)
        self.assertEqual(result[4, 4], 0)

    def test_smoothed_ignores_nan(self):
        values = numpy.ones((20, 20))
        values[5:8, 5:8] = numpy.nan
        result = auto_roi.smoothed(values, 2.0)
        self.assertTrue(numpy.allclose(result, 1.0))

    def test_normalized(self):
        self.assertIsNone(auto_roi.normalized(numpy.full((4, 4), 3.0)))
        values = auto_roi.normalized([[1.0, 10.0], [100.0, numpy.nan]],
                                     log=True)
        self.assertAlmostEqual(values[0, 1], 0.0)
        self.assertTrue(numpy.isnan(values[1, 1]))

    @unittest.skipUnless(auto_roi.available(), "scikit-learn not installed")
    def test_domains_from_few_marks(self):
        topo, stiffness, domains = domains_map()
        # Curves without values (nan) in both maps
        topo[10:13, 40:43] = numpy.nan
        stiffness[10:13, 40:43] = numpy.nan
        feats = numpy.stack(
            auto_roi.channel_features(auto_roi.normalized(topo)) +
            auto_roi.channel_features(auto_roi.normalized(stiffness, True)),
            axis=-1)
        # A few strokes in a domain and outside
        marks = [{(i, 16) for i in range(12, 21)},
                 {(i, 60) for i in range(5, 60)} |
                 {(60, j) for j in range(5, 40)}]
        labels = auto_roi.marks_labels(domains.shape, marks)
        proba = auto_roi.probabilities(feats, labels)
        result = auto_roi.classify(proba, labels, 0.7, 5)
        # Away from the borders of the domains, nearly all right
        inner = ~(numpy.logical_xor(
            domains, auto_roi.ndimage.binary_erosion(domains, iterations=2)) |
            numpy.logical_xor(domains, auto_roi.ndimage.binary_dilation(
                domains, iterations=2)))
        sure = inner & (result >= 0)
        right = (result[sure] == 0) == domains[sure]
        self.assertGreater(right.mean(), 0.97)
        self.assertGreater(sure.sum(), 0.8 * inner.sum())
        # Region of the map: nan outside
        inside = numpy.ones(domains.shape, dtype=bool)
        inside[:, :4] = False
        proba = auto_roi.probabilities(feats, labels, inside)
        self.assertTrue(numpy.isnan(proba[:, :4]).all())
        self.assertEqual(auto_roi.classify(proba, labels, 0.7, 5)[0, 0], -2)

    def test_cells_of_a_tissue(self):
        """Plant tissue: 3 x 3 domed cells of different heights, grooves
        between them, noise; one stroke in a cell gives the whole cell."""
        rng = numpy.random.default_rng(1)
        x, y = grids(60, 60)
        centers = [(10 + 20 * a, 10 + 20 * b) for a in range(3)
                   for b in range(3)]
        nearest = numpy.argmin([(x - cx) ** 2 + (y - cy) ** 2
                                for cx, cy in centers], axis=0)
        height = numpy.zeros((60, 60))
        for index, (cx, cy) in enumerate(centers):
            dome = (3000 + 300 * index) * numpy.clip(
                1 - ((x - cx) ** 2 + (y - cy) ** 2) / 16.0 ** 2, 0, None)
            height = numpy.where(nearest == index, dome, height)
        height += rng.normal(0, 50, height.shape) + 2.0 * x
        height[5, 5] = numpy.nan
        dome_labels, number = auto_roi.domes(height, 0.05)
        self.assertEqual(number, 9)
        # A stroke in the central cell (index 4), and a click in a corner
        labels = auto_roi.marks_labels(
            height.shape, [{(i, 30) for i in range(27, 33)}, {(8, 50)}])
        result, shared = auto_roi.dome_classes(dome_labels, labels)
        self.assertEqual(shared, 0)
        central = nearest == 4
        self.assertGreater(numpy.mean(result[central] == 0), 0.9)
        # At most a pixel more along its edge (80 px): between domes of
        # different heights the groove is a step, within a pixel
        self.assertLess(numpy.count_nonzero(result[~central] == 0), 80)
        self.assertGreater(numpy.mean(result[nearest == 2] == 1), 0.9)
        # A cell marked in two ROIs: uncertain, the marks kept
        labels = auto_roi.marks_labels(height.shape, [{(30, 30)},
                                                      {(31, 31)}])
        result, shared = auto_roi.dome_classes(dome_labels, labels)
        self.assertEqual(shared, 1)
        self.assertEqual(result[30, 30], 0)
        self.assertEqual(result[28, 33], -1)

    def test_cells_of_a_tilted_tissue(self):
        """The same cells on a sample tilted more than the sides of the
        domes: the cells down the slope have no top in the heights, and the
        slope is most of the range of the heights."""
        x, y = grids(60, 60)
        centers = [(10 + 20 * a, 10 + 20 * b) for a in range(3)
                   for b in range(3)]
        nearest = numpy.argmin([(x - cx) ** 2 + (y - cy) ** 2
                                for cx, cy in centers], axis=0)
        height = numpy.zeros((60, 60))
        for index, (cx, cy) in enumerate(centers):
            dome = 3000 * numpy.clip(
                1 - ((x - cx) ** 2 + (y - cy) ** 2) / 16.0 ** 2, 0, None)
            height = numpy.where(nearest == index, dome, height)
        for organ in (0.0, -8.0):
            # Tilted, and on a curved organ (hypocotyl): the cells on its
            # sides have no top in the heights
            tilted = height + 400.0 * x + 150.0 * y + organ * (x - 30) ** 2
            dome_labels, number = auto_roi.domes(tilted, 0.1)
            self.assertEqual(number, 9)
            for index in range(9):
                cell = dome_labels[nearest == index]
                self.assertGreater(numpy.mean(
                    cell == numpy.bincount(cell).argmax()), 0.9)

    def test_spherical_cells(self):
        """Cells as caps of spheres: their convexity rises from the centre
        to a ring (several maxima of a few %), one dome per cell."""
        x, y = grids(120, 120)
        for radius in (30.0, 100.0):
            height = numpy.full((120, 120), -numpy.inf)
            for cx in numpy.arange(15.0, 120.0, 30.0):
                for cy in numpy.arange(15.0, 120.0, 30.0):
                    height = numpy.maximum(height, numpy.sqrt(numpy.maximum(
                        radius ** 2 - (x + 0.5 - cx) ** 2 -
                        (y + 0.5 - cy) ** 2, 0)))
            for fraction in (0.05, 0.2):
                self.assertEqual(auto_roi.domes(height * 1000.0, fraction,
                                                (), 2.0)[1], 16)

    def test_erased_substrate(self):
        """Cell on a flat substrate, a shallow groove between them: the
        substrate is not convex, it is not taken with the cell; erased from
        the ROI with one stroke, it stays out of it, the cell whole."""
        x, y = grids(50, 40)
        height = 300.0 + 2000.0 * numpy.clip(
            1 - ((x - 15) ** 2 + (y - 20) ** 2) / 12.0 ** 2, 0, None)
        height = numpy.where(numpy.abs(x - 30) < 1.5, 250.0, height)
        cell = (x - 15) ** 2 + (y - 20) ** 2 < 11.0 ** 2
        labels = auto_roi.marks_labels(height.shape,
                                       [{(i, 20) for i in range(12, 18)}])
        dome_labels, number = auto_roi.domes(height, 0.05)
        result = auto_roi.dome_classes(dome_labels, labels)[0]
        self.assertTrue((result[cell] == 0).all())
        self.assertTrue((result[x > 32] == -1).all())
        stroke = {(45, j) for j in range(10, 30)}
        dome_labels, number = auto_roi.domes(height, 0.05, [stroke])
        result = auto_roi.dome_classes(dome_labels, labels,
                                       banned={0: {number + 1}})[0]
        self.assertTrue((result[x > 32] == -1).all())
        self.assertTrue((result[cell] == 0).all())

    @unittest.skipUnless(auto_roi.available(), "scikit-learn not installed")
    def test_one_roi_marked(self):
        feats = numpy.zeros((8, 8, 3))
        labels = auto_roi.marks_labels((8, 8), [{(1, 1), (2, 2)}])
        with self.assertRaises(auto_roi.AutoRoiError):
            auto_roi.probabilities(feats, labels)


def synthetic_curves(kinds, seed=0, points=300):
    """Curves [curve][z, deflection][point] (approach, retraction) of each
    kind: "indentation" (contact, then indentation), "no contact" (flat),
    "spikes" (indentation with jumps), "unbinding" (indentation, then an
    adhesion peak on the retraction), "no unbinding" (no peak)."""
    rng = numpy.random.default_rng(seed)
    z = numpy.linspace(0, 1000, points)
    approach, retraction = [], []
    for kind in kinds:
        contact = rng.uniform(550, 750)
        push = numpy.clip(z - contact, 0, None)
        app = 0.002 * push ** 1.5 * rng.uniform(0.8, 1.2)
        if kind == "no contact":
            app = numpy.zeros(points)
        if kind == "spikes":
            for _ in range(3):
                start = rng.integers(20, points - 20)
                app[start:start + 3] += rng.uniform(5, 10)
        ret = app[::-1].copy()
        if kind == "unbinding":
            peak = rng.integers(points // 2, points - 30)
            ret[peak - 15:peak] -= numpy.linspace(0, rng.uniform(4, 8), 15)
        app = app + rng.normal(0, 0.2, points)
        ret = ret + rng.normal(0, 0.2, points)
        approach.append([z, app])
        retraction.append([z[::-1], ret])
    return numpy.array(approach), numpy.array(retraction)


class ViolinDensity(unittest.TestCase):
    """Background violin of the SuperPlots: the density of the violins of
    seaborn (Plots tab), same bandwidth and limits."""

    def test_same_as_seaborn(self):
        from seaborn._statistics import KDE
        from src.plots.results.single import violin_density, \
            robust_bandwidth
        values = numpy.random.default_rng(3).lognormal(1.0, 0.6, 300)
        for bw_adjust, cut, log in ((1.0, 2, False), (0.5, 0, False),
                                    (2.0, 2, True), (1.0, 0, True)):
            grid, density = violin_density(values, bw_adjust, cut, log)
            x = numpy.log10(values) if log else values
            kde = KDE(bw_method=robust_bandwidth, bw_adjust=bw_adjust,
                      cut=cut,
                      gridsize=100)
            expected, support = kde(x)
            if log:
                support = 10 ** support
            self.assertTrue(numpy.allclose(grid, support))
            self.assertTrue(numpy.allclose(density, expected))
        # Limited to the values
        grid, _ = violin_density(values, cut=0)
        self.assertAlmostEqual(grid[0], values.min())
        self.assertAlmostEqual(grid[-1], values.max())

    def test_robust_bandwidth(self):
        from scipy import stats
        from src.plots.results.single import robust_bandwidth
        rng = numpy.random.default_rng(5)
        values = rng.normal(5.0, 1.0, 5000)
        # Normal values: Scott's rule
        self.assertAlmostEqual(
            robust_bandwidth(stats.gaussian_kde(values)),
            len(values) ** -0.2, delta=0.05 * len(values) ** -0.2)
        # A few failed fits: the bandwidth of the normal values
        spoiled = numpy.r_[values, [1e7, 1e4]]
        kde = stats.gaussian_kde(spoiled, bw_method=robust_bandwidth)
        bandwidth = numpy.sqrt(kde.covariance.squeeze())
        self.assertLess(bandwidth, 0.3)
        scott = numpy.sqrt(stats.gaussian_kde(spoiled).covariance.squeeze())
        self.assertGreater(scott, 1e4)

    def test_y_range(self):
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib import pyplot
        from src.plots.results.single import far_range, mark_outside
        rng = numpy.random.default_rng(6)
        normal = rng.normal(5.0, 1.0, 2000)
        spoiled = numpy.r_[rng.normal(10.0, 2.0, 2000), [1e7, 1e4, -3e3]]
        # Without far values: automatic range of matplotlib
        self.assertIsNone(far_range([normal]))
        # With far values: range of the values, with their whiskers
        bottom, top = far_range([normal, spoiled])
        self.assertTrue(0 < bottom < 3 and 15 < top < 25)
        # Counts of the values outside (the far ones and the last values
        # of the tails)
        fig, ax = pyplot.subplots()
        mark_outside(ax, [normal, spoiled], bottom, top)
        texts = sorted(t.get_text() for t in ax.texts)
        self.assertEqual(texts, [
            "\u25b2 " + str(int(numpy.sum(spoiled > top))),
            "\u25bc " + str(int(numpy.sum(spoiled < bottom)))])
        self.assertGreaterEqual(numpy.sum(spoiled > top), 2)
        pyplot.close(fig)

    def test_too_few_values(self):
        from src.plots.results.single import violin_density
        self.assertIsNone(violin_density([2.0]))
        self.assertIsNone(violin_density([2.0, 2.0, 2.0]))
        self.assertIsNone(violin_density([-1.0, 0.0, 5.0], log_scale=True))


class CurveSorting(unittest.TestCase):
    """Bad curves learned from a few marked curves, whatever they are."""

    def sort(self, kinds, bad_kinds, marked):
        """Probability to be bad of the curves of kinds, the curves of
        marked (indexes) marked as bad if of bad_kinds."""
        approach, retraction = synthetic_curves(kinds)
        shape, numbers = curve_sorting.measures(approach, retraction)
        # As a map of one row
        all_features = curve_sorting.features(
            [(shape[None], numbers[None])])
        marks = [(0, 0, index, kinds[index] in bad_kinds)
                 for index in marked]
        return curve_sorting.bad_probability(all_features, marks)[0][0]

    @unittest.skipUnless(curve_sorting.available(),
                         "scikit-learn not installed")
    def test_indentation(self):
        kinds = ["indentation"] * 150 + ["no contact"] * 30 + \
            ["spikes"] * 30
        rng = numpy.random.default_rng(1)
        kinds = list(rng.permutation(kinds))
        # 10 marks of each kind
        marked = [index for kind in ("indentation", "no contact", "spikes")
                  for index in [i for i, k in enumerate(kinds)
                                if k == kind][:10]]
        proba = self.sort(kinds, ("no contact", "spikes"), marked)
        bad = numpy.array([kind != "indentation" for kind in kinds])
        self.assertGreater(numpy.mean((proba >= 0.5) == bad), 0.95)

    @unittest.skipUnless(curve_sorting.available(),
                         "scikit-learn not installed")
    def test_unbinding(self):
        """SMFS: here the good curves have an unbinding peak."""
        kinds = list(numpy.random.default_rng(2).permutation(
            ["unbinding"] * 80 + ["no unbinding"] * 120))
        # 5 marks of each kind
        marked = [index for index, kind in enumerate(kinds)
                  if kind == "unbinding"][:5] + \
            [index for index, kind in enumerate(kinds)
             if kind == "no unbinding"][:5]
        proba = self.sort(kinds, ("no unbinding",), marked)
        bad = numpy.array([kind == "no unbinding" for kind in kinds])
        self.assertGreater(numpy.mean((proba >= 0.5) == bad), 0.95)

    def test_missing_curve(self):
        approach, retraction = synthetic_curves(["indentation"] * 2)
        approach[1] = 0.0
        retraction[1] = 0.0
        shape, numbers = curve_sorting.measures(approach, retraction)
        self.assertTrue(numpy.isfinite(shape[0]).all())
        self.assertTrue(numpy.isnan(shape[1]).all())
        self.assertTrue(numpy.isnan(numbers[1]).all())

    def test_curves_without_points(self):
        """Files with curves of one point, or without retraction: missing
        curves, no error."""
        approach, retraction = synthetic_curves(["indentation"] * 3)
        for app, ret in ((approach, retraction[:, :, :1]),
                         (approach, retraction[:, :, :0]),
                         (approach[:, :, :1], retraction)):
            shape, numbers = curve_sorting.measures(app, ret)
            self.assertEqual(shape.shape, (3, 2 * curve_sorting.POINTS))
            self.assertEqual(numbers.shape, (3, 6))
            self.assertTrue(numpy.isnan(shape).all())

    def test_uncertain_curves(self):
        """Curves to check: probability between 0.25 and 0.75, not
        marked, not missing, the closest to 0.5 first, in all the files."""
        first = numpy.array([[0.1, 0.5], [0.3, numpy.nan]])
        second = numpy.array([[0.74, 0.9, 0.45]])
        self.assertEqual(
            curve_sorting.uncertain_curves([first, second]),
            [(0, 0, 1), (1, 0, 2), (0, 1, 0), (1, 0, 0)])
        self.assertEqual(
            curve_sorting.uncertain_curves([first, second],
                                           marked=[(0, 0, 1), (1, 0, 0)]),
            [(1, 0, 2), (0, 1, 0)])
        self.assertEqual(curve_sorting.uncertain_curves([]), [])

    def test_resampled(self):
        values = numpy.arange(64.0).reshape(1, 64)
        self.assertTrue(numpy.allclose(
            curve_sorting.resampled(values, 32)[0],
            numpy.arange(0.5, 64, 2)))
        # Fewer points than asked: interpolated
        self.assertEqual(curve_sorting.resampled(values[:, :10], 32).shape,
                         (1, 32))

    @unittest.skipUnless(curve_sorting.available(),
                         "scikit-learn not installed")
    def test_too_few_marks(self):
        approach, retraction = synthetic_curves(["indentation"] * 20)
        shape, numbers = curve_sorting.measures(approach, retraction)
        all_features = curve_sorting.features([(shape[None],
                                                numbers[None])])
        with self.assertRaises(curve_sorting.CurveSortingError):
            curve_sorting.bad_probability(all_features,
                                          [(0, 0, 0, True), (0, 0, 1, False)])


def tilted_curve(contact, rng, slope=0.004, offset=3.0, noise=0.08,
                 points=1000, events=False):
    """Approach (far from the surface first) of 2 um with a tilt, contact at
    the height contact [nm] (Hertz-like indentation after it); with
    events: two unbinding-like dips before the contact (retraction)."""
    z = numpy.linspace(0, 2000.0, points)
    d = slope * z + offset + rng.normal(0, noise, points)
    d += 2e-4 * numpy.clip(z - contact, 0, None) ** 1.5
    if events:
        for position in (0.6 * contact, 0.85 * contact):
            dip = (z > position - 60) & (z < position)
            d[dip] -= numpy.linspace(0, 1.5, dip.sum())
    return z, d


class AutoTilt(unittest.TestCase):
    """Baseline of each curve found without limits, slope of the file from
    all the baselines (tools/tilt_tools)."""

    def file_slope(self, contacts, **options):
        rng = numpy.random.default_rng(2)
        baselines, ends = [], []
        for contact in contacts:
            z, d = tilted_curve(contact, rng, **options)
            slope, _, first, end, _ = tilt_tools.baseline(z, d)
            baselines.append((slope, end - first, z[end - 1] - z[first]))
            ends.append(z[end - 1] / contact)
        return tilt_tools.file_slope(baselines), numpy.array(ends)

    def test_varying_baselines(self):
        # Contact from 3 % to 90 % of the curve (cells of different
        # heights): the baseline ends at the contact, the slope is found
        contacts = numpy.random.default_rng(3).uniform(60, 1800, 150)
        (slope, _, _), ends = self.file_slope(contacts)
        self.assertAlmostEqual(slope, 0.004, delta=0.0001)
        self.assertGreater(numpy.median(ends), 0.9)
        self.assertLess(numpy.median(ends), 1.1)

    def test_events(self):
        # Retraction with unbinding events: the baseline stops before them
        contacts = numpy.random.default_rng(4).uniform(800, 1800, 50)
        (slope, _, _), ends = self.file_slope(contacts, events=True)
        self.assertAlmostEqual(slope, 0.004, delta=0.0001)
        self.assertLess(ends.max(), 0.6)

    def test_turnaround(self):
        # Noise of the turnaround of the piezo at the start of the curves
        # (old instruments), with a small tilt (0.2 nm over the curve, as in
        # hela.003.spm): the baseline is not cut by it
        rng = numpy.random.default_rng(6)
        baselines = []
        for contact in rng.uniform(1200, 1700, 30):
            z, d = tilted_curve(contact, rng, slope=0.0001)
            d[:60] += 0.6 * numpy.exp(-numpy.arange(60) / 15.0)
            slope, _, first, end, _ = tilt_tools.baseline(z, d)
            baselines.append((slope, end - first, z[end - 1] - z[first]))
            self.assertGreater(z[end - 1], 0.8 * contact)
        slope, short, _ = tilt_tools.file_slope(baselines)
        self.assertAlmostEqual(slope, 0.0001, delta=0.00005)
        self.assertEqual(short, [])

    def test_turnaround_strong_tilt(self):
        # With a strong tilt, a baseline found after the turnaround is not
        # flat: the first one is kept (not a part of the contact)
        rng = numpy.random.default_rng(7)
        z, d = tilted_curve(300.0, rng)
        _, _, first, end, _ = tilt_tools.baseline(z, d)
        self.assertEqual(first, 0)
        self.assertLess(z[end - 1], 1.2 * 300.0)

    def test_correction(self):
        # Slope of the file, offset of each curve: the baseline at 0
        rng = numpy.random.default_rng(5)
        z, d = tilted_curve(700.0, rng)
        retraction = [z, d - 1.0]
        approach, corrected_retraction, info = math_tools.correct_tilt(
            [z, d], retraction, 0, 0, "trace", [0], [0], slope=0.004)
        self.assertTrue(info["is_corrected"])
        base = z < 650
        self.assertLess(abs(numpy.median(approach[1][base])), 0.02)
        self.assertLess(numpy.abs(approach[1][base]).max(), 0.5)
        # Same line removed from the retraction
        self.assertAlmostEqual(
            numpy.median(corrected_retraction[1][base]), -1.0, delta=0.02)
        # Fitted on the retraction
        corrected_approach, retraction, _ = math_tools.correct_tilt(
            [z, d + 1.0], [z, d], 0, 0, "retrace", [0], [0], slope=0.004)
        self.assertLess(abs(numpy.median(retraction[1][base])), 0.02)
        self.assertAlmostEqual(
            numpy.median(corrected_approach[1][base]), 1.0, delta=0.02)

    def test_outliers(self):
        # A few curves with another slope are reported, not followed
        baselines = [(0.004 + 0.0001 * (k % 3), 500, 1000.0)
                     for k in range(40)]
        baselines += [(0.05, 500, 1000.0), (0.004, 10, 20.0)]
        slope, short, far = tilt_tools.file_slope(baselines)
        self.assertAlmostEqual(slope, 0.004, delta=0.0003)
        self.assertEqual(far, [40])
        self.assertEqual(short, [41])

    def test_no_baseline(self):
        self.assertIsNone(tilt_tools.baseline([0, 1, 2], [0, 1, 2]))
        self.assertEqual(tilt_tools.file_slope([]), (None, [], []))


class Statistics(unittest.TestCase):
    """Mean, median and standard deviation of the tables of the plots."""

    def test_curves_without_value(self):
        # Curves without value (nan, e.g. a fit which failed) are not
        # counted, as in the violins
        values = numpy.r_[numpy.arange(1.0, 6.0), [numpy.nan] * 3]
        mean, median, std = summary(values)
        self.assertEqual((mean, median), (3.0, 3.0))
        self.assertAlmostEqual(std, numpy.std(numpy.arange(1.0, 6.0)))
        self.assertTrue(all(numpy.isnan(summary([numpy.nan]))))


class MedianVsTime(unittest.TestCase):
    """x axis of the median vs time window."""

    def test_x_modes(self):
        import datetime
        from src.plots.results.median_time import x_values, start_time
        t0 = datetime.datetime(2020, 10, 22, 11, 0, 0)
        points = [{"file": 1, "time": t0},
                  {"file": 2, "time": None},
                  {"file": 3, "time": t0 + datetime.timedelta(minutes=30)}]
        # File #: all the files, with or without start time
        x, label, kept = x_values(points, "File #")
        self.assertEqual((x, label, len(kept)), ([1, 2, 3], "File #", 3))
        # Elapsed: in minutes, without the files without start time
        x, label, kept = x_values(points, "Elapsed time")
        self.assertEqual(x, [0, 30])
        self.assertTrue(label.endswith("[min]"))
        self.assertEqual([p["file"] for p in kept], [1, 3])
        # In hours above 2 h
        points[2]["time"] = t0 + datetime.timedelta(hours=5)
        x, label, _ = x_values(points, "Elapsed time")
        self.assertEqual((x, label[-3:]), ([0, 5], "[h]"))
        # Dates of the headers (JPK, Nanoscope with microseconds)
        self.assertEqual(start_time(type("D", (), {
            "date": "2020-10-22 11:11:21"})), datetime.datetime(
                2020, 10, 22, 11, 11, 21))
        self.assertIsNotNone(start_time(type("D", (), {
            "date": "2020-10-22 11:11:21.500000"})))
        self.assertIsNone(start_time(type("D", (), {"date": None})))


class LimitedList(unittest.TestCase):
    """Lists of the messages: at most MAX_LISTED items, the whole list in
    "Show Details..." (the boxes were taller than the screen)."""

    def test_limit(self):
        from src.tools.gui_tools import limited_list, MAX_LISTED
        # All shown (also one more than the limit: same room as "... and 1")
        for nbr in (0, MAX_LISTED, MAX_LISTED + 1):
            items = ["f%d" % i for i in range(nbr)]
            self.assertEqual(limited_list(items, "file"), (items, None))
        items = ["<b>f%d</b>" % i for i in range(50)]
        shown, more = limited_list(iter(items), "file")
        self.assertEqual(shown[:-1], items[:MAX_LISTED])
        self.assertEqual(shown[-1], "... and 40 other files")
        self.assertEqual(more.splitlines(), ["f%d" % i for i in range(50)])



def event_curve(kinds, rng, tilt=2e-4, noise=0.004, smooth=1, points=1500,
                force=0.05):
    """Retraction force curve (nN, from the far end to the surface as in
    pyAF, 1 nm per point) with a tilt and events at 300, 600, 900...
    points: "tether" (plateau of force before the rupture) or "bond" (force
    rising over 60 points before it, 0.8 pN/nm). Gaussian noise smoothed over smooth points
    (correlated noise). Returns the curve and the positions of the events
    (start, middle, stop)."""
    x = numpy.linspace(-1500.0, 0.0, points)
    y = tilt * x
    positions = []
    for k, kind in enumerate(kinds):
        middle = 300 + 300 * k
        if kind == "tether":
            y[middle:] -= force
        else:
            ramp = numpy.clip(1 - (numpy.arange(points) - middle) / 60.0,
                              0, 1)
            ramp[:middle] = 0
            y -= force * ramp
        positions.append([middle - 1, middle, middle + 1])
    white = rng.normal(0, noise, points + smooth)
    y += numpy.convolve(white, numpy.ones(smooth) / numpy.sqrt(smooth),
                        "valid")[:points]
    return [x, y], positions


class EventClasses(unittest.TestCase):
    """Bonds and tethers from the slopes on both sides of the events
    (tools.events_tools.event_classes, tools.event_filter_tools)."""

    def classes(self, kinds, **options):
        from src.tools import events_tools
        rng = numpy.random.default_rng(options.pop("seed", 0))
        curve, positions = event_curve(kinds, rng, **options)
        return events_tools.event_classes(curve, positions, 50)

    def test_tether_and_bond(self):
        from src.tools.event_filter_tools import BOND, TETHER
        for seed in range(20):
            self.assertEqual(self.classes(["tether"], seed=seed), [TETHER])
            self.assertEqual(self.classes(["bond"], seed=seed), [BOND])

    def test_tilt_and_correlated_noise(self):
        # Strong tilt of the baseline (2 pN/nm over the curve) and noise
        # correlated over 5 points: the tethers are still tethers
        from src.tools.event_filter_tools import BOND, TETHER
        tethers = [self.classes(["tether"], seed=seed, tilt=2e-3, smooth=5)
                   for seed in range(40)]
        self.assertGreaterEqual(tethers.count([TETHER]), 30)
        self.assertEqual(tethers.count([BOND]), 0)
        bonds = [self.classes(["bond"], seed=seed, tilt=2e-3, smooth=5)
                 for seed in range(40)]
        self.assertGreaterEqual(bonds.count([BOND]), 38)
        self.assertEqual(bonds.count([TETHER]), 0)

    def test_noisy_bond(self):
        # Soft bond in a strong correlated noise: not a tether (bond or
        # undetermined)
        from src.tools.event_filter_tools import TETHER
        classes = [self.classes(["bond"], seed=seed, noise=0.01, smooth=5)
                   for seed in range(100)]
        self.assertLessEqual(classes.count([TETHER]), 2)

    def test_staircase(self):
        # Three tethers, then a bond nearer to the surface
        from src.tools.event_filter_tools import BOND, TETHER
        self.assertEqual(
            self.classes(["tether", "tether", "tether", "bond"], seed=3),
            [TETHER, TETHER, TETHER, BOND])

    def test_inside_loading(self):
        # Partial rupture in the middle of a loading (same slope on both
        # sides, steeper than the baseline): a bond
        from src.tools import events_tools
        from src.tools.event_filter_tools import BOND, TETHER
        rng = numpy.random.default_rng(5)
        x = numpy.linspace(-1500.0, 0.0, 1500)
        y = 2e-4 * x + rng.normal(0, 0.004, 1500)
        ramp = numpy.clip(1 - (numpy.arange(1500) - 300) / 300.0, 0, 1)
        ramp[:300] = 0
        y -= 0.15 * ramp
        y[300:450] += 0.05
        positions = [[299, 300, 301], [449, 450, 451]]
        self.assertEqual(events_tools.event_classes([x, y], positions, 50),
                         [BOND, BOND])
        # Same with a plateau (tethers): tethers
        y = 2e-4 * x + rng.normal(0, 0.004, 1500)
        y[300:] -= 0.05
        y[450:] -= 0.05
        self.assertEqual(events_tools.event_classes([x, y], positions, 50),
                         [TETHER, TETHER])

    def test_class_filter(self):
        from src.tools import event_filter_tools as tools
        classes = [tools.TETHER, tools.TETHER, tools.BOND]

        def kept(class_filter):
            return [k for k, c in enumerate(classes) if tools.keep_event(
                100, 0, 0, 0, False, 0, 0, class_filter, c, k)]
        self.assertEqual(kept(tools.ALL), [0, 1, 2])
        self.assertEqual(kept(tools.BONDS), [2])
        # Only the last event of the curve (index 0)
        self.assertEqual(kept(tools.TETHERS), [0])
        classes[0] = tools.BOND
        self.assertEqual(kept(tools.TETHERS), [])
        # With the other filters
        self.assertFalse(tools.keep_event(
            100, 0, 50, 150, False, 0, 0, tools.TETHERS, tools.TETHER, 0))

    def test_too_short(self):
        from src.tools import events_tools
        from src.tools.event_filter_tools import UNDETERMINED
        # Event 6 points from the end of the curve: 2 points on the right
        x = numpy.arange(100.0)
        y = numpy.where(x < 94, 0.0, -1.0)
        self.assertEqual(
            events_tools.event_classes([x, y], [[93, 94, 95]], 50),
            [UNDETERMINED])


class TetherFits(unittest.TestCase):
    """Force of the tethers vs retraction speed (dfs_tools): Hochmuth and
    Brochard-Wyart, tension and radius from the bending rigidity."""

    def fit(self, speeds, forces, model, kappa=None):
        from src.tools import dfs_tools
        speeds = numpy.asarray(speeds, float)
        forces = numpy.asarray(forces, float)
        points = (speeds, forces, numpy.column_stack([forces, forces]),
                  numpy.full(len(speeds), 10), 0)
        with mock.patch.object(dfs_tools, "tether_points",
                               return_value=points):
            return dfs_tools.new_tether_fit("single", model, kappa)

    def test_hochmuth(self):
        speeds = numpy.array([0.5, 1.0, 2.0, 5.0, 10.0])
        forces = 25.0 + 2 * numpy.pi * 1.5 * speeds
        fit = self.fit(speeds, forces, "hochmuth", kappa=2e-19)
        self.assertAlmostEqual(fit["f0"], 25.0, places=6)
        self.assertAlmostEqual(fit["eta"], 1.5, places=6)
        # sigma = f0^2 / (8 pi^2 kappa), R = 2 pi kappa / f0
        self.assertAlmostEqual(fit["sigma"],
                               (25e-12) ** 2 / (8 * numpy.pi ** 2 * 2e-19))
        self.assertAlmostEqual(fit["radius"],
                               2 * numpy.pi * 2e-19 / 25e-12)
        self.assertAlmostEqual(fit["r2"], 1.0)

    def test_brochard_wyart(self):
        from src.tools import dfs_tools
        speeds = numpy.array([0.2, 1.0, 3.0, 10.0, 30.0])
        forces = dfs_tools.brochard_force(speeds, 20.0, 4000.0)
        self.assertTrue(numpy.allclose(
            forces ** 3 - 400 * forces, 4000.0 * speeds))
        fit = self.fit(speeds, forces, "brochard")
        self.assertAlmostEqual(fit["f0"], 20.0, places=3)
        self.assertAlmostEqual(fit["a"] / 4000.0, 1.0, places=3)
        self.assertNotIn("sigma", fit)

    def test_not_enough_points(self):
        self.assertIsInstance(self.fit([1.0], [30.0], "hochmuth"), str)
        self.assertIsInstance(
            self.fit([1.0, 2.0], [30.0, 35.0], "brochard"), str)
        # Same speed: no fit
        self.assertIsInstance(
            self.fit([1.0, 1.0, 1.0], [30.0, 31.0, 29.0], "hochmuth"), str)


class FileFormat(unittest.TestCase):
    """docs/file_format.md describes the datasets of the projects."""

    def test_datasets_are_documented(self):
        with open(os.path.join(ROOT, "src", "tools", "temp_file.py"),
                  encoding="utf-8") as source:
            names = set(re.findall(
                r'create_(?:carray|vlarray)\(\s*st(?: \+ "/\w+")?,\s*"(\w+)"',
                source.read()))
        self.assertIn("pocs_real", names)
        self.assertIn("modulation", names)
        with open(os.path.join(ROOT, "docs", "file_format.md"),
                  encoding="utf-8") as page:
            text = page.read()
        missing = [name for name in sorted(names)
                   if not re.search(r"[`/]" + name + "`", text)]
        self.assertEqual(missing, [])


if __name__ == "__main__":
    unittest.main()
