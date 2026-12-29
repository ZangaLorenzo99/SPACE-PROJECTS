"""Verification against closed-form orbits and independent geometric limits."""
import unittest

import numpy as np

from orbits.model import (
    MU, RADIUS, SPIN, Orbit, acceleration, diagnostics, ground, propagate,
)


class OrbitTests(unittest.TestCase):
    def test_original_case(self):
        orbit = Orbit()
        self.assertAlmostEqual(orbit.period / 60, 94.46907282, places=7)
        self.assertAlmostEqual(orbit.state()[4], 7.616560806, places=8)
        t, states = propagate(orbit)
        phase = 2 * np.pi * t / orbit.period
        reference = 6871 * np.column_stack((np.cos(phase), np.sin(phase), 0*t))
        self.assertLess(np.linalg.norm(states[:, :3] - reference, axis=1).max(), 1e-5)

    def test_ellipse(self):
        orbit = Orbit(500, 1800, 57, 20, 60)
        _, states = propagate(orbit, 3, 200)
        self.assertAlmostEqual(np.linalg.norm(states[100, :3]), RADIUS + 1800, places=5)
        self.assertLess(np.linalg.norm(states[-1, :3] - states[0, :3]), 1e-5)
        self.assertLess(max(diagnostics(states).values()), 1e-9)

    def test_inclined_node(self):
        state = Orbit(inclination=90, raan=90).state()
        np.testing.assert_allclose(state, [0, 6871, 0, 0, 0, np.sqrt(MU/6871)], atol=1e-10)

    def test_round_trip(self):
        for i in [0, 35, 90, 150, 180]:
            for apo in [500, 1800]:
                with self.subTest(i=i, apo=apo):
                    state = Orbit(500, apo, i, 75, 35, 282).state()
                    np.testing.assert_allclose(Orbit.from_state(state).state(), state,
                                               atol=1e-8, rtol=0)

    def test_j2_equator_and_pole(self):
        for position, sign in [([7000., 0, 0], 1), ([0, 0, 7000.], -1)]:
            r = np.array(position)
            diff = np.linalg.norm(acceleration(r, True)) - np.linalg.norm(acceleration(r))
            self.assertGreater(sign * diff, 0)

    def test_j2_invariants_and_node(self):
        orbit = Orbit(500, 1800, 57, 20, 60)
        _, states = propagate(orbit, 3, j2=True)
        self.assertLess(max(diagnostics(states, True).values()), 1e-9)
        final = Orbit.from_state(states[-1])
        self.assertTrue(19 < final.raan < 20)

    def test_ground_geometry(self):
        t = np.array([0, np.pi/(2*SPIN), np.pi/SPIN])
        xyz = np.tile([6871, 0, 0], (3, 1))
        lat, lon, el = ground(t, xyz, 0, 0)
        np.testing.assert_allclose(lat, 0)
        self.assertAlmostEqual(lon[1], -90)
        np.testing.assert_allclose(el[[0, 2]], [90, -90])

    def test_invalid_inputs(self):
        for kwargs in (dict(perigee=-10), dict(apogee=100),
                       dict(inclination=181), dict(raan=np.nan)):
            with self.assertRaises(ValueError):
                Orbit(**kwargs)
        for state in ([6871, 0, 0, 0, 12, 0], [1, 2, 3, 0, 0, 0]):
            with self.assertRaises(ValueError):
                Orbit.from_state(state)
        with self.assertRaises(ValueError):
            propagate(Orbit(), 0)
