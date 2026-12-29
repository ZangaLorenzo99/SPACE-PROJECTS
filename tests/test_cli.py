"""Exercise both entry points without a display server."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from PIL import Image


class CommandTests(unittest.TestCase):
    def test_products(self):
        for args in (["orbital_simulator"], ["-m", "orbits", "--j2",
                     "--apogee", "1800", "--inclination", "57", "--raan", "20",
                     "--argument", "60", "--orbits", "3"]):
            with self.subTest(args=args), tempfile.TemporaryDirectory() as folder:
                subprocess.run([sys.executable, *args, "--out", folder], check=True,
                               stdout=subprocess.PIPE, env=dict(os.environ, MPLBACKEND="Agg"))
                directory = Path(folder)
                report = json.loads((directory / "report.json").read_text())
                data = np.genfromtxt(directory / "states.csv", names=True, delimiter=",")
                self.assertEqual(len(data), 3001 if report["j2"] else 1001)
                np.testing.assert_array_equal(data["visible"], data["elevation_deg"] >= 10)
                self.assertEqual(len(report["sampled_passes"]), 2 if report["j2"] else 0)
                self.assertEqual("closure_km" in report, not report["j2"])
                with Image.open(directory / "orbit.png") as image:
                    image.verify()
