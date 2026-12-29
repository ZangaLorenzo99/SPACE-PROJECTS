# Earth orbit simulator

Propagate an Earth orbit, trace its path over a rotating Earth and estimate when a ground station can see the spacecraft. The simulator integrates the Cartesian equations of motion in Python and checks the trajectory against orbital invariants.

[Quick start](#quick-start) · [Physics](orbits/model.py) · [Verification](docs/verification.md) · [Tests](tests)

![Three nominal periods of an inclined orbit and two elevation peaks above the station mask](docs/example.png)

**What changes between passes?** In this example the satellite moves between 500 and 1,800 km altitude at an inclination of 57°. Earth rotates beneath the orbit. From an illustrative station in Milan, the first visible pass barely clears the 10° mask at **11.9°**. The second reaches **74.6°**. The orange triangle marks the station.

## Quick start

Use Python 3.10 or later. From the repository root, create a virtual environment and activate it.

```bash
python -m venv .venv
source .venv/bin/activate
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`. Then install the dependencies and run the [original 500 km case](docs/reference.json).

```bash
python -m pip install -r requirements.txt
python -m orbits
```

To reproduce the figure and the [sample report](docs/example.json), run

```bash
python -m orbits --apogee 1800 --inclination 57 --raan 20 --argument 60 --orbits 3 --j2 --out output/milan
```

Add `--show` to rotate the 3D view in an interactive Matplotlib window. The [original launcher](orbital_simulator) accepts the same options. Use `python -m orbits --help` for the full list.

| Input | Meaning | Default |
| --- | --- | --- |
| `--perigee`, `--apogee` | Initial apsidal altitudes above a sphere, km | 500, same as perigee |
| `--inclination`, `--raan` | Inclination and right ascension of the ascending node, degrees | 0, 0 |
| `--argument`, `--anomaly` | Argument of perigee and initial true anomaly, degrees | 0, 0 |
| `--orbits`, `--samples` | Nominal Kepler periods and output intervals per period | 1, 1000 |
| `--station`, `--mask` | Geocentric latitude and east longitude, minimum elevation in degrees | 45.46 9.19, 10 |
| `--j2` | Include the leading effect of Earth's oblateness | Off |

## Outputs

Each run replaces three files under `output/`. Choose a different `--out` directory to keep multiple runs.

- **orbit.png** shows the inertial trajectory, ground track, altitude and station elevation.
- **states.csv** contains time in seconds, inertial position and velocity in km and km/s, altitude, ground coordinates, elevation and visibility.
- **report.json** records initial elements, sampling, visible intervals and numerical drift. The two-body case also reports the final distance from the initial position.

The default equatorial orbit never rises above the Milan horizon. An empty pass list is expected. Time starts with the Greenwich meridian aligned to the inertial x-axis. All passes are synthetic. The model omits atmospheric drag, terrain, refraction, third bodies and real Earth orientation data.

## Verification

```bash
python -m unittest discover -s tests -v
```

The original 500 km orbit has a speed of **7.61656 km/s** and a period of **94.46907 minutes**. The tests compare the entire sampled orbit with the analytical circle. With J₂ enabled the orbital plane can precess, so the checks use the axial component of angular momentum and the corrected energy. See [verification criteria and limits](docs/verification.md).
