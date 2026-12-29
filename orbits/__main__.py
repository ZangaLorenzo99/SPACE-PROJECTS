"""Run from the repository root with python -m orbits."""
import argparse
import json
from pathlib import Path

import numpy as np

from .model import Orbit, RADIUS, diagnostics, ground, propagate
from .plot import dashboard


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--perigee", type=float, default=500, help="Altitude in km")
    parser.add_argument("--apogee", type=float, help="Altitude in km, defaults to perigee")
    for angle in ("inclination", "raan", "argument", "anomaly"):
        parser.add_argument("--" + angle, type=float, default=0, help="Degrees")
    parser.add_argument("--orbits", type=int, default=1)
    parser.add_argument("--samples", type=int, default=1000, help="Intervals per orbit")
    parser.add_argument("--j2", action="store_true")
    parser.add_argument("--station", nargs=2, type=float, metavar=("LAT", "LON"),
                        default=[45.46, 9.19], help="Geocentric degrees, east positive")
    parser.add_argument("--mask", type=float, default=10, help="Minimum elevation in degrees")
    parser.add_argument("--out", type=Path, default=Path("output"))
    parser.add_argument("--show", action="store_true", help="Open the interactive figure")
    args = parser.parse_args()
    try:
        if not 0 <= args.mask <= 90:
            raise ValueError("Elevation mask must be in [0, 90]")
        orbit = Orbit(args.perigee, args.perigee if args.apogee is None else args.apogee,
                      args.inclination, args.raan, args.argument, args.anomaly)
        t, states = propagate(orbit, args.orbits, args.samples, args.j2)
        lat, lon, el = ground(t, states[:, :3], *args.station)
    except ValueError as exc:
        parser.error(str(exc))

    alt = np.linalg.norm(states[:, :3], axis=1) - RADIUS
    visible = el >= args.mask
    edges = np.diff(np.r_[0, visible.astype(int), 0])
    windows = [{"first_s": float(t[i]), "last_s": float(t[j-1]),
                "peak_deg": float(el[i:j].max())}
               for i, j in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))]
    report = dict(orbit=vars(orbit), j2=args.j2, station_deg=args.station,
                  mask_deg=args.mask, nominal_period_s=float(orbit.period),
                  duration_s=float(t[-1]), sample_step_s=float(t[1]),
                  sampled_passes=windows, **diagnostics(states, args.j2))
    if not args.j2:
        report["closure_km"] = float(np.linalg.norm(states[-1, :3] - states[0, :3]))
    args.out.mkdir(exist_ok=True, parents=True)
    np.savetxt(args.out / "states.csv", np.column_stack((t, states, alt, lat, lon, el, visible)),
               delimiter=",", fmt="%.14g", comments="",
               header="time_s,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s,alt_km,lat_deg,lon_deg,elevation_deg,visible")
    summary = json.dumps(report, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(summary + "\n", encoding="utf-8")
    print(summary)
    dashboard(args, orbit, t, states[:, :3], alt, lat, lon, el)


if __name__ == "__main__":
    main()
