"""Earth-centred inertial states in km and km/s. Angles in degrees."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

MU = 398600.4418
RADIUS = 6371.0  # Spherical altitude datum of the original project
EQUATOR = 6378.137  # Reference radius of the J2 term
J2 = 1.08262668e-3
SPIN = 7.292115e-5


@dataclass(frozen=True)
class Orbit:
    """Apsidal altitudes in km and classical orientation angles in degrees."""
    perigee: float = 500
    apogee: float = 500
    inclination: float = 0
    raan: float = 0
    argument: float = 0
    anomaly: float = 0

    def __post_init__(self):
        if not np.isfinite(list(vars(self).values())).all():
            raise ValueError("All elements must be finite")
        if not 0 < self.perigee <= self.apogee:
            raise ValueError("Require 0 < perigee <= apogee in km")
        if not 0 <= self.inclination <= 180:
            raise ValueError("Inclination must be in [0, 180] degrees")

    @property
    def a(self):
        return RADIUS + (self.perigee + self.apogee) / 2

    @property
    def e(self):
        return (self.apogee - self.perigee) / (2 * self.a)

    @property
    def period(self):
        return 2 * np.pi * np.sqrt(self.a**3 / MU)

    def state(self):
        """Rotate perifocal basis vectors into the inertial frame."""
        node, inc, arg, nu = np.radians(
            [self.raan, self.inclination, self.argument, self.anomaly])
        x = np.array([np.cos(node), np.sin(node), 0])
        y = np.cross([0, 0, 1], x) * np.cos(inc) + [0, 0, np.sin(inc)]
        p = x * np.cos(arg) + y * np.sin(arg)
        q = y * np.cos(arg) - x * np.sin(arg)
        latus = self.a * (1 - self.e**2)
        r = latus / (1 + self.e * np.cos(nu))
        pos = r * (np.cos(nu) * p + np.sin(nu) * q)
        vel = np.sqrt(MU / latus) * (-np.sin(nu) * p + (self.e + np.cos(nu)) * q)
        return np.r_[pos, vel]

    @classmethod
    def from_state(cls, state):
        """Recover osculating elements. Absorb undefined angles into the phase."""
        state = np.asarray(state, dtype=float)
        if state.shape != (6,) or not np.isfinite(state).all():
            raise ValueError("Expected six finite Cartesian components")
        r, v = state[:3], state[3:]
        h = np.cross(r, v)
        if np.linalg.norm(h) == 0:
            raise ValueError("Degenerate orbit")
        normal = h / np.linalg.norm(h)
        eccentricity = np.cross(v, h) / MU - r / np.linalg.norm(r)
        e = np.linalg.norm(eccentricity)
        if e >= 1:
            raise ValueError("Expected a bound ellipse")
        a = np.dot(h, h) / (MU * (1 - e**2))
        node = np.cross([0, 0, 1], normal)
        inc = np.arctan2(np.linalg.norm(node), normal[2])
        if np.linalg.norm(node) < 1e-12:
            node = np.array([1., 0., 0.])
        else:
            node /= np.linalg.norm(node)

        def angle(u, w):
            return np.degrees(np.arctan2(np.dot(np.cross(u, w), normal),
                                         np.dot(u, w))) % 360

        peri = eccentricity / e if e > 1e-12 else node
        return cls(a * (1 - e) - RADIUS, a * (1 + e) - RADIUS,
                   np.degrees(inc), np.degrees(np.arctan2(node[1], node[0])) % 360,
                   angle(node, peri), angle(peri, r))


def acceleration(r, j2=False):
    """Point mass with optional degree-two zonal correction."""
    d = np.linalg.norm(r)
    acc = -MU * r / d**3
    if j2:
        factor = 1.5 * MU * J2 * EQUATOR**2 / d**5
        acc += factor * r * (5 * (r[2] / d)**2 - np.array([1, 1, 3]))
    return acc


def propagate(orbit, revolutions=1, samples=1000, j2=False):
    """Integrate over an integer number of nominal Kepler periods."""
    if not isinstance(revolutions, int) or not 1 <= revolutions <= 100:
        raise ValueError("Choose 1 to 100 nominal periods")
    if not isinstance(samples, int) or not 10 <= samples <= 10000:
        raise ValueError("Choose 10 to 10000 samples per period")

    def rhs(t, state):
        return np.r_[state[3:], acceleration(state[:3], j2)]

    def surface(t, state):
        return np.linalg.norm(state[:3]) - RADIUS

    surface.terminal = True
    end = orbit.period * revolutions
    times = np.linspace(0, end, samples * revolutions + 1)
    result = solve_ivp(rhs, (0, end), orbit.state(), t_eval=times, method="DOP853",
                       events=surface, rtol=1e-11, atol=1e-12, max_step=orbit.period / 80)
    if result.status == 1:
        raise ValueError("The trajectory intersects the model Earth")
    if not result.success:
        raise RuntimeError(result.message)
    return times, result.y.T


def diagnostics(states, j2=False):
    """Peak relative changes in specific energy and conserved angular momentum."""
    r, v = states[:, :3], states[:, 3:]
    d = np.linalg.norm(r, axis=1)
    energy = np.sum(v*v, axis=1) / 2 - MU / d
    h = np.cross(r, v)
    if j2:
        energy += MU * J2 * EQUATOR**2 / (2 * d**3) * (3 * (r[:, 2]/d)**2 - 1)
    # Scale the axial residual by |h0|, which stays well-conditioned at the poles.
    delta = h - h[0]
    residual = abs(delta[:, 2]) if j2 else np.linalg.norm(delta, axis=1)
    return {"energy_drift": float(np.max(abs(energy / energy[0] - 1))),
            "hz_drift" if j2 else "h_drift": float(residual.max() / np.linalg.norm(h[0]))}


def ground(times, positions, latitude, longitude):
    """Geocentric latitude, east longitude and station elevation in degrees."""
    if not (-90 <= latitude <= 90 and -180 <= longitude <= 180):
        raise ValueError("Station latitude or longitude outside valid range")
    x, y, z = positions.T
    theta = SPIN * times
    c, s = np.cos(theta), np.sin(theta)
    fixed = np.column_stack((x*c + y*s, y*c - x*s, z))
    lat, lon = np.radians([latitude, longitude])
    up = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    sight = fixed - RADIUS * up
    sine = (sight @ up) / np.linalg.norm(sight, axis=1)
    X, Y, Z = fixed.T
    return np.degrees([np.arctan2(Z, np.hypot(X, Y)), np.arctan2(Y, X),
                       np.arcsin(np.clip(sine, -1, 1))])
