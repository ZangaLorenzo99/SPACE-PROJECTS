# Verification notes

[Overview](../README.md) · [Numerical model](../orbits/model.py) · [Reference run](reference.json) · [Inclined run](example.json)

## Frames and dynamics

The inertial z-axis points north. The x-axis passes through Greenwich at time zero. The initial elements define a Kepler ellipse tangent to the state at that instant. The model uses $\mu=398600.4418$ km³/s² and a spherical altitude datum of 6371 km, preserving the original example. The J₂ correction uses a separate equatorial reference radius of 6378.137 km and $J_2=0.00108262668$.

For distance $r$ and $q=5z^2/r^2$, the extra acceleration is

$$
\mathbf a_{J_2}=\frac{3\mu J_2 R_e^2}{2r^5}
\left(x(q-1), y(q-1), z(q-3)\right).
$$

SciPy integrates the state with DOP853, relative tolerance 1e-11, absolute tolerance 1e-12 and an upper step limit of one eightieth of the nominal period. The output grid is independent of the adaptive integration steps. A surface crossing detected by the solver stops the run.

For circular orbits the inverse conversion sets the argument of perigee to zero. For equatorial orbits it sets the node longitude to zero. Phase absorbs the undefined angles. Compare reconstructed Cartesian states in these cases.

## Checks and acceptance criteria

| Check | Criterion |
| --- | --- |
| Circular baseline | Maximum sampled position error below 0.00001 km versus the analytical circle |
| Elliptical orbit | Apogee at half a period and closure within 0.00001 km after three periods |
| State conversion | Absolute component error at most 1e-8 in km or km/s across ten combinations including retrograde and singular geometries |
| Two-body invariants | Peak relative energy and normalised angular momentum errors below 1e-9 in the three-period test |
| J₂ invariants | Same threshold with corrected energy and axial momentum, plus a westward shift of the ascending node for the 57° case |
| Geometry | Overhead and antipodal elevation limits, 90° westward shift over a quarter rotation |
| Command line | Both launchers generate readable PNG, CSV and JSON files with consistent sample and pass counts |

Energy drift is the largest absolute fractional change relative to the initial specific energy. For J₂ add the following term to the Kepler energy.

$$
\Delta U = \frac{\mu J_2R_e^2}{2r^3}\left(3\frac{z^2}{r^2}-1\right).
$$

Angular momentum drift uses the norm of the vector difference for point gravity and the absolute change in its z component for J₂. Both divide by the initial vector norm to avoid a singularity for polar orbits. Small residuals measure internal numerical consistency. They do not quantify prediction error against observations.

## Station access

Rotate the inertial position by $-\omega t$ about z with $\omega=7.292115\times10^{-5}$ rad/s. Subtract the station position on the sphere and project the unit line of sight onto the local radial unit vector. The arcsine gives the elevation.

A pass groups consecutive samples at or above the mask. Reported times are the first and last qualifying samples and can be clipped by the simulation window. Short passes can fall between samples. Increase the sampling rate to refine the timing. At 1,000 intervals per nominal period the example spacing is 6.49 seconds.

## References

- [Classical elements and the state vector](https://orbital-mechanics.space/classical-orbital-elements/orbital-elements-and-the-state-vector)
- [NGA WGS 84 reference constants](https://earth-info.nga.mil/?action=wgs84&dir=wgs84)
- [FreeFlyer University Guide, J₂ perturbation](https://ai-solutions.com/wp-content/uploads/2023/04/FreeFlyerUniversityGuide.pdf#page=198)
