"""Orbit and ground geometry plotted directly from the sampled states."""
import numpy as np
from matplotlib import pyplot as plt
from PIL import Image


def dashboard(args, orbit, t, positions, alt, lat, lon, el):
    """Write a compact dashboard and optionally open the 3D view."""
    ink, sea, amber, grey = "#102841", "#027c78", "#bf5515", "#506880"
    fig = plt.figure(figsize=(12, 7), facecolor="#f5f8fa")
    fig.text(.055, .92, "Earth orbit", weight="bold", fontsize=23, color=ink)
    model = "Point mass + J2" if args.j2 else "Two-body"
    fig.text(.057, .866, f"{model}    /    {orbit.perigee:g}–{orbit.apogee:g} km    /    "
             f"{orbit.inclination:g}° inclination", color=grey, fontsize=12)
    fig.text(.95, .92, f"{orbit.period/60:.2f} min", ha="right", color=sea,
             weight="bold", fontsize=21)
    fig.text(.95, .87, "Nominal period", ha="right", color=grey, fontsize=11)
    globe = fig.add_axes([.02, .38, .39, .46], projection="3d", facecolor="none")
    globe.set_axis_off()
    globe.set_box_aspect((1, 1, 1), zoom=1.35)
    globe.view_init(24, 8)
    u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:21j]
    radius = np.linalg.norm(positions[0]) - alt[0]
    globe.plot_wireframe(radius*np.cos(u)*np.sin(v), radius*np.sin(u)*np.sin(v),
                         radius*np.cos(v), color="#82a8bf", linewidth=.55, alpha=.65)
    globe.plot(*positions.T, color=sea, lw=2)
    globe.scatter(*positions[0], color=amber, s=48)
    limit = radius + orbit.apogee
    for setter in (globe.set_xlim, globe.set_ylim, globe.set_zlim):
        setter(-limit, limit)
    fig.text(.215, .365, "Inertial orbit   /   orange marks the start", ha="center",
             color=grey, fontsize=10)

    def panel(bounds, title):
        ax = fig.add_axes(bounds)
        ax.set_title(title, loc="left", fontsize=11, weight="bold", color=ink, pad=9)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=grey, labelsize=9, length=0, pad=5)
        ax.grid(color="#dfebef")
        ax.set_axisbelow(True)
        return ax

    track = panel([.465, .45, .48, .32], "Ground track   /   longitude and latitude (°)")
    cuts = np.flatnonzero(abs(np.diff(lon)) > 180) + 1
    track.plot(np.insert(lon, cuts, np.nan), np.insert(lat, cuts, np.nan), color=sea)
    track.scatter(*args.station[::-1], marker="^", color=amber, s=55, zorder=4)
    track.set(xlim=(-180, 180), ylim=(-90, 90), xticks=np.arange(-180, 181, 60),
              yticks=np.arange(-90, 91, 45))
    height = panel([.07, .107, .37, .168], "Altitude (km)")
    height.plot(t/60, alt, color=sea, lw=2)
    if np.ptp(alt) < 1:
        height.set_ylim(alt.mean()-1, alt.mean()+1)
    station = panel([.52, .107, .425, .168],
                    f"Station elevation (°)   /   {args.mask:g}° mask")
    station.plot(t/60, el, color=ink)
    station.axhline(args.mask, ls="--", color=amber, lw=1.1)
    station.fill_between(t/60, args.mask, el, where=el >= args.mask, color=amber)
    for ax in (station, height):
        ax.set_xlim(0, t[-1]/60)
        ax.set_xlabel("Elapsed time (min)", color=grey, fontsize=9)
    path = args.out / "orbit.png"
    fig.savefig(path, dpi=120)
    with Image.open(path) as image:
        indexed = image.convert("RGB").quantize(192)
    indexed.save(path, optimize=True)
    if args.show:
        plt.show()
    plt.close(fig)
