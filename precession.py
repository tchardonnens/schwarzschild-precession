"""Regenerate every figure and the animation: python precession.py [--no-gif]"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.ticker import FuncFormatter

from s2orbit import BR_GAMMA_HZ, GRAVITY_2020, simulate
from s2orbit.model import C_KM_S

OUT = Path(__file__).parent / "figures"
INK, RED, BLUE, GREY = "#141414", "#d0311e", "#1d4fd7", "#8a8a86"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 11, "legend.frameon": False,
    "savefig.dpi": 160, "savefig.bbox": "tight", "axes.titlelocation": "left", "axes.titlesize": 12,
})


def sky_axes(ax):
    ax.plot(0, 0, "+", color=INK, ms=14, mew=1.6)
    ax.annotate("Sgr A*", (0, 0), (8, -14), textcoords="offset points")
    ax.set(xlabel="ΔRA (arcsec), east to the left", ylabel="ΔDec (arcsec)")
    ax.set_aspect("equal")  # equal scales: the original plots stretched the ellipse
    ax.invert_xaxis()


def orbit_figure():
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.5, 7), sharey=True)
    newton = simulate(GRAVITY_2020.with_(f_sp=0), 4, n=8001)
    a.plot(*newton.sky, color=INK, lw=1.2)
    a.set_title("Newton: the ellipse closes")
    gr = simulate(GRAVITY_2020, 9, n=20001)
    b.plot(*gr.sky, color=RED, lw=0.8)
    b.set_title("General relativity: nine orbits, true scale")
    for ax in (a, b):
        sky_axes(ax)
    b.set_ylabel("")
    fig.savefig(OUT / "orbit.png")


def velocity_figure():
    o = simulate(GRAVITY_2020, 4, n=40001)
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.axhline(0, color=GREY, lw=0.8)
    ax.plot(o.t_obs, o.v_r, color=INK, lw=1.3)
    ax.set(xlabel="Year observed", ylabel="Line-of-sight velocity (km/s)",
           title="Line-of-sight velocity (positive = moving away)")
    fig.savefig(OUT / "line-of-sight-velocity.png")


def frequency_figure():
    o = simulate(GRAVITY_2020, 1, n=60001)
    s = o.shift
    fig, (a, b) = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    a.axhline(BR_GAMMA_HZ / 1e12, color=GREY, lw=0.8)
    a.annotate("emitted (Brackett-γ)", (o.t_obs[0], BR_GAMMA_HZ / 1e12), (0, 5), textcoords="offset points",
               color="#666662")
    a.plot(o.t_obs, s.received() / 1e12, color=INK, lw=1.4)
    a.set(ylabel="Frequency received (THz)", title="What a telescope receives")
    b.stackplot(o.t_obs, s.gravitational * C_KM_S, s.transverse * C_KM_S, colors=[RED, "#f0a79b"],
                labels=["Gravitational (Einstein)", "Transverse Doppler (2nd order)"])
    b.set(xlabel="Year observed", ylabel="Extra redshift (km/s)", title="The relativistic part alone")
    b.legend(loc="upper right")
    fig.savefig(OUT / "frequency-shift.png")


def kink_figure():
    o = simulate(GRAVITY_2020, 2, n=60001)
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(o.t_emit, np.degrees(o.periapsis_angle) * 60, color=RED, lw=1.6)
    ax.set(xlabel="Year", ylabel="Turn of the ellipse (arcmin)",
           title="The ellipse turns in steps, one per closest approach")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}′"))
    fig.savefig(OUT / "precession-steps.png")


def animation(boost=60, laps=6, frames=150):
    """Sky track with the turn of the ellipse drawn `boost` times larger; numbers are true."""
    o = simulate(GRAVITY_2020, laps, n=24001)
    turn = (boost - 1) * o.periapsis_angle
    x, y = o.plane[:2]
    east, north, _ = o._rotate(x * np.cos(turn) - y * np.sin(turn), x * np.sin(turn) + y * np.cos(turn))
    ra, dec = east / o.star.distance, north / o.star.distance
    f = o.shift.received() / 1e12
    fig, ax = plt.subplots(figsize=(5.4, 6))
    sky_axes(ax)
    pad = 0.015
    ax.set_xlim(ra.max() + pad, ra.min() - pad)
    ax.set_ylim(dec.min() - pad, dec.max() + pad)
    ax.set_title(f"S2 around Sgr A*, precession drawn ×{boost}")
    trail, = ax.plot([], [], color=GREY, lw=0.9)
    star, = ax.plot([], [], "o", ms=8, color=INK)
    label = ax.text(0.02, 0.02, "", transform=ax.transAxes, va="bottom")
    # Mix of time and swept angle, so the fast pericentre passage is visible
    sweep = np.unwrap(np.arctan2(y, x))
    pace = (o.t_emit - o.t_emit[0]) / np.ptp(o.t_emit) + (sweep - sweep[0]) / (sweep[-1] - sweep[0])
    picks = np.searchsorted(pace, np.linspace(0, pace[-1], frames, endpoint=False))

    def update(i):
        trail.set_data(ra[: i + 1], dec[: i + 1])
        star.set_data([ra[i]], [dec[i]])
        star.set_color(RED if o.shift.total[i] > 0 else BLUE)
        label.set_text(f"{o.t_obs[i]:.1f}\n{f[i]:.3f} THz received\nshift {f[i] - BR_GAMMA_HZ / 1e12:+.3f} THz")

    FuncAnimation(fig, update, frames=picks).save(OUT / "S2-SgrA.gif", PillowWriter(fps=20), dpi=90)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-gif", action="store_true", help="skip the animation")
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    orbit_figure(); velocity_figure(); frequency_figure(); kink_figure()
    if not args.no_gif:
        animation()
    print(f"Figures written to {OUT}")
