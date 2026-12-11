"""
1D FDTD: a plane wave hitting a lossy dielectric wall.

Yee scheme in one dimension, in units where c = eps0 = mu0 = 1. A sinusoidal plane
wave enters through the left edge (x = 0) and hits a wall between x = 80 and x = 100
with eps_r = 4 and sigma = 0.04. Both edges absorb whatever reaches them (first-order
Mur boundaries), so the only reflections are the ones from the wall.

The grid is chosen from the frequency, with at least POINTS_PER_WAVELENGTH cells per
wavelength inside the wall, where the wave is shortest.

Usage:
    python fdtd_wall.py --f 0.21 --out Gif/high_frequency
    python fdtd_wall.py --f 0.04 --out Gif/low_frequency
    python fdtd_wall.py --layout web --no-gif     # compact version for a small thumbnail

Each run writes a looping GIF, an MP4 and a still frame.

Requirements: numpy, matplotlib, pillow, imageio, imageio-ffmpeg
"""

import argparse
import logging
import math

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from PIL import Image

# ---------------------------------------------------------------------------
# Physical setup
# ---------------------------------------------------------------------------
LENGTH = 200.0           # domain length
WALL = (80.0, 100.0)     # wall position
EPS_R = 4.0              # wall relative permittivity
SIGMA = 0.04             # wall conductivity
POINTS_PER_WAVELENGTH = 20
COURANT = 0.5            # c*dt/dx, stable everywhere


def incident(x, t, f):
    """Right-going incident wave with a smooth three-period start."""
    tau = t - x                                   # c = 1
    ramp = np.clip(tau * f / 3.0, 0.0, 1.0)
    ramp = 0.5 * (1.0 - np.cos(np.pi * ramp))
    return ramp * np.sin(2.0 * np.pi * f * tau) * (tau > 0)


def simulate(f, t_end, frame_dt):
    """Run the FDTD loop and yield (t, x_e, ez, x_h, hy) once every frame_dt."""
    wavelength_in_wall = 1.0 / (f * math.sqrt(EPS_R))
    dx = min(wavelength_in_wall / POINTS_PER_WAVELENGTH, 0.5)
    steps_per_frame = max(1, math.ceil(frame_dt / (COURANT * dx)))
    dt = frame_dt / steps_per_frame               # whole number of steps per frame
    sc = dt / dx                                  # actual Courant number

    n_cells = int(round(LENGTH / dx)) + 1
    x_e = np.arange(n_cells) * dx                 # Ez nodes
    x_h = x_e[:-1] + dx / 2                       # Hy nodes, half a cell to the right
    in_wall = (x_e >= WALL[0]) & (x_e < WALL[1])

    eps = np.where(in_wall, EPS_R, 1.0)
    sigma = np.where(in_wall, SIGMA, 0.0)
    alpha = sigma * dt / (2.0 * eps)              # lossy-medium update coefficients
    ca = (1.0 - alpha) / (1.0 + alpha)
    cb = sc / (eps * (1.0 + alpha))

    ez = np.zeros(n_cells)
    hy = np.zeros(n_cells - 1)
    mur = (sc - 1.0) / (sc + 1.0)                 # first-order Mur boundary

    n_steps = int(round(t_end / dt))
    for n in range(n_steps + 1):
        t = n * dt
        if n % steps_per_frame == 0:
            yield t, x_e, ez, x_h, hy

        hy += sc * (ez[:-1] - ez[1:])

        # Left edge: inject the incident wave and absorb the part coming back (scattered field)
        s0_old = ez[0] - incident(0.0, t, f)
        s1_old = ez[1] - incident(dx, t, f)
        e_last, e_before_last = ez[-1], ez[-2]

        ez[1:-1] = ca[1:-1] * ez[1:-1] + cb[1:-1] * (hy[:-1] - hy[1:])

        s1_new = ez[1] - incident(dx, t + dt, f)
        ez[0] = s1_old + mur * (s1_new - s0_old) + incident(0.0, t + dt, f)
        ez[-1] = e_before_last + mur * (ez[-2] - e_last)   # right edge: absorb


# ---------------------------------------------------------------------------
# Figure: black and white, two panels (E_z and H_y)
# ---------------------------------------------------------------------------
def pick_serif():
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    for name in ("CMU Serif", "Latin Modern Roman", "STIX Two Text", "STIXGeneral",
                 "Times New Roman", "DejaVu Serif"):
        try:
            font_manager.findfont(name, fallback_to_default=False)
            return name
        except ValueError:
            continue
    return "DejaVu Serif"


def make_figure(f, font, layout):
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": [font],
        "mathtext.fontset": "cm",
        "font.size": 12,
        "axes.linewidth": 0.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
    })
    if layout == "web":
        fig, axes = plt.subplots(2, 1, figsize=(6.4, 3.4), dpi=130, sharex=True)
        fig.subplots_adjust(left=0.10, right=0.97, top=0.89, bottom=0.17, hspace=0.18)
    else:
        fig, axes = plt.subplots(2, 1, figsize=(8, 3.8), dpi=100, sharex=True)
        fig.subplots_adjust(left=0.09, right=0.97, top=0.89, bottom=0.15, hspace=0.18)
    fig.patch.set_facecolor("white")

    lines = []
    for ax, label in zip(axes, ("$E_z$", "$H_y$")):
        ax.axvspan(*WALL, color="0.92", lw=0, zorder=0)
        for xw in WALL:
            ax.axvline(xw, color="k", lw=0.6, zorder=1)
        ax.axhline(0, color="0.75", lw=0.5, zorder=1)
        ax.set_xlim(0, LENGTH)
        ax.set_ylim(-2, 2)
        ax.set_yticks([-2, -1, 0, 1, 2])
        ax.set_xticks(np.arange(0, LENGTH + 1, 20))
        ax.set_ylabel(label, fontsize=14)
        (line,) = ax.plot([], [], color="k", lw=1.0, zorder=2)
        lines.append(line)
    axes[1].set_xlabel("Position, $x$")

    top = axes[0]
    clock = top.text(0.0, 1.06, "", transform=top.transAxes, ha="left", va="bottom")
    top.text(1.0, 1.06, f"$f$ = {f:g}", transform=top.transAxes, ha="right", va="bottom")
    top.text(sum(WALL) / 2, 2.25, rf"$\varepsilon_r$ = {EPS_R:g},  $\sigma$ = {SIGMA:g}",
             ha="center", va="bottom", fontsize=10, clip_on=False)
    return fig, lines, clock


def render(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--f", type=float, default=0.04, help="source frequency (default 0.04)")
    parser.add_argument("--t-end", type=float, default=280.0, help="simulated time (default 280)")
    parser.add_argument("--fps", type=int, default=30)
    parser.add_argument("--out", default="fdtd", help="output name without extension")
    parser.add_argument("--poster-t", type=float, default=230.0, help="time shown in the still frame")
    parser.add_argument("--no-gif", action="store_true")
    parser.add_argument("--layout", choices=("readme", "web"), default="readme",
                        help="readme (default) or web: compact, for a small thumbnail")
    args = parser.parse_args()

    font = pick_serif()
    fig, (line_e, line_h), clock = make_figure(args.f, font, args.layout)
    frames, poster = [], None

    for t, x_e, ez, x_h, hy in simulate(args.f, args.t_end, frame_dt=1.0):
        line_e.set_data(x_e, ez)
        line_h.set_data(x_h, hy)
        clock.set_text(f"$T$ = {t:.0f}")
        frame = render(fig)
        frames.append(frame)
        if poster is None and t >= args.poster_t:
            poster = frame

    plt.close(fig)
    poster = poster if poster is not None else frames[-1]
    Image.fromarray(poster).save(f"{args.out}-poster.png")

    import imageio.v2 as imageio
    with imageio.get_writer(f"{args.out}.mp4", fps=args.fps, codec="libx264",
                            quality=None, pixelformat="yuv420p", macro_block_size=2,
                            ffmpeg_params=["-crf", "26", "-preset", "veryfast", "-movflags", "+faststart"]) as writer:
        for frame in frames:
            writer.append_data(frame)

    if not args.no_gif:
        # Black and white needs few grey levels: a 16-level palette keeps the GIF light
        gif = [Image.fromarray(fr).convert("L").quantize(colors=16, dither=Image.Dither.NONE)
               for fr in frames[::2]]
        gif[0].save(f"{args.out}.gif", save_all=True, append_images=gif[1:],
                    duration=round(2000 / args.fps), loop=0, optimize=False)

    print(f"{len(frames)} frames -> {args.out}.mp4, {args.out}-poster.png"
          + ("" if args.no_gif else f", {args.out}.gif") + f" (font: {font})")


if __name__ == "__main__":
    main()
