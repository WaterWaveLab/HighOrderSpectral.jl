# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Regenerate the MEL figures from the five-part Julia experiment.

Run python3 -B docs/plots/mel_hos.py from a configured package checkout.
Set JULIA to select the executable. The solver transfers the measurements
in memory. The physical paths use unwrapped positions throughout.
"""

import os
from pathlib import Path
import subprocess

import style as hs
from style import hs as ink, np, plt
from anim_helper import fig_to_rgb, save_gif
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
STILL = "hos_mel_clustering"
MOTION = "hos_mel_markers"
N = 65
TAGS = (6, 19, 32, 45, 58)
WATER = plt.get_cmap(ink.DENSITY_COLORMAP)(0.17)
TICKS = (0, .25, .5, .75, 1)
# Use exactly the example's parameters, coefficients, solver and checks.
# Fouques and Pákozdi (2020), equations (12) and (13), describe the markers.
# Clamond and Dutykh (2018), section 5, give the initial travelling wave.
SIMULATION = r"""
redirect_stdout(devnull) do
    include(joinpath("docs","examples","tut_mel_hos.jl"))
end
function tracks()
    s = copy(mel_start)
    ts = mel_time.TimeStepper(mel_p,s)
    t = 2mel_half
    for i in 0:40
        if i > 0
            for _ in 1:24
                step!(s,mel_p,t/960,ts)
            end
        end
        pts = mel_particles(mel_p,s)
        grid = surface_elevation(mel_p,s)
        if i == 20
            @assert maximum(abs,pts.x-mel_x) < 1e-13
            @assert maximum(abs,grid-mel_z) < 1e-13
        end
        @assert abs(energy(mel_p,s)/energy(mel_p,mel_start)-1) < 1e-10
        println("wave ",join([i/40; pts.x; pts.z; grid]," "))
    end
    for d in (0.7,0.8,0.9,1.05,1.25,1.5,1.9,2.4,3.0,3.6,Inf)
        result = mel_drift(d)
        @assert isapprox(result.moving,result.prediction;rtol=3e-7)
        println("drift ",d," ",result.moving," ",result.prediction)
    end
    for b in (-8:2:8)./128
        first = mel_power(1,mel_A,b)
        second = mel_power(2,mel_A,b)
        @assert abs(first.difference-pi*mel_A^2*b) < 1e-12
        println("power ",b," ",first.difference," ",second.difference)
    end
end
tracks()"""


def measurements():
    command = ["nice", "-n", "15", os.environ.get("JULIA", "julia"),
               "--threads=1", "--startup-file=no", f"--project={ROOT}",
               "-e", SIMULATION]
    output = subprocess.check_output(
        command, cwd=ROOT, text=True,
        env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                 MKL_NUM_THREADS="1", JULIA_NUM_THREADS="1"))
    rows = {"wave": [], "drift": [], "power": []}
    for line in output.splitlines():
        key, values = line.split(" ", 1)
        rows[key].append(np.fromstring(values, sep=" "))
    data, drift, power = (np.array(rows[k]) for k in rows)
    assert data.shape == (41, 1 + 3*N) and np.isfinite(data).all()
    assert np.allclose(data[:, 0], np.arange(41)/40)
    x, z, uniform = np.split(data[:, 1:], 3, axis=1)
    x /= 2*np.pi
    assert np.all((x[:, TAGS] > 0) & (x[:, TAGS] < 1))
    assert np.all(x[-1] > x[0])
    print(f"Mean displacement in wavelengths after one period: "
          f"{np.mean(x[-1]-x[0]):.8f}")
    return (data[:, 0], x, z, uniform), drift, power


def profile(z):
    # Zero padding samples the same odd trigonometric polynomial more finely.
    length = 10*N
    fine = np.fft.irfft(np.fft.rfft(z), n=length)*(length/N)
    assert np.max(abs(fine[::10]-z)) < 1e-13
    return np.linspace(0, 1, length+1), np.r_[fine, fine[0]]


def surface(ax, waves, j, *, tagged=False):
    _, x, z, grid = waves
    u, h = profile(grid[j])
    ax.set(xlim=(-.016, 1.016), ylim=(-.268, .338), xticks=TICKS,
           yticks=(-.2, 0, .2), ylabel=r"Elevation  $kZ$")
    ax.fill_between(u, -.268, h, lw=0, color=WATER)
    ax.axhline(0, color=ink.SLATE, lw=.65, ls=(0, (4, 3)))
    ax.plot(u, h, color=ink.NAVY, lw=1.35)
    ax.plot(x[j] % 1, z[j], ls="none", marker="o",
            mfc=ink.NAVY if tagged else ink.WINE, mec="white",
            mew=.4, ms=3.25 if tagged else 2.65, zorder=4)


def clustering(waves, drift, power):
    fig, axes = plt.subplots(2, 2, figsize=(ink.WIDTH, 4.45), layout="none")
    fig.subplots_adjust(left=.109, right=.975, bottom=.206, top=.912,
                        wspace=.5, hspace=.43)
    (water, speed), (gaps, work) = axes
    for ax, title in ((water, "(a)  Half a wave period"),
                      (speed, "(b)  Drift and energy rate")):
        ax.set_title(title, loc="left", pad=10, color=ink.NAVY,
                     fontsize=11.5, fontweight="bold")
    surface(water, waves, 20)
    water.tick_params(labelbottom=False)
    x = waves[1][20]
    widths = np.diff(np.r_[x, x[0]+1])
    centres = (x+.5*widths) % 1
    order = np.argsort(centres)
    y = N*widths[order]
    assert np.allclose([min(y), max(y)], [.5775, 1.7314], atol=5e-5)
    gaps.set(xticks=TICKS, xlim=water.get_xlim(), ylim=(.46, 1.85),
             yticks=(.6, 1, 1.4, 1.8), ylabel=r"Spacing  $\Delta X/\Delta \xi$",
             xlabel=r"Position  $x/\lambda$")
    gaps.axhline(1, ls="--", lw=.85, color=ink.SLATE)
    gaps.plot(centres[order], y, color=ink.NAVY, lw=1.25)
    gaps.plot(centres[order], y, ls="none", marker="o", ms=2.3,
              mfc=ink.WINE, mec="white", mew=.35)

    # Stokes (1847) gives equations (23) and (24). Normalise out both the
    # amplitude and the dependence of the frequency on depth.
    depth, measured, predicted = drift.T
    norm = 1e-8*np.sqrt(np.tanh(depth))
    assert np.max(abs(measured/predicted-1)) < 3e-7
    t = np.linspace(.68, 3.7, 240)
    speed.set(xticks=(.7, 1.5, 2.5, 3.5, 4.2),
              xticklabels=("0.7", "1.5", "2.5", "3.5", r"$\infty$"),
              xlim=(.52, 4.4), ylim=(.89, 2.035), yticks=(1, 1.4, 1.8),
              ylabel=r"Drift  $U_S/(a^2 k\omega)$", xlabel=r"Depth  $kd$")
    speed.axhline(1, ls="--", lw=.85, color=ink.SLATE)
    speed.plot(t, 1+.5/np.sinh(t)**2, color=ink.NAVY, label="Prediction")
    speed.plot(np.where(np.isinf(depth), 4.2, depth), measured/norm, "o",
               color=ink.WINE, mfc="white", ms=4.3, mew=1.2, label="Drift")

    b, one, two = power.T
    work.set(xlim=(-.07, .07), ylim=(-3.7, 3.7), yticks=(-3, 0, 3),
             xticks=(-.06, -.03, 0, .03, .06), xlabel=r"Second amplitude  $B$",
             ylabel=r"Rate  $10^3\,\mathrm{d}\mathcal{H}/\mathrm{d}t$")
    work.plot(b, 1e3*np.pi*(1/8)**2*b, color=ink.NAVY)
    work.plot(b, 1e3*one, "D", color=ink.WINE, ms=3.9, mec="white",
              mew=.5, label=r"Rate at $M=1$")
    work.plot(b, 1e3*two, "s", color=ink.TEAL, mfc="none", ms=5.3,
              mew=1.0, label=r"Rate at $M=2$")
    fig.legend(loc="lower center", ncol=4, bbox_to_anchor=(.52, .002),
               borderaxespad=.35, handlelength=1.6, handletextpad=.4)
    hs.save(fig, STILL, "Surface markers, Stokes drift and the energy rate",
            "At half a period the smallest gap lies at the crest. "
            "Mean drift follows the small-wave prediction. The order-one "
            "energy rate changes sign with the second amplitude and the "
            "order-two rate vanishes at this instant.")


def traces(ax, waves, j):
    times, x, z, _ = waves
    surface(ax, waves, j, tagged=True)
    for tag in TAGS:
        xx, zz = x[:j+1, tag], z[:j+1, tag]
        ax.plot(xx, zz, color="white", lw=2.75, zorder=5)
        ax.plot(xx, zz, color=ink.WINE, lw=1.32, zorder=6)
        if j:
            ax.plot(xx[0], zz[0], "o", mec=ink.WINE, mfc="white",
                    ms=5.1, mew=1.1, zorder=7)
        ax.plot(xx[-1], zz[-1], "o", mew=.75, mec="white",
                mfc=ink.WINE, ms=6.5, zorder=8)
    ax.set_title(rf"$t/T={times[j]:.3f}$", loc="right", pad=5,
                 fontsize=10.5, color=ink.NAVY,
                 bbox=dict(boxstyle="round,pad=.14", fc=ink.PAPER, ec="none"))


def key(fig, pos):
    handles = [
        Line2D([], [], color=ink.NAVY, marker="o", ms=3.5, label="Surface"),
        Line2D([], [], color=ink.WINE, marker="o", mfc="white",
               ms=5, label="Start", ls="none"),
        Line2D([], [], color=ink.WINE, marker="o", ms=5,
               label="Particle path", markevery=[1]),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=pos,
               ncol=3, handlelength=1.6, handletextpad=.4, columnspacing=1.35,
               borderpad=0, borderaxespad=0, numpoints=1)


def markers(waves):
    fig, axes = plt.subplots(3, 1, figsize=(ink.WIDTH, 5.12), layout="none",
                             sharex=True, sharey=True)
    fig.subplots_adjust(left=.114, right=.98, top=.916, bottom=.112, hspace=.42)
    for ax, j in zip(axes, (0, 20, 40)):
        traces(ax, waves, j)
    axes[-1].set_xlabel(r"Position  $x/\lambda$")
    key(fig, (.105, .974))
    hs.save(fig, MOTION, "Five surface particles over a Stokes period",
            "The crest moves one wavelength in three snapshots. Five "
            "particle paths bend into open loops. Each particle ends to "
            "the right of its hollow starting circle.")

    frames = []
    for j in range(len(waves[0])):
        fig, ax = plt.subplots(figsize=(ink.WIDTH, 2.43), dpi=150, layout="none")
        fig.subplots_adjust(left=.117, right=.98, top=.838, bottom=.204)
        traces(ax, waves, j)
        ax.set_xlabel(r"Position  $x/\lambda$")
        key(fig, (.115, .946))
        hs.check_layout(fig, f"{MOTION} frame {j}")
        frames.append(fig_to_rgb(fig))
        plt.close(fig)
    save_gif(frames, hs.docs / "figures" / f"{MOTION}.gif",
             fps=10, end_hold_ms=1050, max_colors=64)


if __name__ == "__main__":
    series, speeds, rates = measurements()
    clustering(series, speeds, rates)
    markers(series)
