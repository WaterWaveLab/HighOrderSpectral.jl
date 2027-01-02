# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw both experiments with python3 -B docs/plots/adjoint_coupling.py.

The working tree and docs/tutorial-env supply the Julia packages. Set JULIA
or JULIA_PROJECT to select an executable or a local development environment.
All fields, derivatives and checkpoint costs come from the Julia tutorial.
"""
import os
from pathlib import Path
import subprocess

import style as hs
from style import hs as ink, np, plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
ACCURACY = "hos_adjoint_accuracy"
OFFSHORE = "hos_offshore_handoff"

MEASURE = r"""
redirect_stdout(devnull) do
    include("docs/examples/tut_adjoint_coupling.jl")
end
emit(tag,xs...) = println(tag," ",join(Float64.(xs)," "))
function differences(T,jmax)
    p,u,v,w = ac_wave(T)
    a = ac_pair(p,ac_run(p,u,w).gradient,v)
    gap = abs(ac_tangent(p,u,v)-a)
    @assert gap <= eps(T)
    for j in jmax:-1:2
        h = inv(T(10)^j)
        emit(T === Float64 ? "f64" : "d64",h,
             abs(ac_fd(p,u,v,h)-a),eps(T),gap)
    end
end
differences(Float64,15)
differences(Double64,23)
for s in 1:9
    r = ac_run(ac_p,ac_u,ac_w;slots=s)
    @assert ac_same(r.gradient,ac_full.gradient)
    @assert ac_same(r.final_state,ac_full.final_state)
    @assert r.recomputations == ac_base.CheckpointingPlan(10,s).forward_steps-9
    emit("cost",s,r.recomputations)
end

# Use the same physical points for the free boundary and the uppermost row.
# The last column closes the periodic interval. Interior rows follow depth.
function section()
    x = collect(range(0,8;length=161))
    top = ac_sample(x,-0.6).eta_I
    z = [s == 1 ? a : -2+s*(a+2) for a in top, s in 0:1/32:1]
    b = ac_sample(repeat(x,33),vec(z))
    @assert iszero(b.w_I[1:length(x)])
    @assert ac_pressure(b) == b.p_I
    for j in eachindex(b.x)
        emit("field",b.x[j],b.z[j],b.p_I[j],b.u_I[j],b.w_I[j])
    end
    # Evaluate all rates as trigonometric interpolants, with one last cosine.
    function eta_rate(a,X)
        c = a.eta
        real(c[1]+2sum(c[m+1]*cispi(m*X/4) for m in 1:7)+c[end]*cospi(2X))
    end
    m = ac_mix
    for X in x
        i,s,t = eta_rate.((m.rhs_incident,m.rhs_scattered,m.rhs_total),X)
        @assert abs(t-i-s) < 5e-15
        emit("rate",X,i,s,t)
    end
end
section()
"""


def measure():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", JULIA_NUM_THREADS="1")
    env.setdefault("JULIA_LOAD_PATH", f"@:{hs.docs / 'tutorial-env'}:@stdlib")
    command = ["nice", "-n", "15", env.get("JULIA", "julia"), "--threads=1",
               "--startup-file=no", f"--project={env.get('JULIA_PROJECT', ROOT)}",
               "-e", MEASURE]
    lines = subprocess.check_output(command, text=True, cwd=ROOT, env=env)
    rows = {key: [] for key in ("f64", "d64", "cost", "field", "rate")}
    for line in lines.splitlines():
        key, values = line.split(" ", 1)
        rows[key].append(np.fromstring(values, sep=" "))
    data = {k: np.array(v) for k, v in rows.items()}
    assert all(np.isfinite(x).all() for x in data.values())
    assert data["cost"].shape == (9, 2) and data["rate"].shape == (161, 4)
    assert data["field"].shape == (33*161, 5)
    return data


def stroke(index):
    return dict(color=ink.SERIES[index], lw=1.38, ls=ink.DASHES[index])


def accuracy(data):
    fig, (a, b) = plt.subplots(1, 2, figsize=(ink.WIDTH, 2.95),
                               layout="constrained", width_ratios=(1.24, 1))
    ink.panel(a, "(a) Perturb the initial wave")
    ink.panel(b, "(b) Replay ten steps")
    a.set(xscale="log", yscale="log", xlim=(3e-24, .04), ylim=(2e-34, 1),
          xticks=10.**np.arange(-22, 0, 5), yticks=10.**np.arange(-32, 1, 8),
          xlabel=r"Increment $h$", ylabel="Slope error (m)")
    ink.grid(a)
    for index, (key, name) in enumerate((("f64", "Float64"), ("d64", "Double64"))):
        h, err, eps, actual = data[key].T
        assert (err > 0).all() and (actual <= eps).all()
        print(name, "best difference", err.min(), "at", h[err.argmin()],
              "tangent discrepancy", actual[0])
        a.plot(h, err, **ink.series(index), ms=3.4, lw=1.3, label=name)
        # A zero discrepancy has no ordinate on logarithmic axes.
        a.axhline(eps[0], color=ink.SERIES[index], ls=":", lw=1.4)
    handles = list(a.get_legend_handles_labels()[0])
    handles.append(Line2D([], [], color=ink.INK, ls=":", lw=1.4,
                          label=r"Adjoint bound $\epsilon$"))
    fig.legend(handles=handles, ncol=3, loc="outside upper center")
    slots, cost = data["cost"].T
    b.set(xlim=(.55, 9.45), ylim=(-2, 39), xticks=[1, 3, 5, 7, 9],
          yticks=[0, 9, 18, 27, 36], xlabel="Saved states", ylabel="Extra steps")
    b.plot(slots, cost, **ink.series(0), lw=1.45, ms=4.4)
    b.plot(3, cost[2], "o", color=ink.NAVY, ms=4.4)
    b.set_title("Identical gradients", loc="right", y=.86, fontsize=8.6,
                color=ink.NAVY)
    hs.save(fig, ACCURACY, "Accuracy and storage for a crest sensitivity",
            "Centred differences lose digits for both small and large increments. "
            "The dotted lines bound the measured adjoint discrepancies by one "
            "machine epsilon. Three stored states cost six extra steps. Every "
            "budget from one to nine yields the same gradient.")


def offshore(data):
    x, z, pressure, u, w = data["field"].T.reshape(5, 33, 161)
    pos, incident, scattered, total = data["rate"].T
    print("Pressure range (Pa)", pressure.min(), pressure.max())
    assert np.max(np.abs(pressure)) <= 2000
    fig, (a, b) = plt.subplots(1, 2, figsize=(ink.WIDTH, 3.14),
                               layout="constrained", width_ratios=(1.18, 1))
    ink.panel(a, "(a) Incident flow")
    ink.panel(b, "(b) Surface forcing")
    for axis in (a, b):
        axis.set(xlim=(0, 8), xticks=[0, 2, 4, 6, 8], xlabel=r"Position $x$ (m)")
    a.set(ylim=(-2.06, .34), yticks=[-2, -1.5, -1, -.5, 0],
          ylabel=r"Height $z$ (m)")
    levels = np.linspace(-2000, 2000, 41)
    field = a.contourf(x, z, pressure, levels=levels, cmap=ink.SIGNED_COLORMAP)
    a.contour(x, z, pressure, levels=levels[5:-1:5], colors=ink.INK,
              linewidths=.34, alpha=.5)
    a.plot(x[-1], z[-1], lw=1.35, color=ink.NAVY)
    a.axhline(-2, lw=1.3, color=ink.INK)
    keep = np.s_[3:-1:5, 8:-1:12]
    a.quiver(x[keep], z[keep], u[keep], w[keep], angles="xy",
             scale_units="xy", scale=1.5, pivot="middle", color=ink.INK,
             width=.0053, headwidth=3.6, headlength=3.6, linewidths=.2,
             edgecolor="white")
    bar = fig.colorbar(field, ax=[a, b], location="bottom", shrink=.68,
                       aspect=32, pad=.05, ticks=[-2000, -1000, 0, 1000, 2000])
    bar.set_label("Dynamic pressure (Pa)")
    b.set_ylabel("Elevation rate (m/s)")
    b.margins(y=.08)
    b.axvline(4.5, color=ink.SLATE, ls=":", lw=.8)
    b.axhline(0, color=ink.MIST, lw=.6)
    for j, (y, name) in enumerate(((incident, "Incident"), (scattered, "Scattered"),
                                    (total, "Coupled"))):
        b.plot(pos, y, **stroke(j), label=name)
    fig.legend(loc="outside upper center", ncol=3)
    hs.save(fig, OFFSHORE, "Incident section and coupled surface forcing",
            "Pressure is positive under the crest. Arrows show horizontal and "
            "vertical velocities. The imposed scattered wave near 4.5 m changes "
            "the total elevation rate. The two component rates add to the total.")


if __name__ == "__main__":
    result = measure()
    accuracy(result)
    offshore(result)
