"""Figures regenerated from the simulation data."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

INK, SUB, TEAL, VIOLET, RUST = "#112E40", "#475E6C", "#006D67", "#7053AB", "#B44D2A"


def style(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#a9bbc0")
    ax.tick_params(axis="both", length=0, pad=6)
    ax.grid(True, axis="y", lw=.65, color="#d7e1e4")
    ax.set_axisbelow(True)


def extract(data, n, g, key):
    return np.array([r[key] for r in data["trajectories"] if r["n"] == n and r["rate"] == g])


def build(data, out):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelcolor": INK,
                         "text.color": INK, "xtick.color": SUB, "ytick.color": SUB})
    fig, ax = plt.subplots(figsize=(8, 3.58))
    fig.subplots_adjust(left=.084, right=.975, bottom=.18, top=.85)
    style(ax)
    for g, col, ls in [(0, VIOLET, (0,(5,2))), (.2, TEAL, "-"), (1, RUST, (0,(2,1.25)))]:
        time = extract(data, 8, g, "tau")
        y = extract(data, 8, g, "log_negativity")
        ax.plot(time, y, lw=2.2, color=col, ls=ls, label=f"γ/J = {g:g}"+("  (isolated)" if not g else ""))
        k = y.argmax()
        ax.scatter(time[k], y[k], color=col, edgecolor="white", s=56, lw=1.2, zorder=10)
        ax.annotate(f"{y[k]:.3f}", (time[k], y[k]), xytext=(10, 5), textcoords="offset points",
                    fontsize=10, fontweight="bold", color=col)
    ax.set(ylim=(0, 4.2), xlim=(0,8), yticks=range(5), xticks=range(9),
           xlabel="Dimensionless time, Jt", ylabel="Logarithmic negativity")
    ax.legend(loc="lower center", bbox_to_anchor=(.5,1.04), frameon=False, ncols=3,
              borderaxespad=0, handlelength=3)
    fig.savefig(out / "trajectories.png", dpi=260)
    plt.close(fig)

    fig, axes = plt.subplots(ncols=2, figsize=(8, 3.18))
    fig.subplots_adjust(left=.075, right=.975, bottom=.19, top=.80, wspace=.28)
    for ax, key, label in zip(axes, ["imbalance", "purity"], ["Occupation imbalance", "Global purity"]):
        style(ax)
        for g, col, ls in [(.2, TEAL, "-"), (4., RUST, (0,(4,1.7)))]:
            t, y = (extract(data, 8, g, field) for field in ("tau", key))
            ax.plot(t, y, color=col, lw=2, ls=ls, label=f"γ/J = {g:g}")
        if key == "imbalance":
            ax.axhline(0, color=SUB, lw=.6)
            ax.set(ylim=(-.5,1.07),yticks=[-.5,0,.5,1])
        else:
            ax.set(ylim=(0,1.04),yticks=[0,.25,.5,.75,1])
        ax.set(xlim=(0,4), xticks=range(5), xlabel="Dimensionless time, Jt")
        ax.set_title(label, loc="left", fontsize=11, fontweight="bold", pad=8)
    axes[1].legend(loc="upper right", frameon=False, handlelength=3)
    fig.savefig(out / "occupation_purity.png", dpi=260)
    plt.close(fig)

    c = data["convergence"]
    x = np.array([r["dt"] for r in c])
    fig, ax = plt.subplots(figsize=(7.7,3.35))
    fig.subplots_adjust(left=.14, right=.954, bottom=.19, top=.84)
    style(ax)
    for key, color, mark, label in [
            ("max_state_error",TEAL,"o","Density matrix (Frobenius norm)"),
            ("max_log_negativity_error",VIOLET,"s","Logarithmic negativity")]:
        ax.loglog(x,[r[key] for r in c],marker=mark, lw=2, color=color, label=label)
    ax.set_xticks(x, [str(v) for v in x])
    ax.minorticks_off()
    ax.set(xlabel="Splitting step, h", ylabel="Maximum absolute error")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.01),ncols=2,frameon=False,fontsize=9.5)
    fig.savefig(out / "convergence.png", dpi=260)
    plt.close(fig)
