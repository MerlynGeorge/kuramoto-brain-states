"""
plot_conditions.py makes the figures & the animation for the six conditions.
Python is used only for visualization; all the physics is computed by kuramoto.c.

USAGE (after ./run_conditions.sh has created the conditions/ folder)
    python3 plot_conditions.py            figures + animation
    python3 plot_conditions.py --no-anim  figures only (fast)

OUTPUT (in results/)
    fig_r_vs_time.png      r(t) for the six conditions
    fig_phase_hist.png     histogram of the phases at the end of each run
    anim_conditions.gif    the oscillators on the unit circle, all six conditions
    anim_conditions.mp4    the same, if ffmpeg is installed

All state names are loose analogues of reported brain-state patterns, not
claims that the model reproduces those states (see README).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FPS = 10   # frames per second of the GIF/MP4; lower is slower (was 20)
from matplotlib import animation

# name used in file names, K/Kc, panel title
CONDITIONS = [
    ("1_incoherent",   0.5,  "Incoherent limit"),
    ("2_critical",     1.0,  "Critical point"),
    ("3_nearcritical", 1.15, "Near-critical\n(psychedelic-motivated)"),
    ("4_moderate",     1.5,  "Moderate synchrony\n(waking-motivated)"),
    ("5_high",         2.5,  "High synchrony\n(meditation-motivated*)"),
    ("6_hypersync",    5.0,  "Hypersynchronous limit\n(seizure-like)"),
]
FOOT = ("*Meditation findings are mixed (gamma synchrony vs. criticality results); "
        "all labels are loose analogues.")
COLORS = ["#7f7f7f", "#d95f02", "#7570b3", "#1b9e77", "#2166ac", "#a6191f"]

IN_DIR, OUT_DIR = "conditions", "results"
os.makedirs(OUT_DIR, exist_ok=True)


def load_snapshots(name):
    """Returns t (nsnap,) and theta (nsnap, N)."""
    d = np.loadtxt(os.path.join(IN_DIR, "snap_%s.dat" % name))
    return d[:, 0], d[:, 1:]


def order_parameter(theta):
    """r & psi for every snapshot (rows of theta)."""
    z = np.exp(1j * theta).mean(axis=1)
    return np.abs(z), np.angle(z)


def check_inputs():
    for name, _, _ in CONDITIONS:
        p = os.path.join(IN_DIR, "snap_%s.dat" % name)
        if not os.path.exists(p):
            sys.exit("Cannot find %s. Run ./run_conditions.sh first." % p)


def fig_r_vs_time(data):
    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    for (name, kr, title), col in zip(CONDITIONS, COLORS):
        t, th = data[name]
        r, _ = order_parameter(th)
        ax.plot(t, r, color=col, lw=1.6,
                label="K/Kc = %g  %s" % (kr, title.split("\n")[0]))
    ax.set_xlabel("time")
    ax.set_ylabel("order parameter r")
    ax.set_ylim(0, 1.02)
    ax.set_title("Same oscillators, six coupling strengths")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.01, 0.01, FOOT, fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT_DIR, "fig_r_vs_time.png"), dpi=160)
    plt.close(fig)


def fig_phase_hist(data, nbins=24):
    """Phase histogram at the last snapshot, with the Shannon entropy H of the
    histogram (in bits; max = log2(nbins)). This is the entropy of the phase
    DISTRIBUTION, a descriptive number, not a thermodynamic entropy."""
    fig, axes = plt.subplots(2, 3, figsize=(10, 6), sharey=True)
    for ax, (name, kr, title), col in zip(axes.ravel(), CONDITIONS, COLORS):
        t, th = data[name]
        # Phase relative to the mean phase psi, wrapped to [-pi, pi), so a
        # cluster is not cut in two at the 0 / 2 pi edge
        psi = np.angle(np.exp(1j * th[-1]).mean())
        last = np.angle(np.exp(1j * (th[-1] - psi)))
        counts, edges = np.histogram(last, bins=nbins, range=(-np.pi, np.pi))
        p = counts / counts.sum()
        H = -np.sum(p[p > 0] * np.log2(p[p > 0]))
        ax.bar(edges[:-1], p, width=edges[1] - edges[0], align="edge",
               color=col, alpha=0.9)
        ax.set_xlim(-np.pi, np.pi)
        ax.set_xticks([-np.pi, 0, np.pi])
        ax.set_xticklabels([r"$-\pi$", "0", r"$\pi$"])
        ax.set_title("K/Kc = %g\n%s\nH = %.2f bits (max %.2f)"
                     % (kr, title.replace("\n", " "), H, np.log2(nbins)),
                     fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel("fraction of oscillators")
    for ax in axes[1]:
        ax.set_xlabel("phase relative to mean phase")
    fig.text(0.01, 0.005, FOOT, fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    fig.savefig(os.path.join(OUT_DIR, "fig_phase_hist.png"), dpi=160)
    plt.close(fig)


def make_animation(data):
    fig, axes = plt.subplots(2, 3, figsize=(10.5, 7.4))
    circ = np.linspace(0, 2 * np.pi, 200)
    scats, arrows, texts = [], [], []
    for ax, (name, kr, title), col in zip(axes.ravel(), CONDITIONS, COLORS):
        ax.plot(np.cos(circ), np.sin(circ), color="#bbb", lw=0.8)
        ax.set_xlim(-1.25, 1.25)
        ax.set_ylim(-1.55, 1.25)    # room below the circle for the r label
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("K/Kc = %g\n%s" % (kr, title), fontsize=9)
        t, th = data[name]
        sc = ax.scatter(np.cos(th[0]), np.sin(th[0]), s=5, color=col, alpha=0.45)
        ar = ax.annotate("", xy=(0, 0), xytext=(0, 0),
                         arrowprops=dict(arrowstyle="-|>", color="k", lw=2))
        tx = ax.text(0, -1.3, "", ha="center", va="top", fontsize=8)
        scats.append(sc); arrows.append(ar); texts.append(tx)
    ttl = fig.suptitle("", fontsize=10)
    fig.text(0.5, 0.005, FOOT + "  Arrow: order parameter r (length) & mean phase (direction).",
             ha="center", fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))

    nframes = min(len(data[n][0]) for n, _, _ in CONDITIONS)

    def update(f):
        for i, (name, kr, title) in enumerate(CONDITIONS):
            t, th = data[name]
            scats[i].set_offsets(np.c_[np.cos(th[f]), np.sin(th[f])])
            z = np.exp(1j * th[f]).mean()
            arrows[i].xy = (z.real, z.imag)
            texts[i].set_text("r = %.2f" % abs(z))
        ttl.set_text("t = %.1f" % data[CONDITIONS[0][0]][0][f])
        return []

    ani = animation.FuncAnimation(fig, update, frames=nframes, blit=False)
    ani.save(os.path.join(OUT_DIR, "anim_conditions.gif"),
             writer=animation.PillowWriter(fps=FPS), dpi=70)
    if animation.writers.is_available("ffmpeg"):
        ani.save(os.path.join(OUT_DIR, "anim_conditions.mp4"),
                 writer=animation.FFMpegWriter(fps=FPS, bitrate=2500), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    check_inputs()
    data = {n: load_snapshots(n) for n, _, _ in CONDITIONS}
    fig_r_vs_time(data)
    fig_phase_hist(data)
    print("figures done")
    if "--no-anim" not in sys.argv:
        make_animation(data)
        print("animation done")
