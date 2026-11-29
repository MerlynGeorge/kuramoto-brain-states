"""
plot_comm.py makes the figures & the animation for the community model.
Python is used only for visualization; all the physics is computed by
kuramoto_comm.c.

INPUT (folder comm_data/, made by comm.sl on Discovery, or the copy in
the comm_data/ folder that comes with this repo)
    comm_k0.dat, comm_k0.5.dat, comm_k1.dat, comm_k2.dat
        one run per K_out/Kc, same seed & same starting phases; each line
        holds: time, r_c of the 16 communities, psi_c of the 16 communities
    sweep.txt   (optional) RESULT lines of the K_out x NLink sweep

USAGE
    python3 plot_comm.py                  figures + animation
    python3 plot_comm.py --no-anim        figures only (fast)
    python3 plot_comm.py some_folder      read the data from some_folder

OUTPUT (in results/)
    anim_network.gif / .mp4   ring of communities, colored by mean phase
    fig_network_final.png     the same four runs at the last snapshot
    fig_comm_R_vs_time.png    alignment of the community phases vs time
    fig_comm_heatmap.png      alignment vs K_out & # of links (from sweep.txt)
    fig_comm_scaling.png      speedup, efficiency, communication share (from scaling.txt)

HOW TO READ THE NETWORK DRAWING
  Each circle is one community (a stand-in for a brain area), connected to
  its two neighbors on the ring. Its color AND the direction of the line
  inside it show the community's mean phase psi_c; the length of the line
  shows how synchronized the community is by itself (r_c). When the colors
  match around the ring, the communities are in step; a rainbow around the
  ring is a "twisted" state. This is a loose cartoon: the wiring is made
  up, not anatomy.
"""
import os, sys, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FPS = 10   # frames per second of the GIF/MP4; lower is slower (was 20)
from matplotlib import animation
from matplotlib.patches import Circle
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

args = [a for a in sys.argv[1:] if not a.startswith("--")]
IN_DIR = args[0] if args else "comm_data"
OUT_DIR = "results"
os.makedirs(OUT_DIR, exist_ok=True)

# file, K_out/Kc, panel title
RUNS = [("comm_k0.dat",   0.0, "No links between communities"),
        ("comm_k0.5.dat", 0.5, "Weak links"),
        ("comm_k1.dat",   1.0, "Medium links"),
        ("comm_k2.dat",   2.0, "Strong links")]
NLINK_NOTE = "N = 1600 in 16 communities, 50 linked oscillators per community, K_in/Kc = 1.5, same seed in all panels"
CMAP = plt.get_cmap("hsv")          # cyclic: phase 0 and 2 pi get the same color
COLORS = ["#7f7f7f", "#d95f02", "#7570b3", "#1b9e77"]


def load(fname):
    d = np.loadtxt(os.path.join(IN_DIR, fname))
    nc = (d.shape[1] - 1) // 2
    return d[:, 0], d[:, 1:1 + nc], d[:, 1 + nc:]          # t, r_c, psi_c


def align(psi):
    """R_comm(t) = |mean over communities of exp(i psi_c)|, one value per row."""
    return np.abs(np.exp(1j * psi).mean(axis=1))


def check_inputs():
    for f, _, _ in RUNS:
        if not os.path.exists(os.path.join(IN_DIR, f)):
            sys.exit("Cannot find %s/%s. Copy the data folder from Discovery "
                     "(the repo ships a copy in community/comm_data)." % (IN_DIR, f))


def ring_axes(ax, ncomm, kout):
    """Draws the (static) ring: edges & empty node circles. Returns the node
    patches, pointer lines & node positions."""
    ang = np.pi / 2 - 2 * np.pi * np.arange(ncomm) / ncomm   # node 0 at the top, clockwise
    pos = np.c_[np.cos(ang), np.sin(ang)]
    for c in range(ncomm):
        c2 = (c + 1) % ncomm
        ax.plot(*zip(pos[c], pos[c2]), color="#444" if kout > 0 else "#bbb",
                lw=0.6 + 1.4 * min(kout, 2.0) if kout > 0 else 0.8,
                ls="-" if kout > 0 else (0, (2, 3)), zorder=1)
    rad = 0.2
    nodes, ptrs = [], []
    for c in range(ncomm):
        nd = Circle(pos[c], rad, fc="white", ec="#222", lw=1.0, zorder=2)
        ax.add_patch(nd)
        ln, = ax.plot([pos[c][0]] * 2, [pos[c][1]] * 2, color="k", lw=1.8,
                      solid_capstyle="round", zorder=3)
        nodes.append(nd); ptrs.append(ln)
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.55, 1.45)
    ax.set_aspect("equal"); ax.axis("off")
    return nodes, ptrs, pos, rad


def draw_state(nodes, ptrs, pos, rad, rc, psi):
    for c in range(len(nodes)):
        nodes[c].set_facecolor(CMAP((psi[c] % (2 * np.pi)) / (2 * np.pi)))
        x, y = pos[c]
        ptrs[c].set_data([x, x + 0.85 * rad * rc[c] * np.cos(psi[c])],
                         [y, y + 0.85 * rad * rc[c] * np.sin(psi[c])])


def add_wheel(fig):
    cax = fig.add_axes([0.43, 0.105, 0.14, 0.022])
    sm = ScalarMappable(norm=Normalize(0, 2 * np.pi), cmap=CMAP)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([0, np.pi, 2 * np.pi]); cb.set_ticklabels(["0", r"$\pi$", r"$2\pi$"])
    cb.ax.tick_params(labelsize=6)
    cb.set_label("mean phase of a community", fontsize=6.5, labelpad=1)


def fig_network_final(data):
    fig, axes = plt.subplots(1, 4, figsize=(13, 4.6))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.2, wspace=0.05)
    for ax, (f, ko, title) in zip(axes, RUNS):
        t, rc, psi = data[f]
        nodes, ptrs, pos, rad = ring_axes(ax, rc.shape[1], ko)
        draw_state(nodes, ptrs, pos, rad, rc[-1], psi[-1])
        ax.set_title("K_out/Kc = %g\n%s\nR_comm = %.2f at t = %.0f" %
                     (ko, title, align(psi)[-1], t[-1]), fontsize=8.5)
    fig.text(0.5, 0.015, NLINK_NOTE + ". Color & line direction: mean phase of the community; "
             "line length: synchrony inside it.", ha="center", fontsize=6.5, color="#555")
    add_wheel(fig)
    fig.savefig(os.path.join(OUT_DIR, "fig_network_final.png"), dpi=160)
    plt.close(fig)


def fig_R_vs_time(data):
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    for (f, ko, title), col in zip(RUNS, COLORS):
        t, rc, psi = data[f]
        ax.plot(t, align(psi), color=col, lw=1.6, label="K_out/Kc = %g  (%s)" % (ko, title.lower()))
    ax.axhline(0.22, color="#999", ls=":", lw=1)
    ax.text(t[-1], 0.235, "about the value for 16 random phases", ha="right", fontsize=7, color="#666")
    ax.set_xlabel("time"); ax.set_ylabel("R_comm (alignment of community phases)")
    ax.set_ylim(0, 1.02)
    ax.set_title("Same communities & starting phases, four link strengths")
    ax.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.01, 0.01, NLINK_NOTE + ".", fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT_DIR, "fig_comm_R_vs_time.png"), dpi=160)
    plt.close(fig)


def fig_heatmap():
    p = os.path.join(IN_DIR, "sweep.txt")
    if not os.path.exists(p):
        print("no sweep.txt: skipping the heatmap"); return
    d = collections.defaultdict(list)
    for line in open(p):
        f = line.split()
        if len(f) >= 10 and f[3] == "RESULT":     # nl ko seed RESULT KIn KOut r rstd rc Rcomm
            d[(int(f[0]), float(f[1]))].append(float(f[9]))
    nls = sorted({k[0] for k in d}); kos = sorted({k[1] for k in d})
    M = np.array([[np.mean(d[(n, k)]) for k in kos] for n in nls])
    S = np.array([[np.max(d[(n, k)]) - np.min(d[(n, k)]) for k in kos] for n in nls])
    nseed = len(next(iter(d.values())))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
    for ax, A, title, vmax in ((axes[0], M, "R_comm, mean over %d seeds" % nseed, 1.0),
                               (axes[1], S, "Seed-to-seed spread of R_comm (max - min)", 1.0)):
        im = ax.imshow(A, origin="lower", cmap="viridis", vmin=0, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(kos))); ax.set_xticklabels(["%g" % k for k in kos])
        ax.set_yticks(range(len(nls))); ax.set_yticklabels(nls)
        ax.set_xlabel("K_out / Kc  (coupling of one link)")
        ax.set_ylabel("# of linked oscillators per community")
        ax.set_title(title, fontsize=10)
        for i in range(len(nls)):
            for j in range(len(kos)):
                ax.text(j, i, "%.2f" % A[i, j], ha="center", va="center", fontsize=7,
                        color="w" if A[i, j] < 0.6 else "k")
        fig.colorbar(im, ax=ax, fraction=0.046)
    fig.text(0.01, 0.01, "N = 1600 in 16 communities, K_in/Kc = 1.5, t = 200. R_comm about 0.22 means no alignment; "
             "a large spread means that different seeds end in different states (for example aligned vs. twisted).",
             fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT_DIR, "fig_comm_heatmap.png"), dpi=160)
    plt.close(fig)


def fig_scaling():
    """Strong scaling of the community program from scaling.txt (SCALING lines:
    ranks, N, run time, communication time). Speedup & efficiency use the mean
    run time of the repeats on 1 rank as the baseline."""
    p = os.path.join(IN_DIR, "scaling.txt")
    if not os.path.exists(p):
        print("no scaling.txt: skipping the scaling figure"); return
    d = collections.defaultdict(list)
    for line in open(p):
        f = line.split()
        if len(f) == 5 and f[0] == "SCALING":
            d[int(f[1])].append((float(f[3]), float(f[4])))
            n = int(f[2])
    if 1 not in d:
        print("scaling.txt has no 1-rank runs: skipping the scaling figure"); return
    ps = sorted(d)
    t1 = np.mean([x[0] for x in d[1]])
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4))
    # speedup
    ax = axes[0]
    ax.plot(ps, ps, color="#999", ls="--", lw=1, label="ideal")
    for q in ps:
        ax.scatter([q] * len(d[q]), [t1 / x[0] for x in d[q]], s=14, color="#1b9e77", alpha=0.6)
    ax.plot(ps, [t1 / np.mean([x[0] for x in d[q]]) for q in ps], color="#1b9e77", lw=1.6, label="mean of repeats")
    ax.set_xlabel("# of MPI ranks"); ax.set_ylabel("speedup"); ax.set_title("Speedup")
    ax.legend(frameon=False, fontsize=8)
    # efficiency
    ax = axes[1]
    for q in ps:
        ax.scatter([q] * len(d[q]), [t1 / x[0] / q for x in d[q]], s=14, color="#7570b3", alpha=0.6)
    ax.plot(ps, [t1 / np.mean([x[0] for x in d[q]]) / q for q in ps], color="#7570b3", lw=1.6)
    ax.axhline(1, color="#999", ls="--", lw=1)
    ax.set_ylim(0, 1.1); ax.set_xlabel("# of MPI ranks"); ax.set_ylabel("efficiency = speedup / ranks")
    ax.set_title("Efficiency")
    # communication share
    ax = axes[2]
    for q in ps:
        ax.scatter([q] * len(d[q]), [100 * x[1] / x[0] for x in d[q]], s=14, color="#d95f02", alpha=0.6)
    ax.plot(ps, [100 * np.mean([x[1] / x[0] for x in d[q]]) for q in ps], color="#d95f02", lw=1.6)
    ax.set_ylim(bottom=0); ax.set_xlabel("# of MPI ranks"); ax.set_ylabel("communication time / run time (%)")
    ax.set_title("Communication share")
    for ax in axes:
        ax.set_xscale("log", base=2); ax.set_xticks(ps); ax.set_xticklabels(ps)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Community model, strong scaling: N = %d, %d repeats per point (dots), one node" %
                 (n, len(d[1])), fontsize=10)
    fig.text(0.01, 0.01, "Communication time is measured on rank 0 and includes waiting for the neighbor ranks. "
             "Baseline: mean run time on 1 rank.", fontsize=6.5, color="#555")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(OUT_DIR, "fig_comm_scaling.png"), dpi=160)
    plt.close(fig)


def make_animation(data):
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 8.6))
    panels = []
    for ax, (f, ko, title) in zip(axes.ravel(), RUNS):
        t, rc, psi = data[f]
        nodes, ptrs, pos, rad = ring_axes(ax, rc.shape[1], ko)
        ax.set_title("K_out/Kc = %g  (%s)" % (ko, title.lower()), fontsize=9)
        txt = ax.text(0, -1.5, "", ha="center", va="top", fontsize=8)
        panels.append((nodes, ptrs, pos, rad, rc, psi, txt))
    ttl = fig.suptitle("", fontsize=10)
    fig.text(0.5, 0.012, NLINK_NOTE, ha="center", fontsize=6.5, color="#555")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.9, bottom=0.12, wspace=0.05, hspace=0.12)
    add_wheel(fig)
    t = data[RUNS[0][0]][0]
    nframes = min(len(data[f][0]) for f, _, _ in RUNS)

    def update(i):
        for nodes, ptrs, pos, rad, rc, psi, txt in panels:
            draw_state(nodes, ptrs, pos, rad, rc[i], psi[i])
            txt.set_text("R_comm = %.2f" % abs(np.exp(1j * psi[i]).mean()))
        ttl.set_text("t = %.1f" % t[i])
        return []

    ani = animation.FuncAnimation(fig, update, frames=nframes, blit=False)
    ani.save(os.path.join(OUT_DIR, "anim_network.gif"), writer=animation.PillowWriter(fps=FPS), dpi=70)
    if animation.writers.is_available("ffmpeg"):
        ani.save(os.path.join(OUT_DIR, "anim_network.mp4"),
                 writer=animation.FFMpegWriter(fps=FPS, bitrate=2000), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    check_inputs()
    data = {f: load(f) for f, _, _ in RUNS}
    fig_network_final(data)
    fig_R_vs_time(data)
    fig_heatmap()
    fig_scaling()
    print("figures done")
    if "--no-anim" not in sys.argv:
        make_animation(data)
        print("animation done")
