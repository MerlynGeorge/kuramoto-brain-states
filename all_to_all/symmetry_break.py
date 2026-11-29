"""
symmetry_break.py runs ./kuramoto for many seeds at fixed K/Kc and plots the
final order parameter r and the final mean phase psi of every run.

What to expect: the equation of motion is unchanged if every phase is shifted
by the same angle, so no direction on the circle is special. Above K_c the
oscillators nevertheless lock around ONE direction, chosen by the random
starting phases. So r is about the same in every run, while psi is spread
around the whole circle: the rotation symmetry is broken spontaneously, and
a different seed breaks it in a different direction.

USAGE (after gcc -O -o kuramoto kuramoto.c -lm)
    python3 symmetry_break.py            K/Kc = 1.5, 60 seeds
    python3 symmetry_break.py 2.5 100    K/Kc = 2.5, 100 seeds
Output: results/fig_symmetry_breaking.png
"""
import os, sys, subprocess, tempfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KR = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
NSEEDS = int(sys.argv[2]) if len(sys.argv) > 2 else 60
N, SIGMA, DT, STEPS, AVG = 1000, 1.0, 0.05, 1200, 4

exe = os.path.abspath("kuramoto")
if not os.path.exists(exe):
    sys.exit("Cannot find ./kuramoto. Compile it first: gcc -O -o kuramoto kuramoto.c -lm")
os.makedirs("results", exist_ok=True)

r_end, psi_end = [], []
with tempfile.TemporaryDirectory() as tmp:       # your own kuramoto.in is untouched
    for k in range(NSEEDS):
        seed = 1000 + 7919 * k                   # any distinct seeds in (0, 2^31 - 1)
        with open(os.path.join(tmp, "kuramoto.in"), "w") as f:
            f.write("%d\n%g\n%g\n%g\n%d\n%d\n%d\n" % (N, SIGMA, KR, DT, STEPS, AVG, seed))
        out = subprocess.run([exe], cwd=tmp, capture_output=True, text=True).stdout
        rows = [l.split() for l in out.splitlines()
                if l.startswith(" ") and l.split()[0].replace(".", "", 1).isdigit()]
        r_end.append(float(rows[-1][1]))         # last printed line: t, r, psi
        psi_end.append(float(rows[-1][2]))
r_end, psi_end = np.array(r_end), np.array(psi_end)

fig = plt.figure(figsize=(9, 4.4))
ax = fig.add_subplot(1, 2, 1, projection="polar")
ax.scatter(psi_end, r_end, s=18, color="#1b9e77", alpha=0.8)
ax.set_ylim(0, 1)
ax.set_title("Final (psi, r), one dot per seed", fontsize=9)

ax2 = fig.add_subplot(1, 2, 2)
ax2.hist(psi_end, bins=12, range=(-np.pi, np.pi), color="#1b9e77", alpha=0.9)
ax2.set_xticks([-np.pi, 0, np.pi])
ax2.set_xticklabels([r"$-\pi$", "0", r"$\pi$"])
ax2.set_xlabel("final mean phase psi")
ax2.set_ylabel("number of seeds")
ax2.set_title("r = %.3f +/- %.3f;  psi spread over the circle" % (r_end.mean(), r_end.std()),
              fontsize=9)
ax2.spines[["top", "right"]].set_visible(False)
fig.suptitle("Spontaneous symmetry breaking, K/Kc = %g, N = %d, %d seeds" % (KR, N, NSEEDS),
             fontsize=10)
fig.tight_layout()
fig.savefig("results/fig_symmetry_breaking.png", dpi=160)
print("r mean %.4f, std %.4f; mean resultant length of psi = %.3f (0 means uniform)"
      % (r_end.mean(), r_end.std(), abs(np.exp(1j * psi_end).mean())))
