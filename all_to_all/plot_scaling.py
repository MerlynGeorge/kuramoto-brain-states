"""
plot_scaling.py plots the scalability results of scale.sl.

USAGE
  python3 plot_scaling.py scale_<jobid>.out     (needs numpy & matplotlib)

The input lines have the form  LABEL P N run_time communication_time,
with LABEL = STRONG_BIG, STRONG_SMALL or WEAK. Run times of repeated runs
are averaged; the error bars show the run-to-run spread of the repeats
(only a few repeats, so they are rough).
  Strong scaling: speedup S(P) = T(1)/T(P), efficiency E(P) = S(P)/P.
  Weak scaling:   efficiency E(P) = T(1)/T(P)  (work per rank is fixed).
"""
import sys
import numpy as np
import matplotlib.pyplot as plt

LABELS = ["STRONG_BIG", "STRONG_SMALL", "WEAK"]
NAMES = {"STRONG_BIG": "Strong scaling (N = 4,000,000)",
         "STRONG_SMALL": "Strong scaling (N = 200,000)",
         "WEAK": "Weak scaling (250,000 per rank)"}

if len(sys.argv) != 2:
    sys.exit("usage: python3 plot_scaling.py scale_<jobid>.out")

# Collect the repeated measurements: runs[label][P] = list of (N, cpu, comt)
runs = {lab: {} for lab in LABELS}
for line in open(sys.argv[1]):
    f = line.split()
    if len(f) == 5 and f[0] in runs:
        P, N, cpu, comt = int(f[1]), int(f[2]), float(f[3]), float(f[4])
        runs[f[0]].setdefault(P, []).append((N, cpu, comt))

if not any(runs[lab] for lab in LABELS):
    sys.exit("No STRONG_BIG / STRONG_SMALL / WEAK lines found in " + sys.argv[1] +
             ".\nOpen the file (e.g. 'head -40 " + sys.argv[1] + "') and look for error messages: "
             "the job may have failed, or the executable may be an old build without the SCALING output line.")

res = {}   # res[label] = arrays of P, mean time, std time, mean comm time, N
print("%-13s %3s %10s %9s %9s %8s %9s %10s" %
      ("study", "P", "N", "time(s)", "std(s)", "speedup", "effic.", "comm share"))
for lab in LABELS:
    if not runs[lab]:
        continue
    Ps = sorted(runs[lab])
    T = np.array([np.mean([x[1] for x in runs[lab][p]]) for p in Ps])
    sT = np.array([np.std([x[1] for x in runs[lab][p]]) for p in Ps])
    C = np.array([np.mean([x[2] for x in runs[lab][p]]) for p in Ps])
    Ns = [runs[lab][p][0][0] for p in Ps]
    Ps = np.array(Ps)
    if lab == "WEAK":
        speed = T[0]/T*Ps          # scaled speedup
        eff = T[0]/T
    else:
        speed = T[0]/T
        eff = speed/Ps
    # Relative error of T(1)/T(P) from the run-to-run spread of the repeats
    rel = np.sqrt((sT[0]/T[0])**2 + (sT/T)**2)
    rel[0] = 0.0                      # P = 1 is the reference
    res[lab] = (Ps, T, C, speed, eff, speed*rel, eff*rel)
    for i, p in enumerate(Ps):
        print("%-13s %3d %10d %9.4f %9.4f %8.2f %9.3f %9.1f%%" %
              (lab, p, Ns[i], T[i], sT[i], speed[i], eff[i], 100*C[i]/T[i]))

fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
for lab in res:
    Ps, T, C, speed, eff, dspeed, deff = res[lab]
    ax[0].errorbar(Ps, speed, yerr=dspeed, fmt="o-", capsize=3, label=NAMES[lab])
    ax[1].errorbar(Ps, eff, yerr=deff, fmt="o-", capsize=3, label=NAMES[lab])
    ax[2].plot(Ps, 100*C/T, "o-", label=NAMES[lab])
Pmax = max(max(res[lab][0]) for lab in res)
ax[0].plot([1, Pmax], [1, Pmax], "k--", linewidth=1, label="Ideal")
ax[0].set_ylabel("Speedup")
ax[0].set_title("Speedup")
ax[1].axhline(1.0, color="k", linestyle="--", linewidth=1)
ax[1].set_ylim(0.0, 1.05)        # start at 0 so that small drops are not exaggerated
ax[1].set_ylabel("Parallel efficiency")
ax[1].set_title("Parallel efficiency")
ax[2].set_ylabel("Communication time / run time (%)")
ax[2].set_title("Share of time in MPI_Allreduce")
for a in ax:
    a.set_xlabel("Number of MPI ranks, P")
    a.set_xscale("log", base=2)
    a.set_xticks(sorted(set(sum([list(res[lab][0]) for lab in res], []))))
    a.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    a.legend(fontsize=8)
plt.tight_layout()
plt.savefig("scaling_plot.png", dpi=150)
print("Wrote scaling_plot.png")
plt.show()
