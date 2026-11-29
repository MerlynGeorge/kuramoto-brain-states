"""
plot_sweep.py plots the results collected by sweep.sh (file sweep.dat):
  (a) the time-averaged order parameter r versus K/K_c, with the large-N
      theoretical curve for a Gaussian frequency distribution, and
  (b) the standard deviation of r(t) (how much r fluctuates) versus K/K_c.

USAGE
  python3 plot_sweep.py       (needs numpy & matplotlib: pip3 install numpy matplotlib)
"""
import numpy as np
import matplotlib.pyplot as plt

SIGMA = 1.0                              # must match SIGMA in sweep.sh
KC = SIGMA*np.sqrt(8.0/np.pi)            # critical coupling for a Gaussian g(omega)

def g(w):
    """Gaussian distribution of natural frequencies, mean 0, std SIGMA."""
    return np.exp(-w*w/(2.0*SIGMA**2))/(SIGMA*np.sqrt(2.0*np.pi))

def theory_r(K):
    """Large-N order parameter from the self-consistency equation
         1 = K * Integral_{-pi/2}^{pi/2} cos^2(t) g(K r sin t) dt,
       solved for r by bisection (r = 0 for K <= Kc)."""
    if K <= KC:
        return 0.0
    t = np.linspace(-np.pi/2, np.pi/2, 4001)
    dt = np.diff(t)
    def F(r):
        f = np.cos(t)**2*g(K*r*np.sin(t))
        return K*np.sum(0.5*(f[:-1]+f[1:])*dt) - 1.0
    lo, hi = 1e-6, 1.0
    if F(lo) <= 0.0:
        return 0.0
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if F(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5*(lo+hi)

# Read the sweep results: columns are KRatio, seed, mean_r, std_r
data = np.loadtxt("sweep.dat")
kr_all, mean_all, std_all = data[:, 0], data[:, 2], data[:, 3]
kr_vals = np.unique(kr_all)

r_mean, r_err, s_mean = [], [], []
for k in kr_vals:
    sel = (kr_all == k)
    r_mean.append(mean_all[sel].mean())                       # average over seeds
    r_err.append(mean_all[sel].std(ddof=1) if sel.sum() > 1 else 0.0)  # spread over seeds
    s_mean.append(std_all[sel].mean())

kr_theory = np.linspace(0.0, kr_vals.max()*1.03, 150)
r_theory = [theory_r(k*KC) for k in kr_theory]

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))

ax[0].plot(kr_theory, r_theory, "k-", label="Theory (large N)")
ax[0].errorbar(kr_vals, r_mean, yerr=r_err, fmt="o", color="tab:blue",
               capsize=3, label="Simulation (mean $\\pm$ SD over seeds)")
ax[0].axvline(1.0, color="gray", linestyle="--", linewidth=1)
ax[0].set_xlabel("$K/K_c$")
ax[0].set_ylabel("Time-averaged order parameter $r$")
ax[0].set_title("Synchronization transition")
ax[0].legend()

ax[1].plot(kr_vals, s_mean, "o-", color="tab:red")
ax[1].axvline(1.0, color="gray", linestyle="--", linewidth=1)
ax[1].set_xlabel("$K/K_c$")
ax[1].set_ylabel("Std of $r(t)$ in time")
ax[1].set_title("Fluctuations of $r$")

plt.tight_layout()
plt.savefig("sweep_plot.png", dpi=150)
print("Wrote sweep_plot.png")
plt.show()
