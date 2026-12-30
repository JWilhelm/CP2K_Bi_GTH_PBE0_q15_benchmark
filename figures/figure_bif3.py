"""figure_bif3.py: PBE0 equation of state of BiF3, GTH-PBE0-q15 with all numbers against all electrons (FHI-aims). E = E_PBE(large basis) + [E_PBE0 - E_PBE](medium basis)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom", "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
S = np.array([.97, .985, 1, 1.015, 1.03]); H = 27.211386245988; a0 = 200 * 2.827136  # pm
D = {"FHI-aims, all electrons": ([-617313.34426409, -617313.63831133, -617313.82024011, -617313.90629202, -617313.91059782], [-617313.75446211 + 617313.22161124, -617314.10236497 + 617313.71742322, -617314.06810667 + 617313.82412857]),
     "CP2K, GTH-PBE0-q15 with this pull request": (H * np.array([-144.32456727842555, -144.33594285345259, -144.34314202877238, -144.34676793969061, -144.34734820903626]), H * np.array([-143.95322277844056 + 144.31830823215009, -143.96594893610683 + 144.33684491050298, -143.96462689698944 + 144.34100813856719]))}
fig, ax = plt.subplots(figsize=(4.4, 3.0))
for (n, (e, d)), c, m in zip(D.items(), ("black", "tab:red"), ("o", "s")):
    x = S ** -2. - 1; y = 1000 * (np.array(e) + np.polyval(np.polyfit(x[[0, 2, 4]], d, 2), x)); p = np.polyfit(x, y, 3); g = np.linspace(.965, 1.035, 40001); q = np.polyval(p, g ** -2. - 1); i = q.argmin(); print(n, "a =", round(a0 * g[i], 4))
    ax.plot(a0 * g, q - q[i], color=c, lw=1.2, ls="-" if m == "o" else "--"); ax.plot(a0 * S, y - q[i], m, color=c, mfc=c if m == "o" else "white", ms=5, label=n)
ax.set_xlabel("Lattice constant $a$ of BiF$_3$ (pm)"); ax.set_ylabel("PBE0 total energy per BiF$_3$ (meV),\nminimum of each curve = 0")
ax.xaxis.set_major_locator(MultipleLocator(10)); ax.xaxis.set_minor_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(100)); ax.yaxis.set_minor_locator(MultipleLocator(20)); ax.set_axisbelow(True); ax.grid(True, color="0.85", lw=.5)
ax.legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, fontsize=8, loc="upper right"); fig.tight_layout(); fig.savefig("fig_bif3.png", dpi=200)
