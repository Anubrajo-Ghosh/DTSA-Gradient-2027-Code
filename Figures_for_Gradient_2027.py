"""Figures for 'Beyond the Bulk Average'. All data are simulated.
Run:  pip install numpy scipy matplotlib
      python Figures_for_Gradient_2027.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

rng = np.random.default_rng(42)
plt.rcParams.update({"font.family": "serif", "font.size": 10})

def nb_counts(mean, theta, size):
    """Negative binomial as a Gamma-Poisson mixture: Var = mu + mu^2/theta."""
    return rng.poisson(rng.gamma(theta, np.asarray(mean) / theta, size))

# ---------- Figure 1: the average rises although both cell types fall ----------
N = 10_000
# (share of immune cells, immune mean, other-cell mean)
design = {"Healthy": (0.10, 10, 2), "Disease": (0.60, 9, 1)}
res = {}
for name, (frac, mu_imm, mu_other) in design.items():
    n_imm = int(N * frac)
    immune = nb_counts(mu_imm, 2, n_imm)
    other = nb_counts(mu_other, 2, N - n_imm)
    res[name] = [immune.mean(), other.mean(), np.r_[immune, other].mean()]

fig, axes = plt.subplots(1, 3, figsize=(6.5, 2.8), sharey=True)
for i, (ax, title) in enumerate(zip(axes, ["Immune cells", "Other cells",
                                           "Bulk average"])):
    vals = [res["Healthy"][i], res["Disease"][i]]
    ax.bar(["Healthy", "Disease"], vals, color=["0.75", "white"],
           edgecolor="black")
    ax.set_title(title, fontsize=10)
    for j, v in enumerate(vals):
        ax.text(j, v + 0.15, f"{v:.1f}", ha="center")
axes[0].set_ylabel("Mean counts per cell (one gene)")
axes[0].set_ylim(0, 12)
fig.tight_layout()
fig.savefig("Figure-1_Composition.png", dpi=300)
print("Fig 1 (immune, other, bulk):", {k: np.round(v, 2) for k, v in res.items()})

# ---------- Figure 2: cells are not independent replicates ----------
GENES, DONORS, CELLS = 2000, 4, 200   # donors per group, cells per donor
SD = 0.3                              # donor-to-donor spread (log scale)
p_cell, p_pseudo = [], []
for _ in range(GENES):
    groups = []
    for _g in range(2):               # NO true difference between groups
        donor_mu = 2 * rng.lognormal(0, SD, DONORS)
        groups.append(nb_counts(donor_mu[:, None], 1, (DONORS, CELLS)))
    a, b = groups
    p_cell.append(stats.mannwhitneyu(a.ravel(), b.ravel()).pvalue)
    p_pseudo.append(stats.ttest_ind(np.log1p(a.mean(1)), np.log1p(b.mean(1)),
                                    equal_var=False).pvalue)

fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.8), sharey=True)
for ax, p, title in zip(axes, [p_cell, p_pseudo],
                        ["Cell-level test", "Pseudobulk test"]):
    p = np.array(p)
    ax.hist(p, bins=np.linspace(0, 1, 21), color="0.6", edgecolor="black")
    ax.axhline(GENES / 20, ls="--", color="black")
    rate = (p < 0.05).mean()
    ax.set_title(f"{title}\nfalse positives: {rate:.1%}", fontsize=10)
    ax.set_xlabel("p-value")
    print(title, rate)
axes[0].set_ylabel("Number of simulated genes")
fig.tight_layout()
fig.savefig("Figure-2_Pseudoreplication.png", dpi=300)
