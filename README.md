# Gradient Vol-II 2027 Article Simulation Code

Code for the two figures in the article *Beyond the Bulk Average: Why Bigger Omics Cohorts Can Miss What Single-Cell Data Exposes*.

**All data are simulated.** No patient, donor or experimental data are used. The simulations illustrate two statistical problems; they do not prove how often these occur in real studies.

## What this shows

1. **A bulk average can mislead.** Expression falls in every cell group, yet the average rises because the mix of cells changes.
2. **Cells from one donor are not independent replicates.** Testing cell by cell can produce many false positives.

## Repository contents

| File | Description |
|---|---|
| `Figures_for_Gradient_2027.py` | Runs both simulations and saves the figures |
| `Figure-1_Composition.png` | Figure 1 (300 DPI, black and white) |
| `Figure-2_Pseudoreplication.png` | Figure 2 (300 DPI, black and white) |
| `README.md` | This file |

## How to run

```bash
pip install numpy scipy matplotlib
python Figures_for_Gradient_2027.py
```

The script writes the two PNG files to the current folder, overwriting any with the same names, and prints the summary numbers.

Tested with Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1 and Matplotlib 3.11.2. The random seed is fixed at 42. Other library versions may give slightly different numbers.

## Count model

Counts follow a negative binomial distribution, generated as a gamma–Poisson mixture:

```text
λ ~ Gamma(shape = θ, scale = μ / θ)
count ~ Poisson(λ)
```

This gives mean μ and variance μ + φμ², where φ = 1/θ is the overdispersion parameter used in the article and θ is the inverse-dispersion / shape parameter used in the simulation helper. Larger φ (smaller θ) means more variation between cells. No extra zero-inflation is added.

## Simulation 1: Composition Change

One gene, two samples of 10,000 cells each, φ = 0.5 (θ = 2).

| Sample | Immune cells | Immune μ | Other-cell μ | Expected bulk mean |
|---|---|---|---|---|
| Healthy | 10% | 10 | 2 | 2.8 |
| Disease | 60% | 9 | 1 | 5.8 |

The "bulk mean" is the average count over all cells. This is a simplification: it does not model real bulk RNA-seq library preparation or sequencing.

**Result**

| Mean counts | Healthy | Disease |
|---|---|---|
| Immune cells | 9.92 | 8.96 |
| Other cells | 2.02 | 0.97 |
| All cells (bulk) | 2.81 | 5.77 |

![Figure 1](Figure-1_Composition.png)

*Both cell groups fall, while the bulk average rises.*

## Simulation 2: Pseudoreplication

2,000 independent genes. For each gene:

- two groups with **no true difference**
- 4 donors per group, 200 cells per donor
- donor mean = `2 * LogNormal(0, 0.3)`
- cell counts negative binomial around the donor mean, φ = 1.0 (θ = 1)

Donors and their means are drawn afresh for every gene.

Two analyses are compared:

| Analysis | Unit of observation | Test |
|---|---|---|
| Cell-level | Cell (800 per group) | Mann–Whitney U on raw counts |
| Pseudobulk | Donor (4 per group) | Welch's t-test on `log(1 + donor mean count)` |

Since there is no true group difference, every p < 0.05 is a false positive. A well-calibrated test should give about 5%.

**Result**

| Donor spread (`SD`) | Cell-level | Pseudobulk |
|---|---|---|
| 0.3 (used in the figure) | 49.7% | 4.7% |
| 0.0 (no donor differences) | 4.9% | 4.2% |

With no differences between donors, the cell-level test behaves as expected. The inflation comes from ignoring variation between donors.

![Figure 2](Figure-2_Pseudoreplication.png)

*p-value histograms. The dashed line marks the expected count per bin if p-values are uniform.*

## Try it yourself

Edit these values in `Figures_for_Gradient_2027.py`:

| Parameter | Meaning | Default |
|---|---|---|
| `design` | Immune share and group means in Simulation 1 | see above |
| `SD` | Spread between donors (log scale) | 0.3 |
| `DONORS` | Donors per group | 4 |
| `CELLS` | Cells per donor | 200 |
| `GENES` | Number of simulated genes | 2000 |

Changing `SD = 0.3` to `SD = 0.0` reproduces the second row of the results table.

## Limitations

- Parameters were chosen for illustration and were not fitted to real data.
- Genes are simulated independently; real genes are correlated.
- There are no batch effects, cell types, library-size differences or capture losses modelled separately.
- Every donor contributes the same number of cells.
- Only two analyses are compared. Mixed-effects models and dedicated count-based pseudobulk tools are not tested.
- Only false positives are measured, not statistical power.

## Background reading

1. Squair, J. W., et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*, 12, 5692. [DOI](https://doi.org/10.1038/s41467-021-25960-2)
2. Svensson, V. (2020). Droplet scRNA-seq is not zero-inflated. *Nature Biotechnology*, 38, 147–150. [DOI](https://doi.org/10.1038/s41587-019-0379-5)

---

## Author

**Anubrajo Ghosh**<br>
Postgraduate and Research Department of Microbiology<br>
St. Xavier’s College (Autonomous), Kolkata  

