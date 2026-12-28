# Null models

## Model labels

The manuscript uses the labels below. Some workbooks retain the analysis codes.

| Label | Code | Fixed constraints |
|---|---|---|
| Deg | A | Each node's in-degree and out-degree |
| Deg+Mix | N3 | In-degree, out-degree and global directed domain mixing |
| Deg+Rec | C | In-degree, out-degree and each node's mutual degree |
| Deg+Mix+Rec | D | In-degree, out-degree, mutual degree and global directed domain mixing |
| NodeDom | B | Each node's incoming and outgoing degrees by domain |

Deg, Deg+Mix, Deg+Rec and Deg+Mix+Rec form the 2 × 2 design. NodeDom is a separate benchmark. Its node-level domain constraints also fix global mixing.

## Sampling and checks

Deg+Rec and Deg+Mix+Rec sample labelled, simple directed graphs. The C++ kernel switches asymmetric arcs and mutual dyads in separate pools. Joint rematching moves can change both pools in one step. The targeted joint move offsets changes to directed domain counts in one pool with changes in the other. It uses a Metropolis–Hastings correction for unequal forward and reverse proposal probabilities.

Rejected proposals count as self-transitions. Each retained graph is checked for loops, duplicate edges and the applicable degree and mixing constraints. The full joint rematching move gives every admissible state positive proposal probability. The chain diagnostics assess practical mixing.

| Run | Chains per model | Warm-up proposals | Proposals between draws | Draws per chain |
|---|---:|---:|---:|---:|
| C production | 4 | 2,000,000 | 50,000 | 2,500 |
| D production | 4 | 2,000,000 | 100,000 | 2,500 |
| Independent validation | 4 | 5,000,000 | 100,000 | 250 |

The base seed is 20250920. Each chain archive records its seed and starting graph. Deg+Mix+Rec retains one draw every 100,000 proposals, as listed above.

## Statistical comparisons

O/E divides the observed count by the null mean. The z-score scales the difference by the null standard deviation. Two-sided empirical p-values use the plus-one correction, counting draws at least as far from the null mean as the observed value. Saved MCMC draws are dependent.

The primary class adjustment uses Benjamini–Hochberg across 13 connected classes. An adjustment across all 16 classes is reported for sensitivity. Joint domain comparisons use 512 cells. D also reports a sensitivity adjustment across 288 cells that pass the mixing feasibility check.

## Reproduce

Use the archived chains to regenerate the manuscript summaries and diagnostics:

```sh
Rscript R/39b_reciprocity_report.R
```

For fresh chains, run from the project root on a separate copy. Exact restart information is in the saved chain metadata.

```sh
WAVE2_MODE=pilot WAVE2_BURN=400000 WAVE2_THIN=20000 WAVE2_DRAWS=200 Rscript R/39_reciprocity_null_ensembles.R
WAVE2_MODE=production WAVE2_MODELS=C WAVE2_THIN=50000 Rscript R/39_reciprocity_null_ensembles.R
WAVE2_MODE=production WAVE2_MODELS=D WAVE2_THIN=100000 Rscript R/39_reciprocity_null_ensembles.R
WAVE2_MODE=validation WAVE2_BURN=5000000 WAVE2_THIN=100000 WAVE2_DRAWS=250 Rscript R/39_reciprocity_null_ensembles.R
```

In `outputs/tables/`, results for A and B are in `deg_nodedom_10000.xlsx`. N3 results are in `domain_mixing_10000.xlsx`. C and D results are in `reciprocity_null_ensembles.xlsx`.
