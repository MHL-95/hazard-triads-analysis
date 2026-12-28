# Hazard triads as a structural unit for screening systemic climate risk

Data and code for ERL-125460, by Meng-Hui Lin and Ching-Pin Tung.

This folder contains the analysis code and documentation. The companion reproduction archive on Zenodo ([10.5281/zenodo.25716364](https://doi.org/10.5281/zenodo.25716364)) contains the input data, saved simulations and outputs. To run the analysis, download the archive and use it as the project root.

## Files

| Path | Contents |
|---|---|
| `data/raw/` | Node and edge workbooks compiled from the 2025 UNDRR–ISC Hazard Information Profiles |
| `data/processed/` | CSV exports of the 244 nodes and 1,857 directed edges |
| `R/` | Analysis, sampling and plotting scripts |
| `outputs/cache/` | Saved null counts and MCMC draws |
| `outputs/tables/` | Supplementary Data S1–S3, SI Tables S1–S3, figure source data and analysis workbooks |
| `outputs/figures/` | Main-text Figures 3–5 and SI Figures S1–S4 |
| `outputs/reciprocity/` | Diagnostics and summaries for Deg+Rec and Deg+Mix+Rec |

See the [codebook](docs/codebook.md) for input fields and [null models](docs/null_models.md) for model constraints and sampling settings.

## Reproduce the results

Set up the R environment in `environment.yml`, then run this command from the project root:

```sh
Rscript R/50_run_all.R
```

Use the supplied caches to reproduce the reported estimates. To rebuild and verify `outputs/tables/Supplementary_Data_S3.xlsx` after running the analysis:

```sh
Rscript R/45_supplementary_data_s3.R --verify-submission
```

In Data S3, sheet prefixes S4–S10 match the SI tables. Note3 and Note4 match the SI notes. The relay sheets give `q_bh_tl10` for the 10-test family.

Main-text Figures 1 and 2 are PowerPoint schematics. `R/42_manuscript_figures.R` draws Figures 3–5. `R/47_si_figures.R` draws SI Figures S1–S4.

## Source

The authors extracted hazard entries and documented links from the [2025 UNDRR–ISC Hazard Information Profiles](https://www.preventionweb.net/drr-glossary/hips) and recoded them as a directed network. PreventionWeb lists the HIPs under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
