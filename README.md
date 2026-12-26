# kMD: k-modified discrete distributions

Data and R code for the paper

> Conceição, K.S.; Garcia, M.A.; Carvalho, S.O.; Andrade, M.G.; Lachos, V.H.;
> Ravishanker, N. *Modeling Count Data by k-Modified Distributions*.
> *Applied Sciences* (MDPI), manuscript applsci-4781373, revised version, 2026.

The scripts reproduce the simulation studies (Section 4 and Appendices D–F),
the four applications (Section 5) and the checks of the tables printed in the
paper. Section, table and figure numbers below refer to the revised version.

## Requirements

- R ≥ 4.5.
- Base R only. `simulations/study4_kMNB_unobserved_k.R` also uses the
  `parallel` package, which ships with R.

All scripts are run **from the root of the repository**, for example

```sh
Rscript tests/test_tables.R
Rscript examples/example1_kMP_UTI.R
```

Every script reads its data from `data/` and writes its results (tables in CSV,
`.rds` files and EPS/PNG figures) to `output/`, which is created if needed.
No script changes the working directory or uses absolute paths.

## Repository structure

```
R/             functions for the k-MP and k-MNB distributions
data/          the data sets analysed in the paper
figures/       illustrative figures of Section 1
examples/      the applications of Section 5
simulations/   the simulation studies of Section 4 and their figures
tests/         reproducibility test of Tables 9, 11, 13 and 15
output/        results of the runs used in the revised paper
```

### `R/` – functions

| File | Contents |
|---|---|
| `kmd_poisson.R` | p.m.f. and random generation of the k-modified Poisson (k-MP) distribution, log-likelihood, score and observed information, ML fit for a fixed `k` (closed-form ω, numerical μ), profile log-likelihood in `k`, measures Ed, KL and SKL (Section 3). |
| `profile_interval.R` | Profile likelihood interval for `p` at a given `k`, for any baseline p.m.f. (Section 3). |
| `kmd_negbin.R` | The same for the k-modified negative binomial (k-MNB) distribution, `dnbinom(y, size = phi, mu = mu)` (Appendix C). |

The scripts load only the function definitions of these files. The examples at
the end of each file are inside `if (FALSE) { ... }` and are meant to be run
line by line.

### `figures/`

| Script | Paper | Contents |
|---|---|---|
| `fig1_bimodal.R` | Figure 1 | Frequency distribution of an artificial bimodal count data set, with a value `k` between the modes whose frequency is lower than expected. |

### `examples/` – applications (Section 5)

| Script | Paper | Contents |
|---|---|---|
| `example1_kMP_UTI.R` | Section 5.1, Tables 8–9 | k-MP fits for every candidate `k`, Wald and Bonferroni-adjusted intervals for `p`, Ed, KL and SKL. |
| `example2_kMG_USDBRL.R` | Section 5.2, Tables 10–11, Figures 7–9 | Builds the runs from the raw USD/BRL series, k-MG fits, Markov-chain reading of the 0-MG distribution and Wald–Wolfowitz runs test. The separate sub-periods are in `example2_subperiods.R`. |
| `example2_zero_returns.R` | Section 5.2 | Sensitivity of Example 2 to the treatment of the seven days with zero return: adjusted likelihood ratio test and bootstrap *p*-values (`example2_zero_returns.csv`), and all 128 assignments of these days to negative or positive returns (`example2_zero_returns_all.csv`). |
| `example2_subperiods.R` | Section 5.2 | Transition probabilities of the signs of the returns in three separate sub-periods (`example2_subperiods.csv`) and likelihood ratio tests of their equality (`example2_homogeneity.csv`). |
| `example3_kMNB_DMFT.R` | Section 5.3, Tables 12–13 | k-MNB fits for the 18 observed values, Bonferroni-adjusted intervals and likelihood ratio test against the negative binomial distribution. |
| `example4_kMP_fertility.R` | Section 5.4, Tables 14–16, Figures 12–13 | k-MP fits for the 12 observed values, other baselines (negative binomial, Conway–Maxwell–Poisson, gamma count), subgroups by age and nationality, second point of modification, goodness of fit and figures. |
| `goodness_of_fit.R` | Section 5 | Pearson goodness-of-fit test of the selected and baseline distributions of the four applications, with parametric bootstrap *p*-values (`goodness_of_fit.csv`; set `KMD_B` for fewer samples). |
| `profile_intervals_bootstrap.R` | Section 3; Tables 9, 11, 13 and 15, column “Bonferroni LR CI”; Section 5.2 | Bonferroni-adjusted likelihood ratio test and profile likelihood intervals for `p` at every candidate `k` of the four applications (`profile_intervals.csv`); parametric bootstrap *p*-values of Example 2, B = 100,000 (`bootstrap_example2.csv`); effect of the random set of candidates in the same samples, Section 3 (`random_candidates_by_k.csv`, `random_candidates_by_delta.csv`). |
| `profile_plots.R` | Figures 5(a), 8(a), 10(a) | Profile log-likelihood at each candidate `k` (points only; the filled point marks k̂). |
| `fig11a_kMNBinomialness_DMFT.R` | Figure 11(a) | Negative binomialness and k-MNBinomialness plots for the NB, 0-MNB and 1-MNB fits. |
| `alternative_models.R` | Sections 3.1 and 5 | Relative likelihoods R(k), Akaike weights and likelihood sets {k : R(k) ≥ 1/8}; Vuong tests of the 1-MP, 0-MP and negative binomial fits, in two steps because the models overlap (Example 1; set `KMD_B` for fewer bootstrap samples); model modified at zero and at a second point k₂ with the Bonferroni adjustment, and the design effect that would remove the significance (Example 3). |

### `simulations/` – simulation studies (Section 4)

| Script | Paper | Output in `output/` |
|---|---|---|
| `study1_kMP_true_k.R` | Study 1, Tables 1–2, k-MP, `k` known | `sim_kmp_tabela*_k_true.csv`, `sim_kmp_resultados_k_true.rds` |
| `study1_kMP_estimated_k.R` | Study 1, Tables 1–2, k-MP, `k` estimated | `sim_kmp_tabela*_k_hat.csv`, `sim_kmp_resultados_k_hat.rds` |
| `study1_bias.R` | Study 1, bias column of Tables 1–2 (run after the two scripts above) | `sim_kmp_vies.csv` |
| `study1_kMNB.R --true-k` | Study 1, Tables 3–4, column “True k”, and Table D1 | `sim_kmnb_*_k.csv`, `sim_kmnb_resultados_k.rds` |
| `study1_kMNB.R` | Study 1, Tables 3–4, column “Estimated k” | `sim_kmnb_*_k_hat.csv`, `sim_kmnb_resultados_k_hat.rds` |
| `study1_kMNB.R --phi-known` | Study 1, Tables 5–6 (φ known) | `sim_kmnb_*_k_hat_phi_conhecido.csv` |
| `study1_tables_from_replicates.R` | Study 1, all the measures of Tables 1–6 recomputed from the deposited replicates, without running the simulations | `study1_tables.csv` |
| `fig_confounding_phi.R` | Figure 3 (run after the first and third `study1_kMNB.R` runs) | `fig_confounding_phi.eps` |
| `study2_wald.R` | Study 2, Table 7, Wald and Bonferroni-adjusted Wald intervals | `estudo2_resultados.csv`, `estudo2_diagnostico.csv`, `tabela_estudo2.tex` |
| `study2_lrb.R` | Study 2, Table 7, rows LR-B | `study2_lrb.csv`, `study2_lrb_replicates.csv` |
| `study3_power_kMP.R` | Study 3, Figure 4 and Table E1 (AIC, BIC, score test) | `study3_power_kMP.csv` |
| `fig_power_kMP.R` | Figure 4 (run after `study3_power_kMP.R`) | `fig_power_kMP.eps` |
| `study4_kMNB_unobserved_k.R` | Study 4, Tables F1 and F2, and Study 2 for the k-MNB distribution over all generated samples (Section 4.2) | `study4_power_kMNB.csv`, `study4_unobserved_k.csv`, `study2_kMNB_all_samples.csv` |
| `additional_geometric.R` | Additional simulation with the geometric baseline (negative binomial with φ = 1), not reported in the tables of the paper: estimation, rejection rate without modification and power | `additional_kMG_estimation.csv`, `additional_kMG_no_modification.csv`, `additional_kMG_power.csv` |

The seeds are fixed in each script, so the runs reproduce the published
results. For a quick check of the code, set the number of replicates per
scenario with the environment variable `KMD_L`, for example

```sh
KMD_L=20 Rscript simulations/study3_power_kMP.R
```

The results of such a run are not those of the paper. Each run overwrites the files of the same name in
`output/`, including those listed below.

The Study 1 and Study 2 (Wald) scripts write their tables with `write.csv2`
(semicolon separator, decimal comma); the other scripts use `write.csv`.

In Studies 1 and 2, replicates whose fit failed, whose observed information
matrix was singular, or with φ̂ outside [0.05, 100] were replaced by new
samples (Section 4.1). The number and the reason of the replacements are in the
`sim_kmnb_diagnostico_*.csv` files (Table D1). In Studies 3 and 4 no data set
was replaced.

### `tests/`

`tests/test_tables.R` refits all the candidate values of `k` (4, 6, 18 and 12) in the four applications and
checks the profile log-likelihoods, the estimates of μ, φ and `p`, the
Bonferroni-adjusted profile likelihood intervals for `p`, and the AIC and BIC against the values
printed in Tables 9, 11, 13 and 15. It stops with an error if any value differs from
the table by more than its rounding.

### `output/`

Studies 1 and 2, one file per run, with the 500 valid replicates of each
scenario (estimates, standard errors and the value of `k` selected by Ed, KL and
SKL) and the settings of the scenarios:

| File | Tables of the paper |
|---|---|
| `sim_kmp_resultados_k_true.rds`, `sim_kmp_resultados_k_hat.rds` | 1 and 2 (k-MP, true and estimated `k`) |
| `sim_kmnb_resultados_k.rds`, `sim_kmnb_resultados_k_hat.rds` | 3 and 4 (k-MNB, true and estimated `k`); Table D1 (true `k`) |
| `sim_kmnb_resultados_k_hat_phi_conhecido.rds` | 5 and 6 (k-MNB, φ known) |
| `estudo2_resultados.rds` | 7 (Study 2, Wald and Bonferroni-adjusted Wald intervals) |
| `study2_lrb_replicates.csv` | 7 (Study 2, rows LR-B): selected `k`, estimate and standard error of `p`, number of candidates and statistic Λ |

The corresponding tables in CSV are `study1_tables.csv` (Tables 1–6),
`sim_kmnb_diagnostico_k.csv` (Table D1), `estudo2_resultados.csv` and
`estudo2_diagnostico.csv` (Table 7) and `study2_lrb.csv` (Table 7, rows LR-B).

Other results of the runs used in the revised paper:
`study2_kMNB_all_samples.csv`, `study3_power_kMP.csv`, `study4_power_kMNB.csv`,
`study4_unobserved_k.csv` and `relative_likelihood_k.csv`; and the tables
(`example4_kMP_fertility.csv`, `example4_sensitivity.csv`) and figures
(`Fig_*Fertility.eps`) of Example 4; `profile_intervals.csv`,
`bootstrap_example2.csv`, `random_candidates_by_k.csv` and
`random_candidates_by_delta.csv`; `goodness_of_fit.csv`; and `additional_kMG_*.csv` (additional
simulation, geometric baseline). The other files are created by the scripts.

## Data

| File | Description | Source |
|---|---|---|
| `data/UTI_HIV_frequencies.csv` | Number of urinary tract infections in 98 HIV-infected men (columns `y`, `f`: value and frequency). Example 1. | Hoepelman, A.I.M.; van Buren, M.; van den Broek, J.; Borleffs, J.C.C. Bacteriuria in men infected with HIV-1 is related to their immune status (CD4+ cell count). *AIDS* **1992**, 6, 179–184. https://doi.org/10.1097/00002030-199202000-00006 |
| `data/USD_BRL_investing_2019-01-02_2020-03-31.csv` | Daily closing values of the US dollar in Brazilian reais, January 2, 2019 to March 31, 2020 (columns `date`, `close`, `open`, `high`, `low`, `change_pct`). Example 2 uses the business days up to March 27, 2020. | Investing.com, USD/BRL historical data, https://br.investing.com/currencies/usd-brl-historical-data |
| `data/DMFT_Iran_1991_frequencies.csv` | DMFT index of 1045 children aged 12 years, National Health Study, Iran, 1991 (columns `y`, `f`). Example 3. Only the frequency table is public; the individual records and the province of each child are not available. | Moghimbeigi, A.; Eshraghian, M.R.; Mohammad, K.; McArdle, B. Multilevel zero-inflated negative binomial regression modeling for over-dispersed count data with extra zeros. *Journal of Applied Statistics* **2008**, 35, 1193–1202. https://doi.org/10.1080/02664760802273203 |
| `data/fertility.csv` | Individual records of 1243 women, German Socio-Economic Panel, second wave (1985). Example 4 uses `children`, `german` and `year_birth`; the last ranges from 40 to 83 and is interpreted as age in 1985. | Data set `fertility` of the R package Countr: Kharrat, T.; Boshnakov, G.N.; McHale, I.; Baker, R. *Journal of Statistical Software* **2019**, 90(13), 1–35. https://doi.org/10.18637/jss.v090.i13. Original analysis: Winkelmann, R. *Journal of Business & Economic Statistics* **1995**, 13, 467–474. https://doi.org/10.1080/07350015.1995.10524620 |
| `data/fertility_Germany_1985_frequencies.csv` | Frequency table of `children` (columns `y`, `f`), used by `tests/test_tables.R`. | Computed from `data/fertility.csv`. |

The example of three-letter English words in the first version of the paper was
removed in the revision, together with its data and script.

## Use of generative AI

The R code was written by the authors with the assistance of a generative AI
tool (Claude, Anthropic), as stated in Section 3 and in the Acknowledgments of
the paper. All functions were checked against the analytical expressions of the
paper, and the values printed in the tables of the applications are checked by
`tests/test_tables.R`.

## Citation

If you use this code, please cite the paper above.
