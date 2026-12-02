# kMD: k-Modified Discrete Distributions

Data and R code for the paper:

Conceição, K.S.; Garcia, M.A.; Carvalho, S.O.; Andrade, M.G.; Lachos, V.H.;
Ravishanker, N. *Modeling Count Data by k-Modified Distributions*.
Submitted to *Applied Sciences* (MDPI), 2026.

## Contents
- `data/` – the four data sets analyzed in Section 5.
- `R/kMD_functions.R` – p.m.f., log-likelihood, ML estimation and evidence measures.
- `R/study1_simulation.R`, `R/study2_simulation.R` – simulation studies (Section 4).
- `R/examples.R` – applications (Section 5).
- `R/figures.R` – figures of the paper.

## Requirements
R ≥ 4.5.1, base R only (no additional packages).

## Usage
Set the working directory to the repository root and run, e.g.,
`source("R/examples.R")`.

## Data sources
- Urinary tract infections in HIV-infected men: Hoepelman et al. (1992).
- DMFT index, Iran: Moghimbeigi et al. (2008).
- USD/BRL daily closing values: Investing.com.
- Three-letter English words: [indicar o dicionário].
