# Unmanaged plastic waste and dengue burden: analytical code

This repository contains the R code and derived data for the analyses in the manuscript **"Unmanaged plastic waste and dengue burden"**.

**Authors:** Prasad Liyanage, Sakunthala Janaki, D S Anoja F Dheerasinghe, Preshila Samaraweera, Jagath Amarasekera, Sampath Weerakoon, Costas Velis, Marina Treskova, Joacim Rocklöv

**Corresponding author:** Professor Joacim Rocklöv, Umeå University (joacim.rocklov@umu.se)
**First and lead author:** Dr Prasad Liyanage, Heidelberg Institute of Global Health, Heidelberg University Hospital (prasad.liyanage@uni-heidelberg.de)
> The code is shared to support reproducibility. It may be updated during the review process. The final version will be archived with a permanent DOI on publication.

---

## Overview

The study extends the WHO-recommended Breteau Index to identify Aedes-positive breeding habitats formed by discarded non-biodegradable waste (BI_waste). It quantifies the association between BI_waste and dengue incidence using routine surveillance data from 28 districts in Sri Lanka (2024–2025).

The analysis has two linked components:

1. **Exposure–response modelling and attribution.** Estimates the dengue burden attributable to waste-associated habitats at district and national levels, and the burden attributable to plastic-associated habitats in sentinel districts.
2. **Cost-of-illness evaluation.** Converts the attributable burden into economic costs nationally (BI_waste) and for the sentinel districts (plastics).

---

## Quick start

1. Click the green **Code** button, then **Download ZIP**, and unzip the file (or `git clone` the repository).
2. Open R or RStudio and set the working directory to the repository root (the folder that contains `data/`):

   ```r
   setwd("~/Downloads/dengue-plastic-attributable-burden-main")
   ```

3. Install the required packages (once):

   ```r
   install.packages(c("tidyverse", "dlnm", "splines", "mixmeta", "MASS"))
   ```

4. Run both scripts **in the same R session, in this order**:

   ```r
   source("1.0_NM_DLNM_attribution.R", echo = TRUE)   # pooling and attribution
   source("2.0_NM_attribution_COI.R",  echo = TRUE)   # cost-of-illness
   ```

Results are written to `output/`, which is created automatically.

---

## Repository structure

```
.
├── 1.0_NM_DLNM_attribution.R   # Stage 2 meta-analysis and attributable burden
├── 2.0_NM_attribution_COI.R    # National and sentinel-district cost-of-illness
├── data/                       # Derived, non-identifiable data (see below)
│   ├── coi_derived_objects.rds              # main input (all objects below)
│   ├── coi_model_intermediates_optional.rds # Stage 1 coefficients (copy)
│   ├── coi_coef_full.csv                    # Stage 1, 9-parameter coefficients
│   ├── coi_vcov_full.csv                    # Stage 1, 9-parameter covariances
│   ├── coi_coef_overall.csv                 # Stage 1, 3-parameter overall curve
│   ├── coi_vcov_overall.csv                 # Stage 1, overall covariances
│   ├── coi_an_point.csv                     # district-year attributable numbers
│   ├── coi_population_by_district.csv       # 2024 census population
│   ├── coi_published_pilot_survey.csv       # published pilot survey
│   └── coi_reference_diagnostics.csv        # reference-percentile diagnostics
├── output/                     # Created on run (ignored by Git)
├── .gitignore
└── README.md
```

The scripts read only `data/coi_derived_objects.rds`. The CSV files contain the same information in an open format for users who do not use R.

---

## Data availability

The weekly dengue surveillance and entomological (BI_waste) records come from the National Dengue Control Unit (NDCU), Ministry of Health, Sri Lanka. **These records are not publicly available** because of data-sharing restrictions. Researchers can request access from the NDCU, subject to its approval.

To allow full replication of the published results without the restricted records, the week-level steps (exposure rescaling, Stage 1 models and week-level attribution) were run privately. Only **derived, non-identifiable objects** are shared in `data/`:

| Object (in `coi_derived_objects.rds`) | Content | Level |
|---|---|---|
| `model_intermediates` | Stage 1 coefficients and covariances (3-parameter overall curve; 9-parameter full cross-basis) | District |
| `beta_pool`, `V_pool` | Pooled 9-parameter coefficients and covariance (REML) | National |
| `draws`, `n_sim` | 5,000 Monte Carlo draws of the pooled coefficients (seed 2026) | National |
| `an_point` | Attributable numbers, cases and number of weeks for each reference percentile | District × year |
| `an_draws` | Attributable numbers for each Monte Carlo draw and reference percentile | District × year × draw |
| `population_by_district` | 2024 census population | District |
| `pilot_survey`, `pilot_plastic_counts` | Material-partitioning survey of Aedes-positive waste containers | Sentinel district |
| `ref_diag`, `settings` | Reference-percentile diagnostics and analysis settings | District / metadata |

No weekly records are included. Case counts are annual district totals, the same level as NDCU's published district statistics. Draw-level attributable numbers as a CSV (`coi_an_draws.csv`, 69 MB) exceed GitHub's file limit and are included in the `.rds` file only.

Published economic parameters (unit costs, GDP and others) are documented with their sources within the code.

---

## Pipeline description

### 1. `1.0_NM_DLNM_attribution.R`: exposure–response and attribution

**Exposure scaling (private step).** BI_waste is rescaled within each district using the empirical cumulative distribution function (ECDF) of its weekly series (2023–2025), so that the district minimum maps to 0 and the maximum to 100. This makes exposure comparable across districts with different absolute BI_waste levels and surveillance intensity.

**Stage 1: district models (private step; coefficients shared).** For each district, a quasi-Poisson distributed lag non-linear model (DLNM) of weekly cases in 2024–2025:

```
log E[Y_dt] = log(Pop_d) + cb(E_dt, lag 0–12 weeks) + ns(time, df = 8)
```

- Exposure dimension: natural cubic spline, knots at the 25th and 75th rescaled percentiles, boundary knots at 0 and 100.
- Lag dimension: natural cubic spline, one internal knot at lag 4 weeks.
- 2023 is used only as a lag buffer, so every outcome week has a complete 12-week exposure history.

**Stage 2: pooling (run in this script).** District coefficients are pooled with multivariate random-effects meta-analysis (`mixmeta`, REML). The script refits the model from the shared Stage 1 coefficients and checks the result against the exported pooled estimates.

**Attribution.** Backward attribution:

```
AN_dt = n_dt × (1 − exp(−(w_dt − w_0)′β))
```

where `w_dt` is the exposure history over lags 0–12, `w_0` holds exposure at the reference percentile at all lags, and `β` is the pooled coefficient vector applied to all districts. Weekly values are summed without truncation. AF = 100 × AN / observed cases.

- Main reference: 10th rescaled percentile (P10). Sensitivity: P0, P25, P50.
- 95% uncertainty intervals: 5,000 Monte Carlo draws, shared across districts and references. National intervals are percentiles of draw-wise national sums, which preserves the correlation between districts.

**Outputs (in `output/`):**

| File | Content |
|---|---|
| `Overall_RR_lag0_12.pdf` | Pooled cumulative exposure–response curve (RR, log scale) |
| `attribution_P10_district_national.csv` | AN and AF with 95% UI by district and nationally (main analysis) |
| `attribution_sensitivity_national.csv` | National AN and AF for each reference percentile |
| `attribution_sensitivity_district.csv` | District AF for each reference percentile |
| `sessionInfo.txt` | R and package versions |

### 2. `2.0_NM_attribution_COI.R`: cost-of-illness evaluation

- Uses the attributable case estimates from Script 1 as inputs.
- Estimates cost of illness at the **national level** (BI_waste) and for the **eight sentinel districts** (plastics). The sentinel-district burden is apportioned to plastic-associated habitats using the plastic share of Aedes-positive waste containers from the material-partitioning survey (March to June 2026).
- Distributes cases across severity categories using the national dengue severity mix.
- Cost components: direct medical costs; direct non-medical costs; indirect (productivity) costs, including caregiver costs for paediatric cases.
- All costs are in **2024 USD** from a **societal perspective**. Vector-control programme costs are reported separately.
- Uncertainty from the attribution stage is propagated draw by draw into the economic estimates.

---

## Linking the attribution output to the cost-of-illness code

Script 2 does **not** re-estimate the models. It uses the objects that Script 1 leaves in the R session:

| Object | Description | Used for |
|---|---|---|
| `res_main$table` | District and national AN/AF at P10 (point estimate and 95% UI) | Point estimates |
| `res_main$nat_sim` | 5,000 draw-wise national AN values (P10) | National COI uncertainty |
| `res_main$district_sim` | Named list: 5,000 draw-wise AN values per district (P10) | Sentinel-district COI uncertainty |
| `sens_all` | Same structure as `res_main` for P0, P10, P25, P50 (`sens_all$p0`, ...) | COI sensitivity to the reference |
| `an_point`, `an_draws` | District × year attributable numbers (point and draws) | Year-specific costs |
| `population_by_district` | 2024 census population | Per-capita costs |
| `pilot_survey`, `pilot_plastic_counts` | Plastic share of Aedes-positive waste containers | Plastic apportionment |
| `n_sim`, `cen_main`, `cen_sens`, `outcome_from` | Settings | Consistency checks |

Example of how the objects are used:

```r
# National attributable cases (P10): point estimate and draws
nat_AN_hat  <- res_main $ table $ AN[res_main $ table $ District == "National"]
nat_AN_sims <- res_main $ nat_sim                     # length n_sim

# Sentinel districts: draw-wise attributable cases, summed across districts
sentinel     <- unique(pilot_plastic_counts $ District)
sent_AN_sims <- Reduce(`+`, res_main$district_sim[sentinel])
```

Costs are calculated for each draw, and the 2.5th and 97.5th percentiles give the 95% uncertainty interval.

If you prefer to run Script 2 in a new R session, run Script 1 first, because all inputs are reconstructed from `data/coi_derived_objects.rds` in a few seconds.

---

## Users with authorised access to the surveillance data

The full private pipeline (exposure rescaling, Stage 1 models and week-level attribution) is available from the corresponding author on request, for users with NDCU approval. Restricted input files must be kept outside the repository or in a Git-ignored folder, and must never be committed.

---

## Software requirements

- R (version 4.3 or later recommended)
- Packages: `tidyverse`, `dlnm`, `splines`, `mixmeta`, `MASS`
- Exact versions used are recorded in `output/sessionInfo.txt` after running Script 1.

---

## Citation

If you use this code, please cite the associated article once it is published. Citation details and the archive DOI will be added here.

---

## Licence

This code is released under the MIT Licence. See `LICENSE` for details.

---

## Contact

For questions about the code, please open an issue in this repository or contact the first author.
