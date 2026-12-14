# mbma_canakinumab: provenance and licence

The `mbma_canakinumab` example dataset, `examples/data/mbma_canakinumab.csv`:
longitudinal model-based meta-analysis of ACR20 response in rheumatoid
arthritis, canakinumab, adalimumab and abatacept against placebo, 9 studies,
15 treatment arms, 140 responder proportions over time.

## Licence: CC BY-NC-ND 4.0, not MIT

The CSV is not covered by the ferx package's MIT licence.

- It is derived from the supplementary material of an open access article
  licensed under the Creative Commons Attribution-NonCommercial-NoDerivatives
  4.0 International licence (CC BY-NC-ND 4.0),
  <https://creativecommons.org/licenses/by-nc-nd/4.0/>. The supplement carries
  no licence of its own.
- A converted dataset is an adaptation, which that licence alone does not
  allow to be shared. In December 2026 Géraldine Cellière, for the authors,
  gave written permission to include the converted dataset in the ferx-core
  GitHub repository and in the ferx R package as a worked example. The
  conditions: document the transformations applied to the original dataset
  (Modifications, below) and clearly reference the publication (Source,
  below).
- The permission does not relicense the data: apart from it, the CSV stays
  under CC BY-NC-ND 4.0, so **commercial use of the data is not granted**.
  Cite the article whenever you use it.
- The permission covers ferx-core and the ferx R package only:
  redistributing the CSV anywhere else (taken out of the package, or in a
  fork or mirror) is not covered by it. It does not name the Docker images,
  so the images leave this example out.

The model file (`examples/models/mbma_canakinumab.ferx`), the example script
(`examples/ex_mbma_canakinumab.R`) and this README are part of the ferx
package and are MIT.

## Source

> Bracis C, Taneja A, Lyauk YK, Barcomb H, de la Peña A, Cellière G.
> Model-Based Meta-Analysis With MonolixSuite: A Tutorial for Longitudinal
> Categorical and Continuous Data. *CPT Pharmacometrics Syst Pharmacol.*
> 2026;15:e70158. doi:10.1002/psp4.70158 (PMC12896392)

The article is licensed CC BY-NC-ND 4.0. The data are Case Study 2 of the article, from its supplementary file
`supplemental/case_study_2/data_9studies.csv` inside
`PSP4-15-e70158-s002.zip` (sha256
`d71c7e0882e95eae4f096387a95c33ed1c4fa0fe85eb57d317886dee94553b27`). The rows
are arm-level summary statistics (the proportion of ACR20 responders per arm
and visit); there is no individual-level data.

## Modifications

The file is **modified** from the original, mechanically:

| ferx column | from upstream |
|---|---|
| `ID` | `STUDY` |
| `ARM` | `ARM` |
| `TIME` | `TIME` |
| `DV` | `transY / sqrt(Narm)` |
| `NARM` | `Narm` |
| `ABATA`, `ADALI`, `CANAKI` | `DRUG` written as 0/1 indicators (placebo is the reference) |
| `MDV` | added, `0` |

Every other upstream column (`Y`, `Publication`, `TRT`, `DRUGinteger` and the
three baseline covariates) is dropped; the published final model (run r03)
uses none of them. `DV` is `transY / sqrt(Narm)`, which is the logit of the
responder proportion, not `logit(Y / 100)`: `transY` is what the published
Monolix run fitted, and `Y` is rounded, so recomputing the logit from it
moves the value by up to 5.5e-3.

The CSV bundled here is ferx-core's
`tests/data/mbma_canakinumab/mbma_canakinumab.csv`
(<https://github.com/FeRx-NLME/ferx-core>) byte for byte (sha256
`ecc4a9fb284983c8be7f66b84bf295ffa09ff714f10e8e4d00c962a78c8cf738`). It was
produced by ferx-core's `tools/mbma_canakinumab_fetch.py`, which is in that
repository's history.

## Columns

| Column | Meaning |
|---|---|
| `ID` | study (`STUDY` upstream), the unit of between-study variability |
| `ARM` | treatment arm within the study, the occasion of the between-arm kappa |
| `TIME` | weeks |
| `DV` | logit of the arm's ACR20 responder proportion |
| `NARM` | subjects in the arm: the kappa weight and the residual weight |
| `ABATA` | 1 = abatacept arm |
| `ADALI` | 1 = adalimumab arm |
| `CANAKI` | 1 = canakinumab arm |
| `MDV` | 0 throughout: every row is an observation |

The residual is weighted by `1 / sqrt(NARM)` with sigma estimated, and the
between-arm variance of logit(Emax) is divided by `NARM`: a larger arm counts
for more. That is the published weighting scheme.
