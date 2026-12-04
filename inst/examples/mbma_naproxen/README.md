# mbma_naproxen: provenance and licence

The `mbma_naproxen` example dataset, `examples/data/mbma_naproxen.csv`:
longitudinal model-based meta-analysis of naproxen vs placebo in
osteoarthritis, 18 trials, 36 treatment arms, WOMAC pain over time.

## Licence: CC BY-NC 4.0, not MIT

The CSV is the one bundled example file that the ferx package's MIT licence
does not cover.

- It is derived from the supplementary material of an open access article
  licensed under the Creative Commons Attribution-NonCommercial 4.0
  International licence (CC BY-NC 4.0),
  <https://creativecommons.org/licenses/by-nc/4.0/>. The licence text is in
  `licenses/CC-BY-NC-4.0.txt` (installed:
  `system.file("licenses", "CC-BY-NC-4.0.txt", package = "ferx")`).
- The authors, M. Boucher and M. Bennetts, gave written permission on
  2026-12-04 to distribute the dataset with the ferx R package. That
  permission covers distribution with ferx only. It does not relicense the
  data: the CSV stays under CC BY-NC 4.0, so **commercial use of the data is
  not granted**, and anyone redistributing it must keep the attribution
  (Source), the licence notice and the notice of modifications
  (Modifications) below.
- The permission is for the ferx R package (FeRx-NLME/ferx-r) only. The copy
  of the same data in ferx-core (`data/mbma_naproxen.csv`) is distributed
  under CC BY-NC 4.0 alone.

The model file (`examples/models/mbma_naproxen.ferx`), the example script
(`examples/ex_mbma_naproxen.R`) and this README are part of the ferx package
and are MIT.

## Source

> Boucher M, Bennetts M. Many Flavors of Model-Based Meta-Analysis: Part II -
> Modeling Summary Level Longitudinal Responses. *CPT: Pharmacometrics &
> Systems Pharmacology* 2018;7(5):288-297. doi:10.1002/psp4.12299 (PMC5980518)
>
> (c) 2018 The Authors. Published by Wiley Periodicals, Inc. on behalf of the
> American Society for Clinical Pharmacology and Therapeutics. Licensed under
> CC BY-NC 4.0.

The data come from the article's supplementary file `PSP4-7-288-s007.csv`
(3,709 bytes, sha256
`c3753cea5dd664c19b32b11117d9baafdef44a81e2808df1582f49e3b69d9190`). The rows
are aggregate summary statistics (per-arm means and their standard errors)
that those authors extracted from the published trial reports; there is no
individual-level data.

## Modifications

The file is **modified** from the original, mechanically: `STUD` renamed `ID`
and `NTRT` renamed `NIND`; the arm flag `NFLG` written out twice, as `ARM` and
as `TRT`; the arm mean `WP` replaced by `DV = WP / WPSE`, rounded to 6
decimals; `WPSE` rewritten to 9 decimals (exact for every value); `MDV` added;
columns reordered. The transformation is ferx-core's
`data/mbma_naproxen_source.py`
(<https://github.com/FeRx-NLME/ferx-core>), and the CSV bundled here is
ferx-core's `data/mbma_naproxen.csv` byte for byte (sha256
`4370af48bfda41872f4b7f09a44a4a31c72c80582099c58aa67c965c84641ab4`).

## Columns

| Column | Meaning |
|---|---|
| `ID` | study (`STUD` upstream), the unit of between-study variability |
| `ARM` | treatment arm within the study (`NFLG` upstream: 0 = placebo, 1 = naproxen) |
| `TIME` | weeks since randomisation |
| `DV` | `WP / WPSE`, the arm mean WOMAC pain divided by its standard error |
| `TRT` | 1 = naproxen, 0 = placebo (`NFLG` upstream, read as a covariate) |
| `FLARE` | 1 = flare-design trial |
| `WPSE` | reported standard error of that arm's mean at that time |
| `NIND` | subjects behind the arm (`NTRT` upstream) |
| `MDV` | 0 throughout: every row is an observation |

`DV` and the model prediction are both divided by `WPSE`, with the residual
variance fixed to 1, so each arm enters the likelihood with weight
`1 / WPSE^2`. That is the published weighting scheme, not a unit conversion.
