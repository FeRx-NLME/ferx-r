- **The automatic VPC grid ends at the horizon exactly** (#PRNUM, ferx-core
  #2957): `ferx_vpc_tte()`, `ferx_vpc_rtte()`, `ferx_vpc_kmmc()` and
  `ferx_vpc_cif()` could put their last grid point 1 ULP past the horizon,
  or 1 ULP before an observed time at it. No other grid value changes.
