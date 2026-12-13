- **Binary, count and time-to-event rows of `fit$sdtab` carry `TAD`, `TAFD`
  and `OCC`** (#PRNUM, ferx-core #3586), by the rules of the Gaussian rows;
  they were `NaN`. `ferx_vpc(idv = "TAD")` now draws binary and count
  endpoints. A bundle the ferx command line wrote and `ferx_load_fit()`
  reads gets them too, when it holds its data.
