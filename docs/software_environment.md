# Software environment used for validation runs

The release candidate scripts were parsed with R 4.3.0. The LOSO validation was run with the local R 4.3.0 installation on Windows. Key package versions:

| Component | Version |
|---|---|
| R | 4.3.0 |
| rstan | 2.32.6 |
| Stan | 2.32.2 |
| brms | 2.22.0 |
| posterior | 1.6.1 |
| loo | 2.8.0 |
| data.table | 1.15.4 |
| readr | 2.1.4 |
| dplyr | 1.1.3 |

Other packages are loaded through the scripts: tidyr, purrr, tibble, stringr, haven, survey, ggplot2, patchwork, cowplot, openxlsx. Base/recommended packages used include stats, utils, tools, grid, grDevices and parallel.

`rstan` was compiled with Rtools 4.3 on Windows. R and package versions may affect last-digit MCMC values. Record `sessionInfo()` after a run when preparing a reproducibility report or archiving outputs on Zenodo.
