# From the DAP files of DR20 (version 1.2.0) to version 2.1.6

The DAP files published in the SDSS DR20 are of version 1.2.0. This table gives the equivalent names in 2.1.6, for one line (Hα).

| DAP 1.2.0 (DR20) | DAP 2.1.6 | Content |
|---|---|---|
| `flux_Halpha_6562.85` | `flux_Halpha_6562.85_C01` | flux, moments (NP) |
| `flux_pek_6562.85` | `flux_Halpha_6562.85_pek_C01` | flux, linked Gaussians (PEK) |
| `flux_pe_6562.85` | only in the *full* products: `flux_Halpha_6562.85_pm_C01` | flux, parametric fit (PM) |
| — | **`flux_Halpha_6562.85_best_C01`** | **recommended flux** |
| — | `best_method_Halpha_6562.85_best_C01` | estimator selected for this line and fiber |
| `vel_pek_6562.85` | `vel_Halpha_6562.85_best_C01` | velocity, km/s. Add `HVCOR` for the heliocentric one |
| `sigma_kms_pek_6562.85` | `sigma_kms_Halpha_6562.85_best_C01` | velocity dispersion corrected for the resolution, km/s |
| `disp_...` | `disp_Halpha_6562.85_best_C01` | observed dispersion, Å |
| `EW_...` | `EW_Halpha_6562.85_best_C01` | equivalent width, Å (negative in emission) |
| — | `..._C02` | second kinematic component |
| `PM_ELINES`, `NP_ELINES_B/R/I` | `BEST_ELINES_B_1_C01`, `NP_ELINES_B_1_C01`, ... | names of the extensions |
| — | `GAIA_STARS`, `GAIA_FIBER`, `gaia_*` in `PT` | Gaia stars in the fibers |
| `dap-rsp108-sn20-EXPNUM.dap.fits.gz` | `dap-rsp342-sn5-EXPNUM.dap.fits.gz` | names of the files: number of templates and limit of S/N |

**Watch out**

* 1.2.0 identifies the PM and PEK lines only by their wavelength. In 2.1.6 the name of the line is always included.
* The number of a fiber (`fiberid`) is not the number of its row. Match the tables by `id`.
* The rows of the MODEL file have the order of the extension `PT`. `lvmdap_tut.read_dap` keeps this order.
* The MODEL file of 2.1.6 (compact profile) has fewer planes. The total model and the residual are calculated from the others (see notebook 3).
