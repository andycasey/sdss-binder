# LVM-DAP 2.1.6 tutorials (MWM-LVM workshop, January 2027)

Six short tutorials to use the products of the LVM Data Analysis Pipeline, **version 2.1.6**, by _Sebastian F. Sanchez and the LVM team_. They are for people who have never used LVM data. Start with `1_quick_start.ipynb`.

| Notebook | Content |
|---|---|
| [`1_quick_start.ipynb`](1_quick_start.ipynb) | maps, velocities, line ratios, one spectrum (Helix nebula) |
| [`2_helix_nebula.ipynb`](2_helix_nebula.ipynb) | integrated fluxes, estimators, dust, radial profiles |
| [`3_spectra_and_models.ipynb`](3_spectra_and_models.ipynb) | MODEL file: spectra, residuals, spectrum of the gas |
| [`4_m33_mosaic.ipynb`](4_m33_mosaic.ipynb) | mosaic of two exposures of a galaxy: rotation, ionization, abundances |
| [`5_stars.ipynb`](5_stars.ipynb) | the stars in the fibers, comparison with Gaia, stellar parameters (Rosette nebula) |
| [`6_install_and_run.ipynb`](6_install_and_run.ipynb) | install and run the DAP, Python and Rust, and compare the results |

**Data.** The notebooks download their files the first time (~150 MB in total), without a password, and save them in `~/home/lvm_tutorial_data`. They are products of the DAP 2.1.6 made from public DR20 frames. They are examples, and not part of DR20. The DAP files of DR20 (version 1.2.0) have other names of columns: see [`COLUMN_NAMES.md`](COLUMN_NAMES.md).

**Dependencies.** Only `numpy`, `astropy` and `matplotlib`, already in the image. The functions are in `lvmdap_tut.py`.

The sources are in [sfsanchez72/lvmdap_tutorials](https://github.com/sfsanchez72/lvmdap_tutorials).
