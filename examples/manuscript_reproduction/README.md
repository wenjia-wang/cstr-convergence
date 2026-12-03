# Manuscript reproduction

Independent calculations and figure-generation scripts accompanying *Kinetic Criteria for Finite CSTR Staging toward Plug-Flow Performance*.

The core cstr-convergence package is version 0.6.0; its baseline is commit `49ff54a29ac8ea06fe529f5d644fd8ceb4783e18`. These reproduction scripts are self-contained and do not modify the core package. They implement the same kinetic model and independent finite-stage calculations.

To reproduce the manuscript, check out the commit specified in the manuscript, then run the following commands from this directory. The scripts regenerate the CSVs in place and write figures to `figures/`. To retain the checked-in reference outputs unchanged, run the scripts in a separate copy of this directory.

```sh
python -m pip install -r requirements.txt
python verify_parameter_scan_and_boundaries.py
python verify_table_S16.py
python redraw_figures.py
```

Outputs:

- `table_S14_beta_scan.csv`: five direct-loss coefficient multipliers, optimized PFR conditions, peak Phi, and outlet loss-rate ratios.
- `ten_stage_boundaries.csv`: the two concentration roots, the coefficient multiplier at the 0.0769 M boundary, and the minimum retention and its concentration.
- `table_S16_verification.csv`: direct Phi and Psi and independently evaluated finite-stage estimates for N = 500, 1000, 2000, 4000.
- `figures/fig1.png` through `figures/fig6.png` and `figures/S1.png` through `figures/S4.png`: the ten manuscript figures; individual main-text panels are also generated. Final composites are 3000 x 2400 pixels (10 x 8 in at 300 dpi).

The numerical integration in the figure script uses `scipy.integrate.trapezoid` rather than the removed `numpy.trapz`, and works with both NumPy 1.x and 2.x when the dependency versions are compatible. The figure layout defines type sizes on the final composite canvas.

The included CSV files are the reference outputs from the independent runs. Small last-digit differences are possible across SciPy versions. Compare regenerated CSV values with the supplied values at the precision reported in the manuscript. The checked-in CSVs are reference outputs. Regeneration may overwrite them in your working copy. The directory-local `.gitignore` excludes generated figures and Python caches.
