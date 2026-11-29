# Numerical verification and reference cases

This document gives reproducible targets for the finite-CSTR calculations. The nonlinear xylose results are computed without fitting to finite-stage output. Analytical consecutive and reduced Williamson benchmarks are also provided.

## Objective and finite-stage coefficients

For a PFR and an equal-volume CSTR cascade, independently optimized with respect to residence time, define the normalized objective loss

`epsilon_N = (Y_PFR* - Y_N*) / Y_PFR* = Phi/N + Psi/N² + O(N^-3)`.

`higher_order.py` integrates the first two modified-equation state corrections, including the residence-time optimization contribution to `Psi`. `boundaries.py` calculates the exact optimized-yield margin `g_N(C) = Y_N*(C) - p Y_PFR*(C)` and finds roots using bracketed scalar solvers.

## Reference results

| Inlet xylose (M) | Phi | Psi | Exact N95 | Second-order estimate |
| ---: | ---: | ---: | ---: | ---: |
| 0.033 | 0.488891 | -0.579825 | 9 | 9 |
| 0.176 | 0.596736 | -1.344407 | 11 | 9 |
| 0.340 | 0.555396 | -1.354615 | 10 | 8 |

At a 95% retention target, the exact 10-stage yield margin has concentration roots of **0.07264792** and **0.30825680 mol/L**. Between these roots, the 10-stage cascade falls below the target. At 0.0769 mol/L, the I+F cross-degradation multiplier that makes the margin zero is **0.94470637** relative to the reference value.

The difference between exact N95 and second-order estimates at two concentrations demonstrates why integer-stage design is evaluated using finite-CSTR optimization.

## Run the verification

```bash
python -m pip install -e ".[dev,plot]"
python -m pytest -q
python examples/xylose_benchmarks.py
python examples/second_order_boundaries.py --plot
```

`tests/test_benchmarks.py` and `tests/test_higher_order_boundaries.py` verify the coefficients, reference stage requirements, boundary roots and a large-stage convergence check.

See [KINETIC_MODEL.md](KINETIC_MODEL.md) for parameter provenance, model definitions and the underlying research citation.

## Preprint V3 regression targets (v0.6.0)

`tests/test_preprint_v3.py` checks SI Tables S1–S4, S7, S11–S12 and S14. The decomposition uses the separate reaction Jacobians applied to the full kinetic vector and propagates the resulting perturbations to the outlet. The pre/post split refers to the maximum of the bimolecular rate, not a maximum of the local objective correction.

| C (M) | Phi1 | Phi2 | Phi3 | Phi4 | Phi4 pre | Phi4 post |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.033 | 0.2095 | 0.1719 | 0.1021 | 0.0054 | 0.0901 | -0.0847 |
| 0.176 | 0.1433 | 0.4733 | 0.0561 | -0.0760 | 0.1874 | -0.2634 |
| 0.340 | 0.1060 | 0.5895 | 0.0352 | -0.1752 | 0.1821 | -0.3574 |

For Williamson at Da=5, primary selectivity has Phi=0; conversion and O-yield have Phi=ln(6)/6 and exact N90/N95/N99 of 3/6/30. Run `python examples/preprint_v3.py`.
