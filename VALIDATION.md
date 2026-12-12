# Validation report · v1.0

## Summary

The numerical engine was checked with analytical results, reproducible simulation, and independent NumPy/SciPy implementations. The interface was exercised with headless Chromium using Playwright. All tests described below passed in the development environment. This is a limited validation of the initial educational application, not a comprehensive statistical software qualification.

## Numerical tests

`node tests/validate.js`: 10 test groups passed, including 600 matrix configurations across dimensions 2–32, six dependence families, five correlation values and four group counts. Tested symmetry, unit diagonal and positive semidefiniteness, including infeasible equicorrelation and block requests; exact eigenvalues, Frobenius distance, RV and principal angle; KS with ties; MMD on identical and separated samples; covariance reconstruction; exact multiple regression and PCR; edge overlap, sign reversals, components and undefined empty-union Jaccard; seed reproducibility; expected moments of all four marginal distributions; nonlinear marginal preservation; and selected quantiles.

`python tests/validate_scipy.py`: 13 checks passed against independent implementations for covariance, correlation, eigenvalues, Frobenius norm, RV, KS, principal angles, MMD bandwidth and MMD estimate, least-squares coefficients, Gamma quantiles, negative binomial quantiles, and normal quantiles. Most checks used absolute and relative tolerance 10⁻⁸; normal quantiles used 3×10⁻⁶ due to the CDF approximation. Simulated inputs were fixed and shared between the implementations.

## Browser checks

`python tests/browser_smoke.py`: initial render; all five analysis tabs; Cytoscape network rendering; all five presets; preserved gene comparison; all three regression modes; collapsed/expanded controls; MathJax rendering; complete ZIP download with PNG and SVG file signatures; and absence of uncaught page errors. The test loaded the bundled scripts directly into Chromium because this execution environment blocked navigation to file and localhost URLs. Actual GitHub Pages hosting, cross-browser compatibility, assistive technology, animation continuity, mobile layout and performance under every possible parameter combination were not exhaustively tested.

## Default experiment (seed 42, n=400 per sample, p=2, r=±0.8)

| Measure | Population | Empirical |
| --- | ---: | ---: |
| Mean marginal KS | 0 | 0.0625 |
| Covariance Frobenius | 2.262742 | 2.161569 |
| Correlation Frobenius | 2.262742 | 2.221317 |
| RV | 0.219512 | 0.236527 |
| MMD | Not computed analytically | 0.278923 |
| Leading PCA angle | 90 degrees | See spectral results in export |

The default reference-trained simple regression has an empirical slope of 0.7344. Independent reference test RMSE is 0.6352; comparison test RMSE is 1.5669. Test R² changes from 0.6218 to −1.6766. These results are specific to the preset and seed, not estimates of general expected predictive performance. The population slopes are +0.8 and −0.8.

## Known limitations

MMD is capped at 200 observations per set for browser responsiveness. Marginal distribution parameters are fixed. Block settings are shared and constrained. The nonnormal population covariance is not computed analytically. The gene example is fully synthetic and does not model biological heterogeneity. No inferential p-values, uncertainty intervals or regulatory network claims are made. Parameters can be replayed manually; there is no automatic import. GitHub deployment remains unperformed. Further validation should include a wider grid of simulations, other browsers and accessibility testing before use outside educational demonstrations.
