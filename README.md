# Dependence Explorer

**Interactive Visualization of Statistical Dependence and Structural Fidelity** · Version 1.0

An educational, browser-based scientific application for exploring how datasets with the same population marginal distributions can differ in joint structure, covariance geometry, association networks and predictive behavior. All examples use synthetic data.

## Run locally

Unzip the project and open `index.html` in a modern browser. Alternatively, serve the project locally:

```sh
python -m http.server 8000
```

Open `http://localhost:8000`. No Python packages, Node installation, account, API key, backend, or internet connection are required to use the application. Python is only an optional static file server. All third-party libraries are bundled in `vendor/`. The standalone HTML version supplied separately also embeds the libraries.

## Deploy to GitHub Pages

1. Create a GitHub repository and upload the contents of this project directory (including `vendor/`), not just the ZIP file.
2. Under **Settings → Pages**, choose **Deploy from a branch**, then the `main` branch and `/ (root)` folder.
3. Open the Pages URL after GitHub reports a successful deployment. The supplied `.nojekyll` file bypasses Jekyll processing.

The application has not been published to a repository. The user controls deployment.

## Getting started

The default experiment compares independent samples from two bivariate normal distributions with correlations +0.8 and −0.8. Both have standard normal population marginals. Use the five analysis tabs to inspect distributions, covariance geometry, networks, model transfer and numerical fidelity. Change the correlation slider to see how the comparison changes; the mathematical panel explains the quantities. With a fixed seed, the same configuration produces the same datasets.

Other presets: block versus AR(1) dependence, nonlinear dependence, small eigenvalue gap, and synthetic negative binomial gene expression. In the gene preset, select **Dependence disrupted** (independence) or **Dependence preserved** (same latent block matrix, independent sample). Reference and comparison are shown at a time; switch between the comparison modes to see the three cases. Use **Reset demonstration** to restore default parameters. Custom settings are supported. Numeric inputs are bounded to 30–1500 observations and 2–32 variables. The mathematical methods are described in `METHODS.md`.

## Export and reproducibility

**Export analysis** generates a ZIP with datasets, empirical and latent matrices, parameter and seed metadata, metric and KS tables, network results, regression results, spectral results, PNG and SVG figures for all tabs, and a standalone HTML report with embedded figures. The network SVG is a separately generated vector rendering of the same circular layout, rather than a screenshot of Cytoscape. A Plotly camera button is also available on each statistical figure for quick PNG export. No data are sent to a server. The parameters JSON records the selected and effective parameters; replay the settings manually through the UI. No automatic JSON import is provided in v1.0.

## Project contents

- `index.html`, `style.css`, `app.js`: interface, plotting, exports.
- `stats.js`: browser and Node-compatible numerical routines.
- `METHODS.md`: mathematical definitions, data-generating mechanisms, limitations.
- `VALIDATION.md`: test outcomes and default demonstration results.
- `tests/validate.js`: analytical and simulation checks (Node.js, no dependencies).
- `tests/validate_scipy.py`: independent NumPy/SciPy cross-check (optional).
- `tests/browser_smoke.py`: browser smoke test (optional, Playwright and Chromium).
- `vendor/`: bundled Plotly.js, Cytoscape.js, JSZip and MathJax, with license notices.

## Run the tests

```sh
node tests/validate.js
python tests/validate_scipy.py
python tests/browser_smoke.py
```

The second and third commands require their respective Python packages. Chromium path defaults to `/usr/bin/chromium`; override with `CHROMIUM_PATH` if needed. These are scientific demonstration checks, not certification for clinical or production use.
