# Mathematical methods

## 1. Simulation and marginal distributions

Let p denote the number of variables and n the sample size. For a Gaussian copula, generate independent standard normal vectors, transform them with the symmetric eigensquare-root of a positive definite latent correlation matrix R, and apply the probability integral transform, X_j = F_j^{-1}(Φ(Z_j)). The normal marginal uses the latent normal directly. The available marginal laws are standard normal, Uniform(0,1), Gamma(shape 2, scale 1), and negative binomial (number of failures before 5 successes, success probability 0.5). These parameters are fixed in version 1.0 and apply to every variable. Gamma quantiles are computed by bisection of the exact shape-2 CDF. Negative binomial quantiles use successive probabilities; the normal CDF is a numerical error-function approximation and inverse normal quantiles use bisection. Uniform probabilities are clipped to [10⁻¹², 1−10⁻¹²] to avoid infinite quantiles. This introduces a negligible approximation at the tails. Discrete copulas are not unique.

For Gaussian copula simulations, the same theoretical marginal law is used in both datasets, independently of R. Latent and observed Pearson correlations coincide for standard normal marginals but generally not for nonlinear transformations. A separate nonlinear paired example uses the absolute value of an independent base normal: U₂ = 2Φ(|Z₁|)−1, U₁ = Φ(Z₁). Both are uniform, but U₂ is a deterministic function of U₁. Each adjacent pair is generated similarly; an unpaired final variable is independent. The nonlinear example is not a Gaussian copula. Its displayed latent matrix describes only the independent base normals, not its observed dependence.

The PRNG is Mulberry32 (32-bit seed), with Box–Muller normals. Reference train, comparison train, reference test, and comparison test use separate seeds obtained by adding 0, 1, 2, and 3 multiples of 2654435761 modulo 2³². Distinct streams are used for reproducible independent-sample experiments in the pseudorandom sense. The seed remains fixed when settings change, which allows common random numbers across different configurations but not across the two datasets within one experiment.

## 2. Valid latent correlation matrices

- Independence: R = I.
- Equicorrelation: R = (1−ρ)I + ρ11ᵀ. Positive definiteness requires −1/(p−1) < ρ < 1. Infeasible values are clamped to the allowed interval with a visible notice.
- AR(1): R_ij = ρ^|i−j|, |ρ| < 1.
- Block: diagonal 1, within-group w, between-group b. For 0 ≤ b ≤ w < 1, R = (1−w)I + (w−b)HHᵀ + b11ᵀ, where H is group membership. Infeasible between-group settings are reduced to w and disclosed. Groups are contiguous and as balanced as the integer partition permits. Settings are shared for both block structures.
- One-factor: R = llᵀ + diag(1−l_i²), with l_i = √|ρ| × (0.65 + 0.35 i/(p−1)), zero-based index i. Negative ρ alternates the signs of the loadings. Correlation magnitude is not constant across pairs; ρ controls loading strength.

A symmetric Jacobi eigensolver is used to verify nonnegative eigenvalues and compute the matrix square-root. Tiny negative eigenvalues due to numerical roundoff are clipped only for the square-root. The input families are positive definite by construction. Simulation is limited to p ≤ 32 and n ≤ 1500 for interactive performance.

## 3. Empirical fidelity measures

Sample covariance Σ̂ uses n−1; sample correlations use corresponding marginal standard deviations. When variance is zero, associated sample correlations are undefined and stored as zero as a numerical convention, not as evidence of independence. Constant-column cases are rare in the supplied presets.

| Measure | Definition | Interpretation |
| --- | --- | --- |
| KS_j | sup_x \|F̂_Aj(x) − F̂_Bj(x)\| | Two-sample empirical CDF distance, ties included. |
| Mean marginal KS | Σ_j KS_j / p | Average of the per-variable discrepancies. |
| Covariance Frobenius | √Σ_ij (Σ̂_Aij−Σ̂_Bij)² | Scale-dependent covariance difference. |
| Correlation Frobenius | √Σ_ij (R̂_Aij−R̂_Bij)² | Correlation matrix discrepancy. |
| RV | tr(Σ̂_AΣ̂_B)/√[tr(Σ̂_A²)tr(Σ̂_B²)] | Normalized covariance inner product, equals 1 for proportional nonzero matrices. This is a covariance-matrix RV similarity, not a paired-observation RV analysis. |
| MMD | √[mean(k_AA)+mean(k_BB)−2mean(k_AB)] | Biased empirical maximum mean discrepancy (includes within-sample diagonal terms). |

For MMD, use the first min(n,200) independent observations per dataset. Pool and standardize each variable using the pooled population-style standard deviation (divisor N). For RBF kernel k(x,y)=exp(−‖x−y‖²/(2σ²)), σ² is the upper median of the strictly positive pairwise squared distances in the pooled sample, or 1 if all are zero. MMD is the nonnegative square-root of the biased squared estimate. Because bandwidth and scaling are estimated from the pooled sample, values across different experiments need not be directly comparable. No significance test is performed. A fixed RBF kernel is characteristic: population MMD equals zero if and only if the distributions agree. Empirical MMD is generally positive even under identical distributions. Marginal KS values are likewise nonzero for independent finite samples from the same law. The metrics are descriptive, not combined into a single score.

For bivariate standard normal correlations +r and −r, population marginal KS = 0, covariance and correlation Frobenius distances = 2√2 |r|, and RV = (1−r²)/(1+r²). At r=0.8 these equal 2.2627417 and 0.2195122 respectively. Empirical estimates are expected to differ.

## 4. Geometry and PCA

Use eigenvalue decomposition Σ̂ = VΛVᵀ, with descending eigenvalues. Explained variance for component j is λ_j / Σ λ. The display reports eigenvalues, leading eigenvector loadings and explained variance. The two PCA panels use the reference mean and first two eigenvectors as a common coordinate system, so geometry in the two samples can be compared without rotations or sign changes introduced by separate projections. Eigenvector signs are arbitrary.

For selected variables, covariance ellipses use the sample mean and eigenvectors of their 2×2 covariance submatrix with semiaxis lengths √(5.991 λ_j). These are nominal 95% Gaussian population contours when constructed from population parameters under normality; empirical ellipses are descriptive and nonnormal data need not have 95% coverage.

Principal angles between k-dimensional subspaces use arccos of the singular values of V_A,kᵀ V_B,k (degrees). Singular values are obtained from the eigenvalues of the Gram matrix. Angles are bounded to [0°,90°]. The k-th eigenvalue gap λ_k−λ_(k+1) is displayed. Small gaps can make individual directions unstable. Davis–Kahan bounds relate subspace error to covariance perturbation divided by an appropriate spectral separation; the application does not assert a numerical theorem bound. Population angles are shown only for normal Gaussian copula simulations with nonzero boundary gaps in both matrices. When r is small and nonzero, changing +r to −r in the bivariate example changes the leading population direction by 90° even as the perturbation norm tends to zero. At zero correlation both directions are not individually identifiable.

## 5. Association networks

Construct undirected simple graphs using |R̂_ij| ≥ threshold, i≠j. Exact zero associations are excluded, including at threshold zero. Edges have signed colors and width proportional to absolute correlation; nodes are arranged in the same circular order and sized by degree. The two graphs have fixed comparable initial layouts but are independently zoomable. Density is |E| / [p(p−1)/2]. Connectivity is reported as the number of connected components, including isolates. Preserved, lost and gained edges use unordered node pairs, irrespective of sign; sign reversals among retained edges are separately counted. Jaccard = |E_A∩E_B| / |E_A∪E_B|, undefined for an empty union. A correlation edge is not a regulatory or causal link.

## 6. Statistical learning

The selected Y variable is the response; simple regression uses selected X and multiple/PCR models use all other variables. The data-generating mechanism is the selected joint distribution, not an additional common response model. In the bivariate normal case, Y | X=x is normal with mean ρx and variance 1−ρ²; the population intercept is zero and slope is ρ. This isolates changes in the conditional relationship even though response and predictor population marginals are unchanged.

For each training set, ordinary least squares is computed through the predictor covariance eigendecomposition and a pseudoinverse with eigenvalue threshold max(10⁻¹⁰, λ₁×10⁻¹⁰). PCR uses only the first selected predictor eigenvectors with the same centering and threshold. Coefficients are converted to the original predictor coordinates. No test observations are used to fit or center the model. Separate samples from reference and comparison distributions are used for both test settings. RMSE = √mean((Y−Ŷ)²), test R² = 1−SSE/SST where SST uses the test response mean; negative R² is possible. R² is undefined for a constant test response. Predictor variance retained is displayed for PCR. No hyperparameter tuning or uncertainty estimates are included.

## 7. Biomedical example

The synthetic gene example uses 24 genes in four contiguous groups and common NB(5, 0.5) marginals. Reference uses latent block correlation; the disrupted comparison uses independent latent normals, and the preserved comparison uses the same latent block correlation. Both comparisons are independent samples with the same theoretical gene-level marginals. This is a small illustration of dependence preservation rather than a realistic model of sequencing depth, batch effects, gene-specific dispersions or biological regulatory networks. There is no real patient data.

## 8. Visualization and scope

Histogram bins are shared between reference and comparison; continuous distributions also show Gaussian kernel density estimates using Silverman's normal-reference bandwidth (1.06 s n^−1/5 with population-style s), while NB uses unit-width bins without KDE. ECDFs are right-continuous step functions. Scatter and PCA axes, matrix color scales and network node positions are synchronized at initial rendering. Plots can be explored independently thereafter. All calculations and exports occur in the browser. Results are estimates from small synthetic data, and the tool has not undergone a formal accessibility or scientific production audit.
