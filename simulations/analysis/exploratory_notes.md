## Overview

The IRT-M constrained Bayesian model successfully extends to continuous data.
The model consistently recovers unit (individual)-level latent dimensions from observational data.
Moreover, the results are remarkably robust to heterogeneous distributions, 
with Theta (unit-level dimension distributions) and Lambda MSE (item discrimination parameter)
consistently low even for distributions that deviate from the assumed N(0,1).
Given continuous data, IRT-M outperforms unconstrained IRT, with performance increasing
as sample sizes increase.
The continuous extension produces interpretable results and recovers the latent dimensional structure 
(via correlation of estimated and true lambda near 1).

## Limitations

A primary tradeoff for the continuous extension is that the lambda uncertainty quantification needs refinement.
Under sparse M-matrices, the credible interval estimation is consistently too narrow. 
This is a known consequence of the sampler being able to accommodate heterogeneous distributions
while allowing for sparse M-Matrices. On the balance, the expected use cases prioritize the ability to
ingest data with multiple distributional forms and to allow for sparse M-Matrix coding (in which some features are only associated with a subset of target dimensions).
Data augmentation that preserves credible interval coverage is a known area for future work; 
in the meantime users are advised that discrimination structure is largely unaffected
however, IRT-M is not advised for research designs that require quantification of uncertainty for item-level discrimination.

## Simulation Design


Distribution Conditions
We tested performance across seven homogeneous distribution types where all items follow the same distribution family, plus two heterogeneous conditions where items follow different distributions. The homogeneous conditions include standard normal (baseline), heavy-tailed Student's t with 3 degrees of freedom (to test robustness to outliers), skewed normal with skewness parameter 5 (to test asymmetry tolerance), bounded uniform on an interval (to test support restrictions), and a mixture distribution combining 90% standard normal with 10% wide normal (variance 25) to test multimodality. We also included log-normal and power-law (Pareto with shape 2) distributions as extreme boundary cases, though our prior work identified these as likely to violate the Gaussian measurement model assumptions.
The heterogeneous conditions test the key innovation of column-wise quantile-based anchor scaling. The "hetero_balanced" condition cycles through normal, heavy-t, skewed, bounded, and mixture distributions across the K items, while "hetero_moderate" uses only normal, skewed, and mixture. These conditions represent realistic scenarios where different organizational measures (e.g., counts, rates, durations) might exhibit different distributional properties even while sharing underlying latent structure.

#### Data Generating Process
We simulated continuous item response data from a multidimensional IRT model to evaluate the performance of the IRT-M continuous extension under varying conditions of sample size, dimensionality, and distributional heterogeneity. For each simulated dataset, we generated latent person positions θ ∈ ℝ^d for N individuals and item discrimination parameters λ ∈ ℝ^d for K items, along with item difficulty parameters b ∈ ℝ.

The latent covariance structure was constructed by generating a random d × d matrix with elements drawn from Uniform(-1, 1), symmetrizing it, and converting to a correlation matrix. Person positions were then drawn from a multivariate normal distribution θᵢ ~ MVN(0, Σ) where Σ is this correlation matrix. Item discrimination parameters were independently drawn as λⱼ ~ MVN(0, I_d) and difficulty parameters as bⱼ ~ N(0, 1).

For each person-item pair, we computed the latent propensity μᵢⱼ = λⱼᵀθᵢ - bⱼ and generated the observed continuous response Yᵢⱼ by transforming μᵢⱼ through one of several distribution families described below. This approach allows us to test whether the method can recover interpretable latent structure from continuous observational data not originally generated for dimensional analysis, which represents the intended use case for applying IRT-M to organizational records, supply chain metrics, or other naturally continuous measurements.

The true M-matrix was constructed as M[:,:,k] = diag(d) × sign(λₖ), encoding the known directional relationship between each item and the latent dimensions. In applied settings, this M-matrix would be estimated from domain knowledge or exploratory analysis; here we treat it as known to isolate the performance of the continuous extension itself.


#### Estimation Methods
We compared two estimation approaches to isolate the contribution of the M-matrix constraints. Our main method uses the irt_m() function with the true M-matrix as input. This method implements column-specific quantile-based anchor generation, placing extreme synthetic observations at the 0.1st and 99.9th percentiles of each item's observed distribution for anchor points corresponding to extreme latent positions. These anchors constrain the sign and approximate scale of item-dimension relationships without requiring the observed data to naturally contain extreme respondents. The comparison method, labeled "unconstrained," fits a standard multidimensional IRT model without M-matrix constraints or anchor points, representing the approach a researcher would take if treating the continuous data as generic factor analysis input without leveraging directional knowledge.

Both methods use the Bayesian MCMC sampler from the `IRTM` package. Implemented in C++ the sampler produces Gibbs updates for unit-level \theta positions, item (feature) discriminations \lambda, and item (feature) difficulties \beta. 

The unconstrained method faces standard rotational indeterminacy and relies on post-hoc alignment to the true parameters for evaluation, while the `irt_m` method uses M-matrix constraints to identify the solution during estimation.

#### Simulation Conditions

We simulated datasets via a grid with sample size (N) \in {50, 100, 500, 1000}, item counts (K) \in {5, 10, 20} features, and latent dimensions (d) \in {2, 3, 5}. For each {N, K, d} combination, we generated ten iterations, resulting in 9,720 total simulation runs.

We chose these parameter combinations to approximate potential use cases. Our range covers small datasets (N=50, K=5) through designs that map onto larger survey or observational data applications (N=500, K=20). We test both low-dimensional recovery (d=2) and higher-dimensional structure (d=5) that would be challenging without dimensional constraints.
 
### Distributions:

All estimations used 1,000 burn-in iterations and retained 5,000 post-burn-in samples with no thinning. We set the random seed to 1207 for reproducibility. The simulation was implemented in R and executed in parallel using the parallel package, with each condition assigned to a separate core to enable overnight batch processing.

## Performance Metrics

We evaluated performance using multiple metrics that assess different aspects of recovery. Theta mean squared error (MSE) measures the average squared distance between true and estimated latent positions after optimal Procrustes alignment, capturing how well person locations are recovered. Lambda MSE similarly measures discrimination parameter recovery, while lambda correlation assesses whether the rank ordering and relative magnitudes of discrimination parameters are preserved even if absolute scale differs.

Coverage metrics test whether nominal 95% Bayesian credible intervals contain the true parameter values at the expected rate. Well-calibrated posteriors should achieve approximately 0.95 coverage; systematic under-coverage indicates overconfident interval estimates, while over-coverage suggests overly diffuse posteriors. We compute separate coverage rates for theta and lambda parameters.
Convergence diagnostics include Geweke's z-score testing for systematic drift between the first and last portions of the chain, effective sample size (ESS) measuring the number of independent draws captured by the autocorrelated MCMC samples, and the Gelman-Rubin R-hat statistic (though with single chains, this primarily detects within-chain instabilities). These diagnostics identify runs where the sampler failed to adequately explore the posterior, which can occur under severe model misspecification or poorly-conditioned M-matrix structures.

##Results

IRTM method demonstrates strong structural recovery (low theta and lambda MSE, high lambda correlation) across most conditions. It has particular advantages in the heterogeneous distribution settings where column-wise anchor scaling adapts to item-specific distributional properties. We anticipate challenges in the log-normal and power-law conditions where extreme right skew violates the Gaussian measurement model assumptions. Lambda coverage may show systematic under-coverage due to known limitations in uncertainty quantification when M-matrices contain sparse patterns, though this does not affect point estimation quality. The unconstrained method should perform comparably under homogeneous normal conditions but struggle with rotational ambiguity and heterogeneous distributions where global standardization approaches fail.

## Results

