# prism

**Do two species rise and fall together?** Sequencing tells you what share of a sample each species occupies. To learn how their absolute abundances vary together, you also need to know something about the total number of cells.

[Why you need it](#why-you-need-prism) · [Install](#install) · [Quick start](#quick-start) · [What to tell prism](#what-you-can-tell-prism-about-the-total) · [How it works](#how-prism-works) · [Read the result](#read-the-result) · [Reference](#reference)

`prism` is an R package that estimates **bounds on the covariance of log absolute abundances** for every pair of features. Start with a count matrix, then add bounds on how the total varies or supply measured totals. The default bootstrap gives a 95% interval for each pair and reports whether it includes zero.

## Why you need prism

<picture>
<source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/1_why_prism_still.png">
<img src="docs/readme/1_why_prism.gif" width="860" alt="An explanation in four parts. The question: do species A and C rise and fall together? The missing total: in 100 simulated samples the log shares of A and C have covariance −0.23, but once each sample's total is put back the log cell counts have covariance +0.80. The model: each count is a share times a total, so the covariance is the covariance of the log shares, plus sigma times (s_A rho_A + s_C rho_C), plus sigma squared. What is known: the shares give the first covariance, −0.230, and the SDs, 0.568 and 0.629. They do not give sigma or the two correlations with the total.">
</picture>

**The sign can reverse.** Across 100 simulated samples, the estimated covariance of the log shares of A and C is **−0.23**. Multiply those same shares by each sample’s total number of cells and the covariance of the log abundances is **+0.80**. A species can make up a smaller share of a larger community and still have more cells.

On the log scale, the same log total is added to both species’ log shares. Expanding the covariance gives

```math
\Sigma_{AC} = \Sigma^{\mathrm{rel}}_{AC} + \sigma\,(s_A\,\rho_A + s_C\,\rho_C) + \sigma^2
```

| Symbol | What it is | Do the shares tell you? |
|---|---|---|
| $\Sigma_{AC}$ | covariance of the log cell counts of A and C, which is what you want | No |
| $\Sigma^{\mathrm{rel}}_{AC}$ | covariance of the log shares | Yes |
| $s_A$ and $s_C$ | standard deviations of the log shares | Yes |
| $\sigma$ | standard deviation of the log total across samples | **No** |
| $\rho_A$ and $\rho_C$ | correlations of each log share with the log total | **No** |

The variance of the log total always adds to the covariance. The correlation term can reinforce or offset it. More samples can improve estimates of the log shares, but the shares alone cannot identify either of the last two rows.

## Install

```r
install.packages(c("remotes", "ECOSolveR"))
remotes::install_github("maxwellkonnaris/prism")
```

`ECOSolveR` is needed when you give a range for the correlations. `CVXR` is only needed in a [few special cases](#optional-packages).

## Quick start

Recreate the study in the animations with 3 species, 100 samples and 10,000 reads per sample. Sequencing depth is fixed here, even though the number of cells varies across samples.

```r
library(prism)

set.seed(1)
n <- 100

shares <- exp(rbind(A = rnorm(n, 0, 0.8), B = rnorm(n, 0, 0.4), C = rnorm(n, 0, 0.8)))
shares <- prop.table(shares, 2)                      # each sample sums to 1
log_total <- rnorm(n, mean = log(1e10), sd = 1)      # natural log of cells per sample

counts <- apply(shares, 2, function(p) rmultinom(1, 10000, p))
dimnames(counts) <- list(c("A", "B", "C"), paste0("sample", 1:n))
```

Supply nonnegative integer counts with **species in rows and samples in columns**. For this first analysis, set aside the simulated totals. Suppose the SD of the log total is between 0.75 and 1.25 and each log share has a correlation between −0.2 and 0.2 with the log total.

```r
fit <- prism(counts, sigma_L = 0.75, sigma_U = 1.25, rho_L = -0.2, rho_U = 0.2)

fit$pairwise[, c("feature_i", "feature_j", "ci_lower", "ci_upper", "covers_zero", "q_value")]
```

```text
  feature_i feature_j   ci_lower ci_upper covers_zero    q_value
1         A         B 0.28815412 1.851944       FALSE 0.00149925
2         A         C 0.05869222 1.676642       FALSE 0.00199900
3         B         C 0.20937283 1.782223       FALSE 0.00149925
```

For A and C, the 95% interval runs from **0.06 to 1.68**. Both endpoints are positive, so the data support a positive covariance under these assumptions. How much of that conclusion depends on the correlation bounds?

## What you can tell prism about the total

<picture>
<source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/2_what_to_tell_prism_still.png">
<img src="docs/readme/2_what_to_tell_prism.gif" width="860" alt="The same counts analyzed four ways. With no information about the total, the 95% interval for A and C runs from −0.37 with no upper limit, so the sign is not settled. With sigma between 0.75 and 1.25 it runs from −0.14 to 2.09, still not settled. Adding correlations within ±0.2 gives 0.06 to 1.68, which is positive. With measured totals it is 0.53 to 1.07, also positive. The true population covariance, 0.75, is inside all four.">
</picture>

The counts are the same in every row. Only the information about the total changes.

| You know | Call | 95% interval for A and C | Sign |
|---|---|---|---|
| Nothing | `prism(counts)` | −0.37 to no upper limit | Not settled |
| How much the totals vary | `prism(counts, sigma_L = 0.75, sigma_U = 1.25)` | −0.14 to 2.09 | Not settled |
| That, and how shares move with the total | `prism(counts, sigma_L = 0.75, sigma_U = 1.25, rho_L = -0.2, rho_U = 0.2)` | 0.06 to 1.68 | **Positive** |
| The total in each sample | `prism(counts, scale = log_total)` | 0.53 to 1.07 | **Positive** |

**The correlation bounds change the conclusion.** With only the limits on `sigma`, the interval still includes zero. Restricting each `rho` to ±0.2 limits how much the correlation term can offset the positive contribution of the log total’s variance. The lower endpoint moves from −0.14 to +0.06.

All four intervals contain the simulated population covariance of approximately +0.75. The +0.80 above is the estimate in these 100 samples. For comparison, the 95% interval for the covariance of the **log shares** is −0.31 to −0.15.

### Choosing limits for sigma

`sigma` is the standard deviation of the **natural log** of the total. Two samples one standard deviation apart on the log scale differ in total by a factor of `exp(sigma)`.

| `sigma` | 0 | 0.25 | 0.5 | 0.75 | 1 | 1.25 | 1.5 |
|---|---|---|---|---|---|---|---|
| Totals differ by a factor of | 1 | 1.3 | 1.6 | 2.1 | 2.7 | 3.5 | 4.5 |

Studies that measured totals in similar samples are a good source for these limits.

### Choosing limits for rho

`rho` is the correlation between a species' log share and the log total.

- With **negative** correlation, the species tends to take up a smaller share in samples with larger totals.
- With **positive** correlation, it tends to take up a larger share.
- A correlation **near zero** indicates little linear association on the log scale.

For each of `rho_L` and `rho_U`, give one number for all species or one per retained species in row order. Supply both `sigma_L` and `sigma_U` whenever you specify correlation bounds.

### Using measured totals

Supply one log total per sample in the same order as the columns of `counts`. For technical replicates, use a matrix with samples in rows and replicates in columns.

> [!IMPORTANT]
> Pass totals on the **natural log** scale. For raw measurements, use `scale = log(totals)`. If the values are already natural logs, use `scale = log_total`. `prism()` assumes you supplied natural logs and cannot detect a wrong log base on its own.

Use `prism_scale_diagnostics(log_total)` to check for unusually large variation or influential outliers. If you also have the original measurements, `prism_scale_diagnostics(log_total, raw_values = totals)` checks the log base. These checks leave the data unchanged.

## How prism works

<picture>
<source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/3_how_prism_works_still.png">
<img src="docs/readme/3_how_prism_works.gif" width="860" alt="Five steps. Resample: draw 100 samples with replacement, keeping each sample's counts and total together. Shares: draw the shares of each sample from a Dirichlet distribution based on its counts, then compute the covariance and SDs of the log shares. The range: find the smallest and largest covariance over every sigma and rho you allowed, here 0.12 to 1.60. Repeat 2,000 times and take the 2.5th percentile of the lower ends and the 97.5th percentile of the upper ends, giving 0.06 to 1.68. Read the result: one row per pair of species.">
</picture>

By default, `prism()` uses the following steps.

1. **Resample.** Draw samples with replacement. A sample's counts and its measured total always stay together.
2. **Draw the shares.** Counts only estimate the shares, so each redraw takes them from a Dirichlet distribution based on the counts.
3. **Find the range.** Compute the smallest and largest covariance over every `sigma` and `rho` you allowed. Correlations that contradict the shares are left out.
4. **Repeat** 2,000 times.
5. **Take the outer ends.** The interval runs from the 2.5th percentile of the lower ends to the 97.5th percentile of the upper ends.

The **identification interval** in step 3 shows what the assumptions allow for one draw. The **bootstrap interval** in step 5 also reflects variation across samples and uncertainty in the estimated shares. Even with arbitrarily many samples, the identification interval can remain wide if little is known about the total.

## Read the result

Start with `fit$pairwise`, which has one row per pair.

| Column | How to read it |
|---|---|
| `ci_lower`, `ci_upper` | the interval for the covariance of the log absolute abundances |
| `covers_zero` | `FALSE` means the interval excludes zero. Check the endpoints to see which sign it supports |
| `bootstrap_positive_frequency`, `bootstrap_negative_frequency` | the fraction of redraws whose whole range was above, or below, zero |
| `p_value`, `q_value` | bootstrap p-value for a zero covariance and its multiple-testing adjustment (Benjamini–Hochberg by default) |

These are pairwise intervals. Different pairs can reach their endpoints at different values of `sigma` and `rho`, so the matrix of lower or upper endpoints need not be a valid covariance matrix.

**The conclusion is only as good as the limits.** If the real `sigma` or `rho` falls outside what you allowed, the interval can miss the truth. Reconsider it too if the counts are a poor guide to the shares, or if the samples cannot be treated as interchangeable.

## Reference

<details>
<summary><b>Statistical target</b></summary>

Let `W_d` denote the absolute abundance of feature `d`, `P_d` its share of the total, and `U` the natural log of that total. The target for pair `(i, j)` is the population covariance of their log absolute abundances.

```text
log W_d = log P_d + U

Cov(log W_i, log W_j)
  = Sigma_rel[i,j] + sigma * (s_i * rho_i + s_j * rho_j) + sigma^2
```

Here `Sigma_rel` is the covariance matrix of log shares, `s_d = sqrt(Sigma_rel[d,d])`, `sigma = SD(U)` and `rho_d = Cor(log P_d, U)`. When the total is constant, the covariance reduces to `Sigma_rel[i,j]`.

</details>

<details>
<summary><b>Everything <code>scale</code> accepts</b></summary>

Choose one of the following inputs. The shorthand bounds can only be used when `scale` is `NULL`.

| `scale` | Regime | Result |
|---|---|---|
| `NULL` (default), with no `sigma_L`, `sigma_U`, `rho_L` or `rho_U` | unbounded scale | finite lower bound, infinite upper bound |
| `prism_scale_bounds()`, or the `sigma_L`/`sigma_U`/`rho_L`/`rho_U` shorthand | fixed bounds, no measured totals | sharp bounds after a compatibility check |
| numeric vector or matrix, on the log scale | `sigma` and `rho` estimated from the measurements in each bootstrap draw | technical replicates are bootstrapped within subject and averaged |
| `prism_scale_log()` | the same log-scale data with non-default estimation settings | as above |

- Bare vectors and matrices use point estimates of `sigma` and `rho` within each draw. Use `prism_scale_log()` only to change those settings. Setting `ci_level > 0` adds chi-square and Fisher-z intervals inside every draw, and is restricted to the explicit `experimental_ci = TRUE` sensitivity analysis mode.
- With constant log totals or `sigma_U = 0`, both endpoints equal `Sigma_rel` within each draw. The correlations are undefined and drop out of the calculation.
- `sigma` bounds are checked against `[0, Inf)` and `rho` bounds against `[-1, 1]`. Supplying `rho_L`/`rho_U` without `sigma_L`/`sigma_U` is an error.

</details>

<details>
<summary><b>How the bounds are computed</b></summary>

A fixed `rho` vector must keep the augmented covariance matrix `[[Sigma_rel, u], [u', 1]]`, with `u = sqrt(diag(Sigma_rel)) * rho`, positive semidefinite. A genuine `rho` interval must contain at least one such feasible point. For each `Sigma_rel`, the package checks feasibility using a closed-form shortcut, a supplied `rho_witness`, an L-BFGS-B search (full rank), or CVXR (rank deficient and no witness works).

For a genuine `rho` interval, `prism` computes the exact support values

```text
m_ij = min (s_i * rho_i + s_j * rho_j)
M_ij = max (s_i * rho_i + s_j * rho_j)
```

over the same globally feasible ellipsoid-box intersection. These values are propagated through the bounded-`sigma` quadratic to obtain sharp entrywise covariance endpoints. This second-order-cone problem goes directly to ECOS. Closed-form certificates avoid the solver when the ellipsoid optimum already lies inside the `rho` box, and a box symmetric about zero requires only one solved direction per matrix entry.

To isolate the uncertainty about the total, use `cov_bounds()` with a single estimate of the log-share covariance matrix. Here we add half a read per species before computing shares from the [quick start](#quick-start) counts.

```r
log_shares <- log(prop.table(counts + 0.5, 2))
bounds <- cov_bounds(
  cov(t(log_shares)),
  sigma_L = 0.75, sigma_U = 1.25, rho_L = -0.2, rho_U = 0.2
)
round(c(bounds$lower["A", "C"], bounds$upper["A", "C"]), 2)
# [1] 0.15 1.63
```

For this fixed estimate, the identification interval is **0.15 to 1.63**. With the same bounds on `sigma` and `rho`, the bootstrap in `prism()` gives **0.06 to 1.68**.

```mermaid
flowchart TD
    A["Estimate log-share covariance for one draw"] --> B{"What is known about the total?"}
    B -->|"Counts only"| C["Find the lower bound and leave the upper bound infinite"]
    B -->|"Measured totals"| D["Estimate scale SD and correlations from paired samples"]
    B -->|"Fixed bounds"| E["Check joint feasibility and optimize over the allowed values"]
    C --> F["Record endpoints for each pair"]
    D --> F
    E --> F
    F --> G["Combine endpoints across draws in prism()"]
```

</details>

<details>
<summary><b>Composition estimators</b></summary>

The default draws each sample’s composition independently from a Dirichlet distribution with parameters `concentration * (counts[, n] + pseudocount)`.

```r
prism_composition_dirichlet(pseudocount = 0.5, concentration = 1)
```

Use the fixed estimator to hold the pseudocount-adjusted proportions fixed within each sample.

```r
prism_composition_fixed(pseudocount = 0.5)
```

A custom estimator supplies a `fit` function and a `draw` function.

```r
my_estimator <- prism_composition_estimator(
  name = "my_model",
  fit = function(counts, n_draws, seed, verbose) {
    # Called once, on the full (unresampled) counts. Return fitted state.
  },
  draw = function(fit, draw) {
    # Return one finite, positive D x N composition matrix for draw index `draw`.
  }
)
```

Pass the estimator to `prism()` with `composition =`. The package checks each draw and normalizes its columns to sum to one. With a custom estimator, `fit()` and `draw()` control resampling. Keep the sample columns aligned with any measured totals. The package still resamples technical replicates within samples when present.

</details>

<details>
<summary><b>Bootstrap, memory and parallel runs</b></summary>

With the built-in estimators, `bootstrap = TRUE` (or `"both"`) resamples each sample’s counts together with its measured total. `bootstrap = FALSE` (or `"none"`) holds the samples fixed. The Dirichlet estimator still draws new shares, and technical replicates are still resampled within samples. Check `fit$diagnostics$sampling` for the requested and completed draw counts.

```r
fit <- prism(
  counts,
  sigma_L = 0.75, sigma_U = 1.25, rho_L = -0.2, rho_U = 0.2,
  S = 2000,         # number of redraws
  workers = 4,      # redraws evaluated at the same time
  stream = TRUE,    # keep redraws on disk instead of in memory
  seed = 1
)
```

- **Memory.** Use `stream = TRUE` to store draws in temporary files. Streaming also starts automatically when estimated memory use exceeds `stream_memory_limit` (2 GB by default).
- **Parallel runs.** With a fixed seed, changing `workers` preserves draw order and results. The package runs draws in batches using forked processes on Unix-like systems and a PSOCK cluster on Windows. Only the parent process writes the stream files.
- **Solver.** The default `rho_backend = "ecos"` uses ECOS directly. For comparison, use `rho_backend = "cvxr", solver = "ECOS", workers = 1`.

</details>

<details>
<summary><b>The full result object</b></summary>

`prism()` returns a `prism_result` object.

| Field | Contents |
|---|---|
| `ci_lower`, `ci_upper` | Symmetric matrices of interval endpoints |
| `pairwise` | One row per distinct off-diagonal pair, including intervals, sign counts and frequencies, p-values and q-values |
| `pairwise_rel` | Intervals for log-share covariances, including the diagonal |
| `diagnostics` | Dimensions, dropped samples and features, draw counts and streaming settings |
| `parameters` | Estimator and computational settings |
| `draws` | With `return_draws = TRUE`, the lower, upper and relative covariance matrices indexed by draw and pair, plus `pair_index` |

Without sample bootstrapping, `p_value`, `q_value` and bootstrap sign frequencies are `NA`. The `covers_zero` column still reports whether the interval includes zero. With bootstrapping, the two-sided p-value uses the opposing tails of the per-draw intervals to test against `[-delta, delta]`. The default is `delta = 0`.

</details>

<a id="optional-packages"></a>
<details>
<summary><b>Optional packages</b></summary>

| Package | When you need it |
|---|---|
| `ECOSolveR` | you give a range for `rho` (`rho_L` below `rho_U`) |
| `CVXR` | you select `rho_backend = "cvxr"`, or a rank-deficient `Sigma_rel` requires a feasibility check that neither zero nor a supplied witness resolves |

</details>

<details>
<summary><b>When prism stops with an error</b></summary>

- Counts must be finite, nonnegative integers. Use a positive pseudocount if the matrix contains zeros.
- At least two samples and two features must remain after filtering. Every retained log share must have positive variance.
- Supply both `sigma` bounds when specifying `rho` bounds. The full vector of correlations must be jointly feasible in every draw.
- Custom estimators must return a positive, finite matrix with one row per feature and one column per sample.
- If a solver is unavailable, check the [optional packages](#optional-packages) above.

</details>

<details>
<summary><b>Rebuild the animations</b></summary>

```sh
Rscript docs/readme/readme_example.R docs/readme
python docs/readme/make_readme_gifs.py docs/readme
```

Run both commands from the repository root after installation. The [R script](docs/readme/readme_example.R) runs the four analyses and saves the results. The [Python script](docs/readme/make_readme_gifs.py) uses `numpy`, `matplotlib` and `pillow` to draw the animations and their reduced-motion stills.

</details>

## License

MIT. See [LICENSE](LICENSE).
