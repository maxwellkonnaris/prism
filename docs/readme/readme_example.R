# The worked example in the README. Run from anywhere:
#   Rscript docs/readme/readme_example.R [output_folder]
# Prints every result quoted in README.md and writes the CSV files that
# make_readme_gifs.py draws from. Needs prism and ECOSolveR.
library(prism)
out <- commandArgs(trailingOnly = TRUE)
out <- if (length(out)) out[1] else "docs/readme"

# ---- the simulated study (same lines as the README) --------------------------
set.seed(1)
n <- 100

shares <- exp(rbind(A = rnorm(n, 0, 0.8), B = rnorm(n, 0, 0.4), C = rnorm(n, 0, 0.8)))
shares <- prop.table(shares, 2)                      # each sample sums to 1
log_total <- rnorm(n, mean = log(1e10), sd = 1)      # cells per sample, usually unknown

counts <- apply(shares, 2, function(p) rmultinom(1, 10000, p))
dimnames(counts) <- list(c("A", "B", "C"), paste0("sample", 1:n))

# ---- the four things you can tell prism about the total ----------------------
fits <- list(
  nothing  = prism(counts, return_draws = TRUE),
  sigma    = prism(counts, sigma_L = 0.75, sigma_U = 1.25, return_draws = TRUE),
  both     = prism(counts, sigma_L = 0.75, sigma_U = 1.25, rho_L = -0.2, rho_U = 0.2,
                   return_draws = TRUE),
  measured = prism(counts, scale = log_total, return_draws = TRUE)
)
options(width = 150)
for (nm in names(fits)) { cat("\n==", nm, "==\n"); print(fits[[nm]]$pairwise, digits = 3) }
cat("\n"); print(fits$both)

# ---- the truth, known only because the study is simulated --------------------
set.seed(2)
big <- exp(rbind(rnorm(2e6, 0, 0.8), rnorm(2e6, 0, 0.4), rnorm(2e6, 0, 0.8)))
true_rel <- cov(t(log(prop.table(big, 2))))
true_cov <- true_rel + 1^2                           # total is independent of the shares, SD 1
cat("\ntrue covariance of log shares, A and C:", true_rel[1, 3],
    "\ntrue covariance of log cells,  A and C:", true_cov[1, 3], "\n")
S <- cov(t(log((counts + 0.5) / rep(colSums(counts + 0.5), each = 3))))
cat("estimated covariance of log shares:\n"); print(S)
cat("in the simulated samples: SD of log total", sd(log_total),
    " correlations", cor(t(log(shares)), log_total), "\n")

# ---- files for the animations ------------------------------------------------
write.csv(data.frame(sample = 1:n, t(counts), log_total), file.path(out, "example_data.csv"), row.names = FALSE)
pairs <- do.call(rbind, lapply(names(fits), function(nm) cbind(input = nm, fits[[nm]]$pairwise)))
write.csv(pairs, file.path(out, "example_results.csv"), row.names = FALSE)
idx <- fits$both$draws$pair_index
k <- which(idx$feature_i == "A" & idx$feature_j == "C")
write.csv(data.frame(rel = fits$both$draws$rel[, k], lower = fits$both$draws$lower[, k],
                     upper = fits$both$draws$upper[, k]), file.path(out, "example_draws.csv"), row.names = FALSE)
write.csv(data.frame(true_rel = true_rel[1, 3], true_cov = true_cov[1, 3]),
          file.path(out, "example_truth.csv"), row.names = FALSE)

# The first bootstrap draw of the third fit, step by step (used in "How it works").
set.seed(1)
draw_seed <- sample.int(.Machine$integer.max, 2000)[1]
set.seed(draw_seed)
picked <- sample.int(n, n, replace = TRUE)
drawn <- matrix(rgamma(3 * n, shape = counts[, picked] + 0.5), 3)
drawn <- prop.table(drawn, 2)
stopifnot(all.equal(cov(log(drawn[1, ]), log(drawn[3, ])), fits$both$draws$rel[1, k]))
write.csv(data.frame(picked, reads = t(counts[, picked]), share = setNames(data.frame(t(drawn)), c("A", "B", "C"))),
          file.path(out, "example_first_draw.csv"), row.names = FALSE)
cat("\nrelative CI for A and C:\n"); print(subset(fits$nothing$pairwise_rel, feature_i == "A" & feature_j == "C"))
