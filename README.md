# tiltedTMLE

Targeted maximum likelihood estimation (TMLE) of tilted average treatment effects: the
ATE, ATT, ATC and ATO within a study, the ATE in the internal, external or overlap
population when an internal study is combined with an external covariate-only sample,
and effects for any prespecified tilting function. The arguments follow the `tmle()`
function of the **tmle** package.

## Installation

```r
# install.packages("remotes")
remotes::install_github("rdai1219/tiltedTMLE")
```

## Three functions

| Function | Tilting function | `h` |
|---|---|---|
| `tTMLE_in()` | `h(W) = eta(g(W))`, `g` the propensity score | `"ATE"`, `"ATT"`, `"ATC"`, `"ATO"` or a function of `g` |
| `tTMLE_ex()` | `h(W) = eta(s(W))`, `s` the selection score | `"ATE-I"`, `"ATE-E"`, `"ATE-O"` or a function of `s` |
| `tTMLE_h()`  | prespecified | a vector of weights or a function of `W` |

`tTMLE_in()` updates the propensity score, and `tTMLE_ex()` the selection score, together
with the outcome regression, so their standard errors account for estimating `h`. All three return a
`"tTMLE"` object with `print()` and `summary()` methods.

## Example

```r
library(tiltedTMLE)
set.seed(42)
N <- 1000
W <- data.frame(W1 = rnorm(N), W2 = rbinom(N, 1, 0.5))
D <- rbinom(N, 1, plogis(0.3 - 0.8 * W$W1 + 0.4 * W$W2))     # 1 = internal study
A <- rbinom(N, 1, plogis(0.5 * W$W1 - 0.3 * W$W2))
Y <- rbinom(N, 1, plogis(-0.5 + (0.4 + 0.5 * W$W1) * A + 0.6 * W$W1))
A[D == 0] <- NA                                               # external: covariates only
Y[D == 0] <- NA
int <- D == 1

# The ATT within the internal study
fit <- tTMLE_in(Y[int], A[int], W[int, ], h = "ATT", family = "binomial",
                Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2")
fit
summary(fit)

# The ATE in the external population, from the pooled data
tTMLE_ex(Y, A, W, D, h = "ATE-E", family = "binomial",
         Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2", sform = "D ~ W1 + W2")

# A prespecified tilting function: the ATE in the subgroup W1 > 0
tTMLE_h(Y[int], A[int], W[int, ], h = function(W) as.numeric(W$W1 > 0),
        family = "binomial", Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2")
```

Without formulas, each nuisance function is estimated by super learner and the initial
outcome regression is cross-validated (`cvQinit = TRUE`), as in `tmle()`.

## Features

- Named or user-defined tilting functions.
- Binary outcomes (`family = "binomial"`) and continuous outcomes (`family = "gaussian"`).
- Outcomes missing at random (`Delta`); `add_missing_indicators()` for missing covariates.
- Super learner or `glm()` for each nuisance function, or user-supplied values (`Q`,
  `g1W`, `s1W`, `pDelta1`).
- Influence curve based inference, and a bootstrap (`B`), with nuisance estimates held
  fixed or refit (`B.refit`).
- A Shiny application: `run_app()`.

See `vignette("tiltedTMLE")` for a walkthrough.

## References

Fang, Y. (2026). Targeted learning for tilted average treatment effects.
*Statistics in Biopharmaceutical Research*.

Fang, Y. and He, W. (2026). Targeted learning for externally controlled trials and
beyond. arXiv:2611.28421, <https://arxiv.org/abs/2611.28421>.

Gruber, S. and van der Laan, M. J. (2012). tmle: An R package for targeted maximum
likelihood estimation. *Journal of Statistical Software*, 51(13), 1--35.

## License

MIT (c) Yixin Fang, Weili He, Ran Dai
