# Ordinal outcome generation under a proportional odds model

rpom generates ordinal outcomes with categories `1, ..., length(props)`
under a proportional odds model with logit link (default), i.e. with
\\logit P(Y \le k) = \alpha_k - \eta\\, or under the corresponding
cumulative probit model, i.e. with \\\Phi^{-1}(P(Y \le k)) = \alpha_k -
\eta\\, where the cut-points (e.g., \\\alpha_k = logit(p_1+...+p_k)\\
for the logit link) are defined by the baseline category proportions
`props` and \\\eta\\ is the linear predictor (in the absence of an
intercept and additional predictors, the log odds ratio with respect to
baseline). Positive values of `eta` thus shift the outcome towards
higher categories, matching the parametrisation of the INLA family `pom`
(and of [polr](https://rdrr.io/pkg/MASS/man/polr.html)). It is meant to
be used as the outcome generating function in argument `var` of
[batss.glm](batss.glm.md) together with `family = "pom"` and
`link = "identity"`, in which case [batss.glm](batss.glm.md) passes the
linear predictor to `eta` and fits the model with the same `cdf`
(provided via '`var.control`', e.g.,
`var.control = list(y = list(props = rep(0.1, 10), cdf = "probit"))`).

## Usage

``` r
rpom(n, props, eta, cdf = "logit")
```

## Arguments

- n:

  the number of observations to generate.

- props:

  a vector of baseline category probabilities (summing to 1), to be
  provided via '`var.control`' in [batss.glm](batss.glm.md). INLA's
  `pom` family accepts at most 10 categories.

- eta:

  a vector of length `n` (or a scalar, then used for all `n`
  observations) of linear predictor values.

- cdf:

  a character string, either `"logit"` (default; proportional odds
  model) or `"probit"` (cumulative probit model), corresponding to the
  options of `control.pom` of the INLA family `pom`.

## Value

rpom returns an integer vector of length `n` with values in
`1, ..., length(props)`.

## See also

[`batss.glm()`](batss.glm.md)

## Examples

``` r
table(rpom(1000, props = rep(0.1, 10), eta = 0))
#> 
#>   1   2   3   4   5   6   7   8   9  10 
#>  95  91 101 101 116 100  92 108  97  99 
table(rpom(1000, props = rep(0.1, 10), eta = 0.4))
#> 
#>   1   2   3   4   5   6   7   8   9  10 
#>  61  69  78  85 111  80 110 121 138 147 
table(rpom(1000, props = rep(0.1, 10), eta = 0.25, cdf = "probit"))
#> 
#>   1   2   3   4   5   6   7   8   9  10 
#>  50  83  81  86 103 103 110 117 130 137 
```
