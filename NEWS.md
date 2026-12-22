
## Version 2.1.3

-   Fixes to minor bugs detected by Gemini 4 Neon and Claude 
    Opus 5.5 in version 2.1.2 of `batss.glm`, `batss.surv`, 
    `batss.combine`, `summary.batss`, `plot.batss`, `RAR.trippa` and 
    internal functions
-   `batss.surv` with `n.max`: patients recruited in place of those 
    exceeding `n.max` reused the random numbers of earlier patients 
    of the same batch (e.g., identical event times); this changes the 
    results of trials in which an arm reaches `n.max`

## Version 2.1.2

-   More extensive argument checks, now shared by `batss.glm` and
    `batss.surv` (e.g., on `interim$recruited`, `N`, `prob0`, 
    `which` and `alternative`), with clearer error messages
-   Fixes to minor bugs in `batss.glm` and `batss.surv`, including:
    -   `eff.trial.control` and `fut.trial.control` passed to the
        trial-level rules in `batss.surv`
    -   vector `delta.RAR` accepted in `batss.surv`
    -   every look below `N` kept with `recruited = list(m0 = , m = )`
        in `batss.glm`
    -   `summary` and `plot` work for fixed designs
-   `batss.surv`: the `var` functions receive `n`
-   Minor updates in the documentation

## Version 2.1.1

-   Minor updates in the documentation

## Version 2.1.0

-   Ordinal outcomes in `batss.glm` (contributed by Arlene Jiang, 
    The Hospital for Sick Children, Toronto):
    -   `family = "pom"` fits INLA's proportional odds model 
        (at most 10 categories)
    -   new function `rpom` generating ordinal outcomes 
        under a proportional odds model from baseline category 
        proportions and the linear predictor, with logit (default) 
        or probit cumulative link (`cdf = "probit"` in `var.control`, 
        then also used in the INLA fit)
    -   no model is fitted (and no decision made) at a look where 
        a single outcome category has been observed so far
-   Fixes to `batss.glm`:
    -   `interim = NA` now specifies a fixed (non-adaptive) design
        with a single look at the maximum sample size `N`
    -   `eff.trial.control` and `fut.trial.control` are now passed
        to the trial-level stopping rules
    -   a vector `delta.RAR` (one value per look) is now accepted
    -   corrected warning when `prob0` does not sum to 1 (only 
        given when all values are below 1, i.e., probabilities)
-   Fix to the handling of variables in `batss.glm`: `model` may 
    include  interactions and `I()` terms; the check that each 
    variable of `model` has a generating function in `var` now works
-   Fix to `batss.combine` for designs with a single target 
    parameter
-   Minor updates in the documentation

## Version 2.0.6

-   Fixes a bug in `batss.surv` (reported by Stina Zetterstrom) that
    required intervention groups to be listed in alphabetical order
    in `prob0` for the corresponding allocation probabilities to be
    correctly assigned when using RAR.  

## Version 2.0.5

-   Resolution of bugs affecting censoring in some scenarios. 

## Version 2.0.4

-   Minor improvement to `summary.batss` to handles case 
    with only one treatment arm (thanks to Trinh, N.-D. 
    for the feedback)

## Version 2.0.3

-   Resolution of bugs affecting censoring in some scenarios. 

## Version 2.0.2

-   Add LICENCE.txt and README.md files

## Version 2.0.1

-   Minor improvements to internal/generic functions

## Version 2.0.0

-   New `batss.surv` function for time-to-event endpoints: 
    `batss.surv` creates `batss` class objects of type `surv` with 
    dediacted `print`, `summary` and `plots` methods. 
-   Update of the website: 
    -   New 'Survival endpoint' example
    -   New 'Interim schedule' page
    -   Improved 'Priors' page now including information specific
        to survival endpoints

## Version 1.2.1

-   Fixes a bug in `batss.glm` (reported by Stina Zetterstrom) that
    required intervention groups to be listed in alphabetical order
    in `prob0` for the corresponding allocation probabilities to be
    correctly assigned when using RAR. 

## Version 1.2.0

-   Improvements to `batss.glm`:
    -   `interim = NA` now specifies a fixed (non-adaptive) design
        with a single look at the maximum sample size `N`
    -   better warnings
-   Fixes to minor bugs detected by Claude (Opus 4.6) in version 1.1.1 of
    `batss.glm`, `batss.combine`, `summary.batss`, `plot.batss` and 
    internal functions, including a fix to `eff.trial.control` and 
    `fut.trial.control` being ignored in trial-level stopping decisions 

## Version 1.1.0

-   Improvements to `summary.batss`, that now 
    -   works with additional predictors to the treatment effect 
    -   allows to save outputs (as objects of class `summary.batss`
        with corresponding `print` function)
-   Improvements to `plot.batss`, that now includes
    -   a violin plot of sample sizes per group,
    -   a barplot of the probability of stopping the trial at each look
-   Update of the website: new 'ANCOVA' and 'Parallelisation' pages 

## Version 1.0.1

-   New website address (https://batss-stable.github.io/BATSS/)

## Version 1.0.0

-   Improvements to checks
-   Improvements to internal/generic functions

## Version 0.7.15

-   Resolution of a bug affecting designs with a 
    single target parameter

## Version 0.7.14

-   Improvements to functions `plot.batss` and `summary.batss` 
    related to cases in which efficacy and futility criteria 
    are simulatneously met for an arm
-   Minor improvements (help pages, printed messages)

## Version 0.7.13

-   Minor improvements to function `plot.batss`
-   Minor changes to the vignette dedicated to a binomial endpoint

## Version 0.7.12

-   Initial release of BATSS with pkgdown
