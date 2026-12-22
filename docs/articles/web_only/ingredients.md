# Ingredients

At each look, the functions `batss.glm` and `batss.surv` define a number
of *ingredients* or derived quantities which can be used as inputs to
the user-defined functions specified in arguments `eff.arm`, `fut.arm`,
`eff.trial`, `fut.trial`, and `RAR` to perform adaptations. This
document describes each *ingredient*. The last section lists the
additional *ingredients* defined by `batss.surv`.

## `n`

- **object type**: a vector of integers of the same length and order as
  argument `prob0`.

- **description**: `n` provides the number of participants that have
  completed follow up in each treatment arm at the look of interest.
  This includes control and intervention arms, both active and dropped
  (inactive). `sum(n)` therefore corresponds to the total number of
  participants that have completed follow-up to-date in the trial.

## `m`

- **object type**: an integer scalar.

- **description**: `m` corresponds to the number of participants to be
  randomised to the different groups (including control) at a given
  look. It is therefore needed in `RAR` and group allocation functions .

## `N`

- **object type**: an integer scalar.

- **description**: `N` corresponds to the maximum sample size of the
  trial as specified in argument `N` of `batss.glm`.

## `posterior`

Depending on the context - efficacy, futility or RAR - `posterior`
corresponds to (possibly) different probabilities and takes different
lengths.

- Efficacy-related *ingredient*
  - **object type**: a numerical scalar.
  - **description**: in this context, `posterior` corresponds to the
    (posterior) probability of the target parameter being greater or
    smaller (depending on the argument `'alternative'` of \[batss.glm\])
    than ‘`delta.eff`’.
- Futility-related *ingredient*
  - **object type**: a numerical scalar.
  - **description**: in this context, `posterior` corresponds to the
    (posterior) probability of the target parameter being greater or
    smaller (depending on the argument `'alternative'` of \[batss.glm\])
    than ‘`delta.fut`’.
- RAR-related *ingredient*
  - **object type**: a numerical vector of length ‘number of active
    target parameters’ at a given look.
  - **description**: in this context, `posterior` corresponds to the
    vector of (posterior) probabilities of the active target parameters
    being greater or smaller (depending on the argument `'alternative'`
    of \[batss.glm\]) than ‘`delta.RAR`’.

## `active`

- **object type**: vector of the same length and order as `'prob0'`.

- **description**: `active` indicates if the different arms (including
  the control group) are active (`TRUE`) or not (`FALSE`) at the look of
  interest.

## `ref`

- **object type**: a vector of the same length and order as `'prob0'`.

- **description**: `ref` indicates which group is the reference one
  (`TRUE`). It is typically the first one as the reference group is
  typically not dropped and has position 1 in `'prob0'`.

## `target`

- **object type**: a vector of the same length and order as `'prob0'`.

- **description**: `target` indicates the group corresponding to the
  target parameter under evaluation (`TRUE`). It is available in the
  functions specified in `eff.arm` and `fut.arm`, which are evaluated
  for each target parameter in turn. For example, `n[target]` gives the
  number of participants in that group.

## `prob`

- **object type**: a named numerical vector of length ‘number of active
  arms (including the reference group)’.

- **description**: `prob` is the output of the under-defined function
  provided in ‘`RAR`’ and and is used in defining the vector of
  allocation ratios or probabilities for all active arms (including the
  reference group). Note that, if `RAR = NULL`, `prob` equals `prob0`
  (with appropriate subsetting for arms that have been dropped).

## `eff.target`

- **object type**: a vector of the same length as argument `which`
  (i.e., the number of target parameters)

- **description**: `eff.target` indicates if efficacy was reached for
  each target parameter at the stage of interest or before.

## `fut.target`

- **object type**: a vector of the same length as argument `which`
  (i.e., the number of target parameters)

- **description**: `fut.target` indicates if futility was declared for
  each target parameter at the stage of interest or before.

## Additional *ingredients* in `batss.surv`

### `n.ev`

- **object type**: a vector of integers of the same length and order as
  argument `prob0`.

- **description**: `n.ev` provides the number of events observed in each
  treatment arm (control included) at the look of interest. It is
  available in the functions specified in `eff.arm`, `fut.arm` and
  `RAR`.

### `curr.look`

- **object type**: an integer scalar.

- **description**: `curr.look` is the position of the look of interest.
  It is available in the functions specified in `eff.arm` and `fut.arm`.

### `n.look`

- **object type**: an integer scalar.

- **description**: `n.look` is the total number of looks of the design,
  final analysis included. It is available in the functions specified in
  `eff.arm` and `fut.arm`, and allows, together with `curr.look`, rules
  that depend on the look (e.g., different thresholds at the final
  analysis).

### `event.max`

- **object type**: an integer scalar, or `NULL`.

- **description**: `event.max` corresponds to argument `event.max` of
  `batss.surv` (`NULL` when not specified). It is available in the
  functions specified in `eff.arm` and `fut.arm`.
