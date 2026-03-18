# MPSKit Truncation Strategies for PXP iMPS

This note summarizes the truncation mechanisms exposed by `MPSKit` and `MatrixAlgebraKit`,
with a `truncerror`-first view that is better aligned with the current PXP iMPS workflow.

## Two different questions

In this project there are two separate control problems:

1. Which singular values should be kept when `OptimalExpand` proposes a larger variational
   subspace?
2. How quickly should the calculation be allowed to grow toward a larger bond dimension?

This note is about the first question. The key point is that `truncation strategy` and
`growth schedule` are not the same thing.

## The built-in truncation strategies

`MPSKit` re-exports the truncation strategies from `MatrixAlgebraKit`:

- `truncerror(; atol, rtol, p=2)`: keep enough singular values so that the discarded tail
  has norm below the requested error budget.
- `trunctol(; atol, rtol, p=2, by=abs)`: keep singular values whose magnitude is above a
  value threshold.
- `truncfilter(f)`: keep values selected by a custom predicate.
- `notrunc()`: keep everything.
- `truncrank(k)`: keep at most `k` values. This is useful as a hard cap, but it is not the
  main tuning knob we want to emphasize for PXP iMPS.

Strategies can be combined with `&`, which means intersection: only values satisfying all
conditions are kept.

## Why `truncerror` is the right default lens

For the PXP iMPS quench, a fixed-rank rule is often too blunt:

- early in time the entanglement structure can be simple and a large fixed rank is wasteful;
- later in time the relevant subspace can broaden quickly and a tiny fixed rank is too rigid;
- the physically meaningful object is usually the discarded weight, not the raw number of
  kept singular values.

`truncerror` is therefore the cleanest first knob. It lets the expansion keep as many
  directions as needed to respect an error budget, instead of forcing the same rank change
  at every expansion step.

In practice:

- larger `atol` means more aggressive truncation and lower cost;
- smaller `atol` means less truncation, larger effective bond growth, and higher cost.

A reasonable first sweep for this project is:

- `truncerror(atol = 1e-6)`: cheap and aggressive
- `truncerror(atol = 1e-8)`: balanced starting point
- `truncerror(atol = 1e-10)`: conservative and more expensive

## How this looks in the current PXP code

The iMPS quench entry point accepts an explicit expansion truncation strategy:

```julia
using MPSKit: truncerror

result = PXPDQPT.run_pxp_imps_quench(;
    dt = 0.05,
    steps = 100,
    target_bond_dim = 128,
    expansion_steps = 64,
    expansion_trscheme = truncerror(atol = 1e-8),
    unit_cell = 2,
    initial_perturbation = 1e-10,
    perturbation_seed = 7,
)
```

Conceptually, this means:

- `OptimalExpand` proposes new expansion directions;
- `truncerror(atol = ...)` decides how much of that proposed subspace is worth keeping;
- the outer quench loop decides on which time steps expansion is even attempted.

The code also keeps a separate hard upper bound through `target_bond_dim`, so the error-based
truncation does not allow uncontrolled growth.

## When to use the other strategies

`trunctol`

Use this when you want a direct threshold on individual singular values. This is simpler than
`truncerror`, but it is less directly tied to the discarded-tail norm.

```julia
using MPSKit: trunctol

trscheme = trunctol(atol = 1e-9)
```

`truncfilter`

Use this when the selection rule itself is the point, for example during experiments or
diagnostics.

`notrunc`

Use this only for debugging or tiny toy calculations. It is usually not appropriate for a
real PXP time evolution because the bond dimension can blow up immediately.

`truncrank`

Use this when you explicitly want a hard budget in terms of rank, or when you need a cheap
baseline. For the current iMPS PXP discussion, it is better viewed as a secondary guardrail
than as the main physical control parameter.

## Recommended workflow for this repo

For future iMPS PXP runs, the clean starting point is:

1. pick a target bond dimension and an expansion schedule;
2. use `truncerror(atol = 1e-8)` as the first expansion truncation rule;
3. tighten to `1e-10` only if the observables or transfer-spectrum diagnostics appear too
   sensitive;
4. loosen to `1e-6` if the runtime is clearly too high for the information gained.

This keeps the main tuning knob tied to approximation error rather than to a manually fixed
rank increment.
