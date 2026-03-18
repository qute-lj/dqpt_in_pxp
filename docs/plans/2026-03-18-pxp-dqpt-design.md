# PXP DQPT Design

**Goal:** Build a finite-chain MPSKit workflow that computes a PXP-model Loschmidt return-rate curve and saves both tabular data and a plot.

**Why finite MPS:** For this task, finite `MPS` is the direct route. `MPSKitModels` does not provide a built-in PXP shortcut in the local installation, while `MPSKit` does support explicit three-site local MPO terms. Finite-chain Loschmidt rates can therefore be computed with a custom PXP Hamiltonian and `dot(psi0, psit)` without needing the extra bond-growth machinery and interpretation overhead of `iMPS`.

**Model path:** Implement the PXP Hamiltonian on a finite chain as a sum of three-site terms,
`H = sum(P_{i-1} X_i P_{i+1})`,
using `FiniteMPOHamiltonian` with explicit three-site tensor products. For open boundaries, keep the standard constrained bulk term and omit incomplete edge triples in the minimal version.

**Initial state:** Use a structured low-entanglement product state, starting with the staggered `Z2` state `|1010...>` on a true rank-1 finite MPS. This is the standard quench-friendly state for PXP revivals and is numerically simple. If exact sparsity proves brittle, add a tiny perturbation only as a fallback.

**Evolution path:** Use `TDVP2(; trscheme = truncrank(...))` for the early and main finite evolution. If a longer run is needed and the entanglement growth stabilizes, optionally switch to `TDVP()` after a configured number of steps for speed.

**Diagnostics:** Record time, Loschmidt overlap, Loschmidt return rate, mid-chain entropy, allocated bond dimension, and energy expectation. Guard the rate computation against exact zeros by storing both overlap and `log(abs2(overlap))`-derived values with a small floor.

**Outputs:** Save results to `outputs/*.tsv` and render a line plot to `outputs/*.png`. Keep the code organized as reusable functions under `src/` with a thin CLI entrypoint in `scripts/`.

**Validation:** Add tests for Hamiltonian construction, Z2 product-state preparation, and a short smoke evolution that confirms finite outputs are numeric and time grids align. Then run a smoke simulation to produce a first plot artifact.
