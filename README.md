# sml-annealing

A generic **simulated annealing** optimizer in pure Standard ML. It minimizes a
caller-supplied `energy` function over an arbitrary solution type by repeatedly
proposing a random `neighbor` and accepting it with the Metropolis rule, slowly
cooling so that uphill (worse) moves become progressively less likely. Built on
top of [`sml-prng`](https://github.com/sjqtentacles/sml-prng) (vendored): **all**
randomness — both the neighbor proposals and the Metropolis accept-worse coin —
comes from a single seeded generator threaded through the search, never from any
ambient source. No FFI, no external runtime dependencies, and **deterministic**,
byte-identically under both [MLton](http://mlton.org/) and
[Poly/ML](https://www.polyml.org/).

[![CI](https://github.com/sjqtentacles/sml-annealing/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-annealing/actions/workflows/ci.yml)

## Status

- 42 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-prng` only; deterministic across compilers.
- Vendors `sml-prng` (Layout B) under
  `lib/github.com/sjqtentacles/sml-prng/`, so the repo builds standalone.

## Purity

No FFI, no IO inside the library, no wall-clock, **no ambient randomness**, and
no threads. The only source of entropy is the seeded `sml-prng` generator that
is threaded explicitly through every step: `neighbor s r -> (s', r')` consumes
and returns the generator, and the Metropolis accept-worse coin is an
`sml-prng` uniform draw. A run is therefore a pure function of its spec, its
schedule, its step count, its initial state, and its seed — the **same seed
reproduces the exact same run**, byte-identically under MLton and Poly/ML (the
test suite asserts this directly). All energies, temperatures, and acceptance
probabilities are `real`, so tests compare them through an explicit tolerance
(`Support.approx`), never string or structural equality.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-annealing
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-prng`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-annealing/... (via smlpkg)
in
  ...
end
```

This brings `structure Annealing` (and the vendored `Prng`) into scope.

## Quick start

```sml
structure A = Annealing
structure R = Prng.SplitMix64

(* Minimize f(x) = (x - 3)^2 over the reals. The neighbor move perturbs x by a
   uniform displacement, threading the seeded generator. *)
fun energy x = (x - 3.0) * (x - 3.0)
fun neighbor x r =
  let val (u, r') = R.real01 r
  in (x + (u * 2.0 - 1.0) * 0.75, r') end

val spec : real A.spec = { energy = energy, neighbor = neighbor }

val (result, _) =
  A.run spec
    { schedule = A.Geometric { t0 = 5.0, alpha = 0.97 }, steps = 4000, init = 0.0 }
    (A.seed 0w20260623)

(* result = { best = ~3.0, bestEnergy ~ 0.0, finalEnergy ~ 0.0, history = [...] } *)
```

## API (`signature ANNEALING`)

```sml
type prng                                   (* vendored SplitMix64 state *)
val seed : Word64.word -> prng

type 's spec = { energy : 's -> real, neighbor : 's -> prng -> 's * prng }

datatype schedule =
    Geometric of { t0 : real, alpha : real }   (* t0 * alpha^k          *)
  | Linear    of { t0 : real, step : real }     (* t0 - step*k, floored  *)

val temperature : schedule -> int -> real       (* temperature at step k *)
val accepts     : real -> real -> real -> bool  (* accepts dE t u        *)

val stepOnce :
  's spec -> real
  -> { state : 's, energy : real } -> prng
  -> { state : 's, energy : real } * prng

val run :
  's spec
  -> { schedule : schedule, steps : int, init : 's }
  -> prng
  -> { best : 's, bestEnergy : real, finalEnergy : real, history : real list }
     * prng
```

### Conventions

- **Generic state.** The solution type `'s` is supplied by the caller; the
  optimizer only needs `energy : 's -> real` and `neighbor : 's -> prng ->
  's * prng`. The neighbor proposal **must thread the prng** — that is the only
  way randomness enters the search.
- **Metropolis acceptance.** A candidate with energy change `dE = e' - e` at
  temperature `t`, given a uniform draw `u` in `[0,1)`, is accepted iff
  `dE <= 0` **or** `u < exp(-dE/t)`. The single `exp` is applied identically on
  both compilers, so the accept/reject decisions agree byte-for-byte. `accepts`
  exposes this rule directly for testing.
- **Cooling schedule.** `Geometric {t0, alpha}` gives `t0 * alpha^k` at the
  0-based step index `k`; `Linear {t0, step}` gives `t0 - step*k`. Both are
  floored at a tiny positive value so the division in the acceptance test stays
  well defined. The number of steps is fixed and passed separately to `run`, so
  the schedule arithmetic is identical across compilers.
- **Best tracking.** `run` tracks the minimum energy ever observed; `bestEnergy`
  is therefore non-increasing as the run proceeds, and `best` is a corresponding
  solution. `history` is the chronological energy of the *current* solution
  (length `steps`); `finalEnergy` is the last current energy.
- **Reals.** Every output energy is `real`; compare with a tolerance, never
  string or structural equality.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite (42 assertions):

- **Metropolis rule** — non-worse moves are always accepted; a worse move is
  accepted exactly when `u < exp(-dE/t)`, pinned at the boundary and tied to a
  real seeded prng draw, with `exp(-1)` and `exp(-4)` checked against reference
  values (`1e-9` tolerance);
- **cooling schedule** — `Geometric` and `Linear` temperatures matched against
  their closed forms and shown to stay strictly positive;
- **convergence** — minimizing `(x-3)^2` with gaussian-style uniform neighbor
  moves lands the best solution near `x = 3` (energy near 0) within a generous
  tolerance;
- **determinism** — two runs from the *same seed* produce an element-for-element
  **identical** energy history and identical best/final states (exact equality,
  not tolerance), while a different seed diverges;
- **best-seen monotonicity** — the reconstructed running minimum never
  increases, and `bestEnergy` equals the minimum of the initial energy and the
  whole history;
- **greedy cold limit** — at very low temperature worse moves are essentially
  never accepted (statistical, generous), so the search collapses to monotone
  hill-descent.

## Vendoring

This library depends on
[`sml-prng`](https://github.com/sjqtentacles/sml-prng), whose sources are
vendored verbatim under `lib/github.com/sjqtentacles/sml-prng/` (`prng.sig`,
`prng.sml`, and `prng.mlb`); the dependency's own tests are **not** vendored.
`src/annealing.mlb` references that `prng.mlb` first, then
`annealing.sig`/`annealing.sml`; the Poly/ML `use`-chain loads the vendored
signature and structure first, in dependency order. `sml.pkg` records the
dependency in its `require` block so `smlpkg sync` can refresh it. The optimizer
fixes the generator to the vendored `Prng.SplitMix64`, so `type prng` is its
state.

## Example

`make example` minimizes a 1-D quadratic and sorts a list by random swaps, both
driven entirely by the seeded generator (output is byte-identical under MLton
and Poly/ML):

```
=== sml-annealing demo =======================================

Simulated annealing with all randomness from seeded sml-prng.

Problem 1: minimize f(x) = (x - 3)^2  (optimum x = 3, f = 0)
  start x = 0.0   f = 9.0000
  best  x = 3.0004   f = 0.000000
  final f = 0.000000   over 4000 steps

Problem 2: sort [5,4,3,2,1,0] by random swaps (optimum 0 inversions)
  start [5,4,3,2,1,0]   inversions = 5
  best  [0,1,2,3,4,5]   inversions = 0

===============================================================
```

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on some code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
