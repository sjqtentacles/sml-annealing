(* annealing.sig

   A generic simulated-annealing optimizer in pure Standard ML, layered on top
   of the vendored `sml-prng` library. Annealing minimizes an `energy` function
   over a caller-supplied solution type `'s` by repeatedly proposing a random
   `neighbor` and accepting it with the Metropolis rule, slowly cooling the
   temperature so that uphill (worse) moves become progressively less likely.

   ALL randomness is drawn from a seeded `sml-prng` generator threaded through
   the computation: the neighbor proposal consumes and returns a `prng`, and the
   Metropolis accept-worse coin is a `prng` uniform draw. There is no ambient
   randomness, no wall-clock, no FFI, no IO, and no threads. Consequently a run
   is a pure function of its spec, its parameters, and its seed: the same seed
   reproduces the exact same run, byte-identically under MLton and Poly/ML.

   Reals (energies, temperatures, acceptance probabilities) are never compared
   by string or structural equality; callers comparing them in tests must use a
   tolerance.

   Conventions:
     - The generator is the vendored SplitMix64; `prng` is its state. Seed it
       with `seed`.
     - `neighbor s r` proposes a candidate solution from `s`, threading the
       generator `r` -> `(s', r')`. It must be pure and total.
     - The Metropolis rule: a candidate with energy `e'` from a current energy
       `e` at temperature `t` is accepted iff `e' <= e`, or otherwise with
       probability `exp(-(e' - e)/t)`, decided by a uniform draw `u` in [0,1):
       accept-worse exactly when `u < exp(-(e' - e)/t)`. Equal infinite
       energies count as equal, so a walk can cross a `posInf` plateau; a NaN
       energy counts as worse than every other, including `posInf`.
     - Temperature follows a fixed-length cooling `schedule` over a fixed number
       of `steps`, so the arithmetic is identical across compilers. *)

signature ANNEALING =
sig
  (* The pseudo-random generator state threaded through a run (vendored
     SplitMix64). Build one with `seed`. *)
  type prng

  (* Seed the generator from a single 64-bit value. *)
  val seed : Word64.word -> prng

  (* A problem instance over a caller-chosen solution type `'s`:
       - `energy s`        : the scalar objective to be minimized.
       - `neighbor s r`    : a random candidate near `s`, threading the prng. *)
  type 's spec = { energy : 's -> real, neighbor : 's -> prng -> 's * prng }

  (* A fixed-length cooling schedule, evaluated by step index `k` (0-based):
       - Geometric {t0, alpha} : temperature t0 * alpha^k   (0 < alpha < 1).
       - Linear    {t0, step}  : temperature t0 - step*k, floored just above 0
         so the Metropolis division stays well defined.
     The total number of steps is supplied separately to `run`. *)
  datatype schedule =
      Geometric of { t0 : real, alpha : real }
    | Linear of { t0 : real, step : real }

  (* `temperature schedule k` is the temperature at 0-based step index `k`. It
     is always strictly positive. Exposed so callers (and tests) can reason
     about the exact cooling curve. *)
  val temperature : schedule -> int -> real

  (* `accepts dE t u` is the Metropolis decision for an energy change `dE`
     (candidate minus current) at temperature `t`, given a uniform draw `u` in
     [0,1): true iff `dE <= 0.0` or `u < exp(-dE/t)`. Pure and total; exposed so
     the acceptance rule can be tested directly against a known draw. *)
  val accepts : real -> real -> real -> bool

  (* A single annealing step. Given the spec, the current temperature `t`, the
     current solution and its energy, and the generator, propose a neighbor and
     apply the Metropolis rule, returning the (possibly unchanged) solution, its
     energy, and the advanced generator. The current energy is passed in (rather
     than recomputed) so callers can avoid redundant `energy` evaluations. *)
  val stepOnce :
    's spec
    -> real
    -> { state : 's, energy : real }
    -> prng
    -> { state : 's, energy : real } * prng

  (* `run spec {schedule, steps, init} r` performs `steps` annealing steps
     starting from `init`, cooling per `schedule`, threading the generator `r`.
     It returns the best solution seen and its energy, the final solution's
     energy, and the per-step energy `history` of the *current* solution (length
     `steps`, in chronological order), plus the advanced generator.

     `bestEnergy` is the minimum energy observed across the whole run, so it is
     non-increasing as the run proceeds; `best` is a corresponding solution. A
     `steps` of 0 leaves `init` as both current and best. *)
  val run :
    's spec
    -> { schedule : schedule, steps : int, init : 's }
    -> prng
    -> { best : 's, bestEnergy : real, finalEnergy : real, history : real list }
       * prng
end
