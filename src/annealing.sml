(* annealing.sml

   A generic simulated-annealing optimizer over a caller-supplied solution type,
   driven entirely by the vendored `sml-prng` SplitMix64 generator threaded
   through every step. See annealing.sig for the contract.

   The generator state is threaded explicitly: `neighbor s r -> (s', r')` and
   the Metropolis accept-worse coin is `Prng.SplitMix64.real01`, so a run is a
   pure function of (spec, schedule, steps, init, seed). The cooling schedule is
   evaluated by a fixed step index over a fixed step count, so the floating
   arithmetic — including the single `Math.exp` in the acceptance test — is
   applied identically and converges byte-identically on MLton and Poly/ML. *)

structure Annealing :> ANNEALING where type prng = Prng.SplitMix64.state =
struct
  structure R = Prng.SplitMix64

  type prng = R.state

  val seed = R.seed

  type 's spec = { energy : 's -> real, neighbor : 's -> prng -> 's * prng }

  datatype schedule =
      Geometric of { t0 : real, alpha : real }
    | Linear of { t0 : real, step : real }

  (* A small positive floor so the Metropolis division by temperature is always
     well defined, even at the cold end of a long schedule. *)
  val minTemp = 1E~12

  fun powi (base, k) =
    let
      fun loop (0, acc) = acc
        | loop (n, acc) = loop (n - 1, acc * base)
    in
      if k <= 0 then 1.0 else loop (k, 1.0)
    end

  fun temperature sched k =
    let
      val t =
        case sched of
          Geometric { t0, alpha } => t0 * powi (alpha, k)
        | Linear { t0, step } => t0 - step * Real.fromInt k
    in
      if t < minTemp then minTemp else t
    end

  (* Metropolis: never-worse moves (dE <= 0) always pass; a worse move passes
     iff the uniform draw is below exp(-dE/t). *)
  fun accepts dE t u =
    dE <= 0.0 orelse u < Math.exp (~dE / t)

  (* Energy order for the walk: `<=`, with a NaN energy worse than any other. It
     compares the energies themselves because their difference is NaN when both
     are the same infinity. *)
  fun noWorse (e', e) = e' <= e orelse Real.isNan e

  fun better (e', e) =
    e' < e orelse (Real.isNan e andalso not (Real.isNan e'))

  fun stepOnce (spec : 's spec) t { state, energy = e } r =
    let
      val (cand, r1) = #neighbor spec state r
      val eCand = #energy spec cand
      val dE = eCand - e
      val (u, r2) = R.real01 r1
    in
      if noWorse (eCand, e) orelse accepts dE t u
      then ({ state = cand, energy = eCand }, r2)
      else ({ state = state, energy = e }, r2)
    end

  fun run (spec : 's spec) { schedule, steps, init } r =
    let
      val e0 = #energy spec init
      (* Walk k = 0 .. steps-1, threading the current solution, the best-seen
         solution, the prng, and accumulating the chronological energy history
         (built in reverse, reversed once at the end). *)
      fun loop (k, cur, curE, best, bestE, r, histRev) =
        if k >= steps then
          ( { best = best, bestEnergy = bestE, finalEnergy = curE
            , history = List.rev histRev }
          , r )
        else
          let
            val t = temperature schedule k
            val ({ state = cur', energy = curE' }, r') =
              stepOnce spec t { state = cur, energy = curE } r
            val (best', bestE') =
              if better (curE', bestE) then (cur', curE') else (best, bestE)
          in
            loop (k + 1, cur', curE', best', bestE', r', curE' :: histRev)
          end
    in
      loop (0, init, e0, init, e0, r, [])
    end
end
