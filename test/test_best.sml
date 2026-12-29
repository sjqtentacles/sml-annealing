(* test_best.sml -- the best-seen energy is non-increasing over the run.

   The driver tracks the minimum energy ever observed. We reconstruct the
   running minimum from the chronological `history` (prepended with the initial
   energy) and assert it never increases, and that the reported `bestEnergy` is
   exactly the minimum of {energy(init)} U history. This is the monotonicity
   guarantee: tracking the best means it can only improve, never regress. *)

structure BestTests =
struct
  open Support
  structure A = Annealing

  val target = ~2.0
  fun energy x = (x - target) * (x - target) + 1.0   (* min value 1.0 at x = -2 *)

  val scale = 0.5
  fun neighbor x r =
    let val (u, r') = Prng.SplitMix64.real01 r
    in (x + (u * 2.0 - 1.0) * scale, r') end

  val spec : real A.spec = { energy = energy, neighbor = neighbor }

  (* Running minima of a list, in order. *)
  fun runningMin [] = []
    | runningMin (x :: xs) =
        let
          fun go (_, []) = []
            | go (m, y :: ys) =
                let val m' = Real.min (m, y) in m' :: go (m', ys) end
        in
          x :: go (x, xs)
        end

  fun run () =
    let
      val initE = energy 5.0
      val r0 = A.seed 0w424242
      val schedule = A.Linear { t0 = 4.0, step = 0.01 }
      val (res, _) =
        A.run spec { schedule = schedule, steps = 1500, init = 5.0 } r0

      val mins = runningMin (initE :: #history res)

      val () = Harness.section "best: running minimum is non-increasing"
      val () = Harness.check "running-min sequence non-increasing" (nonIncreasing mins)

      val () = Harness.section "best: reported bestEnergy = min over the run"
      val trueBest = List.foldl Real.min initE (#history res)
      val () = checkApprox "bestEnergy = min(init :: history)" (trueBest, #bestEnergy res)
      val () = Harness.check "bestEnergy <= initial energy" (#bestEnergy res <= initE + eps)
      val () = Harness.check "bestEnergy <= finalEnergy"
                 (#bestEnergy res <= #finalEnergy res + eps)

      val () = Harness.section "best: respects the problem's floor"
      val () = Harness.check "bestEnergy >= true minimum 1.0" (#bestEnergy res >= 1.0 - eps)
      val () = checkApproxTol 1E~1 "best energy near floor 1.0" (1.0, #bestEnergy res)

      val () = Harness.section "infinite and NaN energies"
      fun up x r = (x + 1, r)
      fun step (energy, e) =
        #state (#1 (A.stepOnce { energy = energy, neighbor = up } 1.0
                      { state = 0, energy = e } (A.seed 0w1)))
      val nan = Real.posInf - Real.posInf
      val () = Harness.checkInt "inf -> inf is accepted" (1, step (fn _ => Real.posInf, Real.posInf))
      val () = Harness.checkInt "-inf -> -inf is accepted" (1, step (fn _ => Real.negInf, Real.negInf))
      val () = Harness.checkInt "finite -> inf is rejected" (0, step (fn _ => Real.posInf, 1.0))
      val () = Harness.checkInt "finite -> NaN is rejected" (0, step (fn _ => nan, 1.0))
      val () = Harness.checkInt "inf -> NaN is rejected" (0, step (fn _ => nan, Real.posInf))
      val () = Harness.checkInt "NaN -> inf is accepted" (1, step (fn _ => Real.posInf, nan))
      fun walk energy =
        #1 (A.run { energy = energy, neighbor = up }
              { schedule = A.Geometric { t0 = 1.0, alpha = 0.9 }, steps = 10, init = 0 }
              (A.seed 0w1))
      (* infeasible up to 4, then best at 5 *)
      fun after bad x = if x < 5 then bad else Real.fromInt x
      val () = Harness.checkInt "run crosses an infinite plateau" (5, #best (walk (after Real.posInf)))
      val fromNan = walk (after nan)
      val () = Harness.checkInt "run leaves a NaN start" (5, #best fromNan)
      val () = checkApprox "and reports a real best energy" (5.0, #bestEnergy fromNan)
    in
      ()
    end
end
