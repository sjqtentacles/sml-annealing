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
    in
      ()
    end
end
