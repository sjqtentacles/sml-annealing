(* test_quadratic.sml -- a 1-D minimization with a known optimum.

   Minimize f(x) = (x - 3)^2 over real states, whose unique minimum is x = 3
   with f = 0. The neighbor move perturbs x by a uniform displacement in
   [-scale, scale], drawn from the seeded prng (so the whole search is driven by
   threaded randomness, never an ambient source). After enough cooled steps the
   best-seen solution lands near x = 3 within a generous tolerance.

   The exact target value is irrelevant to byte-identity: we only assert the
   best energy is small and the best state is near 3, both via tolerances. *)

structure QuadraticTests =
struct
  open Support
  structure A = Annealing

  val target = 3.0
  fun energy x = (x - target) * (x - target)

  (* Uniform displacement in [-scale, scale] from one prng draw. *)
  val scale = 0.75
  fun neighbor x r =
    let val (u, r') = Prng.SplitMix64.real01 r
    in (x + (u * 2.0 - 1.0) * scale, r') end

  val spec : real A.spec = { energy = energy, neighbor = neighbor }

  fun run () =
    let
      val r0 = A.seed 0w20260623
      val schedule = A.Geometric { t0 = 5.0, alpha = 0.97 }
      val (res, _) =
        A.run spec { schedule = schedule, steps = 4000, init = 0.0 } r0

      val () = Harness.section "quadratic: converges near the optimum"
      val () = checkApproxTol 1E~2 "best energy near 0" (0.0, #bestEnergy res)
      val () = checkApproxTol 1E~1 "best state near x = 3" (target, #best res)
      val () = Harness.check "best energy is nonnegative" (#bestEnergy res >= 0.0)

      val () = Harness.section "quadratic: best is at least as good as final"
      val () = Harness.check "bestEnergy <= finalEnergy"
                 (#bestEnergy res <= #finalEnergy res + eps)
      val () = Harness.check "bestEnergy <= energy(init)"
                 (#bestEnergy res <= energy 0.0 + eps)

      val () = Harness.section "quadratic: history shape"
      val () = Harness.checkInt "history length = steps" (4000, List.length (#history res))
      val () = Harness.check "every history energy is nonnegative"
                 (List.all (fn e => e >= 0.0) (#history res))
    in
      ()
    end
end
