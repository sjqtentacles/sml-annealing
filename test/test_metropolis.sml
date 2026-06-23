(* test_metropolis.sml -- the Metropolis acceptance rule and cooling schedule.

   The acceptance decision `accepts dE t u` is:
     - any non-worse move (dE <= 0) is always accepted (regardless of u);
     - a worse move (dE > 0) is accepted iff u < exp(-dE/t).
   We pin the boundary exactly: with p = exp(-dE/t), a draw just below p accepts
   and a draw just above p rejects, and we tie the decision to a *real prng
   draw* so the whole accept-worse path is exercised through seeded randomness,
   never an ambient coin.

   The cooling schedule is checked against its closed form:
     Geometric {t0, alpha} at step k  = t0 * alpha^k
     Linear    {t0, step}  at step k  = t0 - step*k   (floored just above 0). *)

structure MetropolisTests =
struct
  open Support
  structure A = Annealing

  fun run () =
    let
      val () = Harness.section "metropolis: non-worse moves always accepted"
      val () = Harness.checkBool "dE < 0 accepted (u high)" (true, A.accepts (~2.0) 1.0 0.99)
      val () = Harness.checkBool "dE = 0 accepted (u high)" (true, A.accepts 0.0 1.0 0.999999)
      val () = Harness.checkBool "dE = 0 accepted (u = 0)"  (true, A.accepts 0.0 1.0 0.0)

      val () = Harness.section "metropolis: worse moves use exp(-dE/t)"
      (* dE = 1, t = 1 -> p = exp(-1) = 0.367879441... *)
      val p1 = Math.exp (~1.0)
      val () = checkApprox "exp(-1) reference" (0.36787944117144233, p1)
      val () = Harness.checkBool "u just below p accepts" (true, A.accepts 1.0 1.0 (p1 - 1E~6))
      val () = Harness.checkBool "u just above p rejects" (false, A.accepts 1.0 1.0 (p1 + 1E~6))
      (* dE = 2, t = 0.5 -> p = exp(-4) = 0.018315638... (cold: rarely accepts) *)
      val p2 = Math.exp (~4.0)
      val () = checkApprox "exp(-4) reference" (0.01831563888873418, p2)
      val () = Harness.checkBool "cold: u = 0.5 rejects worse" (false, A.accepts 2.0 0.5 0.5)
      val () = Harness.checkBool "cold: tiny u accepts worse" (true, A.accepts 2.0 0.5 0.001)

      val () = Harness.section "metropolis: decision tied to a real prng draw"
      (* Draw a concrete uniform from a seeded generator, then assert that the
         acceptance decision matches the hand-evaluated exp rule for that draw. *)
      val r0 = A.seed 0w12345
      val (u, _) = Prng.SplitMix64.real01 r0
      val dE = 0.75 and t = 0.5
      val pExp = Math.exp (~(dE / t))
      val () = Harness.checkBool "accepts matches u < exp(-dE/t) for seeded draw"
                 (u < pExp, A.accepts dE t u)
      (* u in [0,1) so the draw is a valid coin. *)
      val () = Harness.check "seeded uniform in [0,1)" (u >= 0.0 andalso u < 1.0)

      val () = Harness.section "schedule: geometric closed form"
      val g = A.Geometric { t0 = 10.0, alpha = 0.5 }
      val () = checkApprox "geometric k=0 = t0" (10.0, A.temperature g 0)
      val () = checkApprox "geometric k=1 = t0*alpha" (5.0, A.temperature g 1)
      val () = checkApprox "geometric k=3 = t0*alpha^3" (1.25, A.temperature g 3)
      val () = Harness.check "geometric stays positive" (A.temperature g 100 > 0.0)

      val () = Harness.section "schedule: linear closed form"
      val l = A.Linear { t0 = 10.0, step = 2.0 }
      val () = checkApprox "linear k=0 = t0" (10.0, A.temperature l 0)
      val () = checkApprox "linear k=2 = t0-2*step" (6.0, A.temperature l 2)
      val () = Harness.check "linear floored positive past zero" (A.temperature l 1000 > 0.0)
    in
      ()
    end
end
