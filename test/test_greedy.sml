(* test_greedy.sml -- at very low temperature SA behaves greedily.

   With a near-zero temperature, exp(-dE/t) for any worse move (dE > 0) is
   astronomically small, so worse moves are essentially never accepted: the
   search collapses to greedy hill-descent. We exercise this both directly,
   through the `accepts` rule across many seeded draws, and end-to-end, by
   running a short cold schedule from a state where many neighbors are worse and
   confirming the current energy almost never increases between steps.

   These checks are statistical but deliberately generous (cold acceptances are
   a tiny fraction of all worse-move opportunities). *)

structure GreedyTests =
struct
  open Support
  structure A = Annealing

  val target = 0.0
  fun energy x = x * x
  val scale = 1.0
  fun neighbor x r =
    let val (u, r') = Prng.SplitMix64.real01 r
    in (x + (u * 2.0 - 1.0) * scale, r') end
  val spec : real A.spec = { energy = energy, neighbor = neighbor }

  (* Count how many of `n` seeded uniform draws would accept a fixed worse move
     at a very low temperature. *)
  fun coldAcceptCount (dE, t, n) =
    let
      fun loop (0, _, acc) = acc
        | loop (k, r, acc) =
            let
              val (u, r') = Prng.SplitMix64.real01 r
              val acc' = if A.accepts dE t u then acc + 1 else acc
            in
              loop (k - 1, r', acc')
            end
    in
      loop (n, A.seed 0w9090, 0)
    end

  fun run () =
    let
      val () = Harness.section "greedy: cold accepts rule rejects worse moves"
      (* dE = 1.0 at t = 1e~3 -> p = exp(-1000) ~ 0: no draw should accept. *)
      val accepted = coldAcceptCount (1.0, 1E~3, 2000)
      val () = Harness.checkInt "no worse-move acceptances at t=1e-3" (0, accepted)
      (* Sanity: at hot t the same worse move IS sometimes accepted. *)
      val hotAccepted = coldAcceptCount (1.0, 5.0, 2000)
      val () = Harness.check "hot temperature accepts some worse moves" (hotAccepted > 0)

      val () = Harness.section "greedy: cold run is (almost) monotone descent"
      val r0 = A.seed 0w55
      (* A constant, very cold schedule: temperature stays ~1e~4 throughout. *)
      val schedule = A.Geometric { t0 = 1E~4, alpha = 1.0 }
      val (res, _) =
        A.run spec { schedule = schedule, steps = 1500, init = 8.0 } r0
      (* Count strict increases between consecutive current energies. *)
      fun increases [] = 0
        | increases [_] = 0
        | increases (a :: b :: rest) =
            (if b > a + eps then 1 else 0) + increases (b :: rest)
      val ups = increases (#history res)
      (* Cold descent: worse moves are accepted only very rarely (here a tiny
         fraction of 1500 steps, mostly near convergence where dE ~ t). *)
      val () = Harness.check "current energy almost never rises when cold" (ups <= 30)
      val () = Harness.check "cold run still descends toward 0" (#bestEnergy res < energy 8.0)
    in
      ()
    end
end
