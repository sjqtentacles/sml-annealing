(* test_determinism.sml -- the same seed reproduces the EXACT same run.

   Annealing is a pure function of (spec, params, seed). Two runs from the same
   seed must produce byte-identical results: identical best state, identical
   best/final energies, and an element-for-element identical energy history.
   We assert exact equality on the *history list and states* (structural `=`)
   rather than a tolerance, because reproduction must be exact. A run from a
   different seed must differ (else randomness is not actually threaded). *)

structure DeterminismTests =
struct
  open Support
  structure A = Annealing

  (* A small permutation-flavored problem: state is an int list; energy is the
     number of adjacent out-of-order pairs (an "unsortedness" count, minimized
     at 0 by the sorted list). The neighbor swaps two positions chosen by the
     prng, so both the proposal and the accept coin are seeded. *)
  fun inversions xs =
    let
      fun count [] = 0
        | count [_] = 0
        | count (a :: b :: rest) =
            (if a > b then 1 else 0) + count (b :: rest)
    in
      Real.fromInt (count xs)
    end

  fun swapAt (xs, i, j) =
    let
      val arr = Array.fromList xs
      val tmp = Array.sub (arr, i)
    in
      Array.update (arr, i, Array.sub (arr, j));
      Array.update (arr, j, tmp);
      Array.foldr (op ::) [] arr
    end

  fun neighbor xs r =
    let
      val n = List.length xs
      val (i, r1) = Prng.SplitMix64.intRange (0, n - 1) r
      val (j, r2) = Prng.SplitMix64.intRange (0, n - 1) r1
    in
      (swapAt (xs, i, j), r2)
    end

  val spec : int list A.spec = { energy = inversions, neighbor = neighbor }
  val init = [5, 4, 3, 2, 1, 0]
  val schedule = A.Geometric { t0 = 2.0, alpha = 0.98 }
  fun once seed =
    #1 (A.run spec { schedule = schedule, steps = 800, init = init } (A.seed seed))

  fun run () =
    let
      val a = once 0w777
      val b = once 0w777
      val c = once 0w778

      val () = Harness.section "determinism: same seed -> identical run"
      val () = Harness.check "best state identical" (#best a = #best b)
      val () = Harness.check "bestEnergy identical (exact)" (Real.== (#bestEnergy a, #bestEnergy b))
      val () = Harness.check "finalEnergy identical (exact)" (Real.== (#finalEnergy a, #finalEnergy b))
      val () = Harness.check "history identical (exact, element-wise)"
                 (ListPair.allEq Real.== (#history a, #history b))
      val () = Harness.checkInt "history lengths equal"
                 (List.length (#history a), List.length (#history b))

      val () = Harness.section "determinism: different seed -> different run"
      (* A different seed should not reproduce the same energy history. *)
      val () = Harness.check "seed 778 history differs from 777"
                 (not (ListPair.allEq Real.== (#history a, #history c)))

      val () = Harness.section "determinism: solves the toy problem"
      val () = checkApprox "best energy = 0 (sorted)" (0.0, #bestEnergy a)
    in
      ()
    end
end
