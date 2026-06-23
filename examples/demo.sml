(* demo.sml

   A tour of `sml-annealing`: minimize two small problems with simulated
   annealing driven entirely by the vendored, seeded `sml-prng` generator. The
   output is byte-identical across MLton and Poly/ML (fixed-decimal formatting,
   a fixed seed, and a fixed step count), so the same seed always reproduces the
   same run.

   Build and run with `make example`. *)

structure A = Annealing
structure R = Prng.SplitMix64

(* Real formatting that is byte-identical across compilers (fixed decimals;
   always includes a decimal point). *)
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun line s = print (s ^ "\n")

val () = line "=== sml-annealing demo ======================================="
val () = line ""
val () = line "Simulated annealing with all randomness from seeded sml-prng."
val () = line ""

(* ---- Problem 1: minimize f(x) = (x - 3)^2 over the reals -------------------
   A uniform neighbor move perturbs x within +/- 0.75, threading the prng. *)
val () = line "Problem 1: minimize f(x) = (x - 3)^2  (optimum x = 3, f = 0)"

fun energy1 x = (x - 3.0) * (x - 3.0)
fun neighbor1 x r =
  let val (u, r') = R.real01 r
  in (x + (u * 2.0 - 1.0) * 0.75, r') end
val spec1 : real A.spec = { energy = energy1, neighbor = neighbor1 }

val (res1, _) =
  A.run spec1
    { schedule = A.Geometric { t0 = 5.0, alpha = 0.97 }, steps = 4000, init = 0.0 }
    (A.seed 0w20260623)

val () = line ("  start x = 0.0   f = " ^ fmt 4 (energy1 0.0))
val () = line ("  best  x = " ^ fmt 4 (#best res1) ^ "   f = " ^ fmt 6 (#bestEnergy res1))
val () = line ("  final f = " ^ fmt 6 (#finalEnergy res1)
               ^ "   over " ^ Int.toString (List.length (#history res1)) ^ " steps")
val () = line ""

(* ---- Problem 2: sort a list by swapping (minimize adjacent inversions) ----- *)
val () = line "Problem 2: sort [5,4,3,2,1,0] by random swaps (optimum 0 inversions)"

fun inversions xs =
  let
    fun count [] = 0
      | count [_] = 0
      | count (a :: b :: rest) = (if a > b then 1 else 0) + count (b :: rest)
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

fun neighbor2 xs r =
  let
    val n = List.length xs
    val (i, r1) = R.intRange (0, n - 1) r
    val (j, r2) = R.intRange (0, n - 1) r1
  in
    (swapAt (xs, i, j), r2)
  end

val spec2 : int list A.spec = { energy = inversions, neighbor = neighbor2 }
val init2 = [5, 4, 3, 2, 1, 0]

val (res2, _) =
  A.run spec2
    { schedule = A.Geometric { t0 = 2.0, alpha = 0.98 }, steps = 800, init = init2 }
    (A.seed 0w777)

fun showList xs = "[" ^ String.concatWith "," (List.map Int.toString xs) ^ "]"
val () = line ("  start " ^ showList init2 ^ "   inversions = " ^ fmt 0 (inversions init2))
val () = line ("  best  " ^ showList (#best res2) ^ "   inversions = " ^ fmt 0 (#bestEnergy res2))
val () = line ""

val () = line "==============================================================="
