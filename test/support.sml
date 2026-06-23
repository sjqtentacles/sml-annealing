(* support.sml -- shared helpers for the sml-annealing tests.

   Energies, temperatures, and acceptance probabilities are all floating point,
   so comparisons go through an explicit epsilon (`approx`) rather than string
   or structural equality: `Real.toString` differs between MLton and Poly/ML,
   and the analytic expectations only match up to rounding. A loose `eps`
   (1e-9) pins the algebraic identities; `approxTol` allows a looser, problem-
   specific tolerance (e.g. "near the optimum within 1e-2"). *)

structure Support =
struct
  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps

  (* approx with a caller-supplied tolerance. *)
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* A real list is non-increasing iff every adjacent pair is `>=`. Used to
     assert that the best-seen energy never goes up over a run. *)
  fun nonIncreasing [] = true
    | nonIncreasing [_] = true
    | nonIncreasing (a :: b :: rest) =
        a >= b - eps andalso nonIncreasing (b :: rest)
end
