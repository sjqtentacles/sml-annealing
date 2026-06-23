(* entry.sml -- runs every suite and exits with a status code. *)

fun runAllSuites () =
  ( Harness.reset ()
  ; MetropolisTests.run ()
  ; QuadraticTests.run ()
  ; DeterminismTests.run ()
  ; BestTests.run ()
  ; GreedyTests.run ()
  ; Harness.run () )

fun main () =
  OS.Process.exit
    (if runAllSuites () then OS.Process.success else OS.Process.failure)
