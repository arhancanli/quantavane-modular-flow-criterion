One small program. The proofs in the paper do not depend on it.
  check_edge.py   exact rational numbers, no packages, about one second
                  A  values at the edge after the change of the conformal factor (Section 3)
                  B  order-zero part of the stationarity equation at the edge, n = 3 (Sections 3 and 5)
                  C  ball in a flat slice, ball in a hyperboloid, hemisphere (Section 1.5)
                  D  kernel identity for the massless vacuum in a ball (Section 10)
It prints its tests with "ok" or "PROBLEM", and one last line that begins with RESULT. Tests with the name "control" are
wrong statements on purpose; a control that does not fail counts as a problem.
  ./run_and_check.sh python3 check_edge.py
succeeds only if there is exactly one RESULT line and it is "RESULT ALL CHECKS PASSED".
