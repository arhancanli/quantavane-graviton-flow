Programs for "Geometric flows of free gravitons on a spacelike slice are conformal" (Arhan Canli, Quantavane), version 1.0.

Python 3.9 or newer. check_all_flows.py and check_d5.py need numpy; the others use the standard library only.
Run them inside this folder. Each needs between one second and one minute. The last line is RESULT ALL CHECKS PASSED, or the number
of checks that did not pass and an exit code different from zero. ./run_and_check.sh COMMAND runs a program and stops with an error
unless this line is in the output. All programs use exact arithmetic. The proofs do not depend on them.

1. python3 check_spinor.py       modulo 2^31 - 1
   The two linear equations of the proof of Theorem 1 for m = 2s = 2, ..., 7: for m >= 3 only the trivial solutions.
   Control: m = 2 (photons), where the shear and the lapse are free.

2. python3 check_all_flows.py    modulo 32749
   Flat slice, D = 4: all differential operators of order <= 1 and <= 2 with polynomial matrix coefficients that respect the
   constraint. Order 1: 16 = 15 conformal Killing fields + 1 constant. Order 2: 100 = 1 + 15 + 84.
   Control: photons, where the number of solutions grows without end.

3. python3 check_flat_slice.py   rational numbers
   The divergence of the flow along N nu on plane waves; the conformal shift and its weight.
   Controls: a trace-free second derivative of N; a wrong weight; a shift that is not conformal; the Maxwell field.

4. python3 check_d5.py           modulo 65537 and integers
   D = 5: the first-order and zero-order conditions of Section 5, and the flow with a free function (Gauss-Bonnet density).
   Controls: the Maxwell field; the flow without the trace term.
