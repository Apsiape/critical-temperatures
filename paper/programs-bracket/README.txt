Certified bracket for the unit inverse-square Ising chain
=========================================================

These programs check the finite inequalities of the appendix "A certified
bracket for the pure inverse-square chain":

    631/1000 < beta_c < 11544/7225,    m(11544/7225) >= 17/20,

for J(r) = 1/r^2, energy -sum_{x<y} J(y-x) s_x s_y, field h sum_x s_x.

Two independently written implementations check each side:
  Implementation A: the two certificate programs and three exact checkers.
  Implementation B: second_upper_engine.py and second_lower_engine.py.
The two use different arithmetic models; the appendix describes both.

Requirements
------------
Python 3.10 or later.
numpy is needed for lower_two_tail_certificate.py, upper_refine_certificate.py
and second_lower_engine.py. The other four programs use only the standard
library.
Reference platform for the expected outputs: Python 3.13.12, numpy 2.4.3
(OpenBLAS), x86-64.

Commands
--------
Run from this directory, in this order. Each program writes its record next
to itself.

  1. python3 lower_two_tail_certificate.py 16 20 10 0.631 0.890164 1/20000
       Lower side, Implementation A (proves beta_c > 631/1000).
       About 8 minutes; peak memory 0.41 GB. Writes two trial vectors of
       121 MB each, which program 7 reads. Delete them afterwards.
  2. python3 upper_refine_certificate.py 88 11544/7225 17/20 91/100
       Upper side, Implementation A (proves beta_c < 11544/7225).
       About 1 s; 0.07 GB. Also writes a 63 KB trial vector.
  3. python3 check_tail_minorants.py
       Checks the lower record: all-distance minorant G(r) <= 1/r^2, and
       an exact re-derivation of the field, truncation constant, ratio test
       and jump gap. Under 1 s.
  4. python3 check_upper_scalars.py
       Checks the upper record: exact re-derivation of the bridge constant,
       density loss, invariant threshold, tile weights, minority cost and
       final log inequality. Under 1 s.
  5. python3 check_seed_combinatorics.py
       Exact finite instances of the colour, minority-cost and tiling steps
       of the seed lemma. About 4 s.
  6. python3 second_upper_engine.py
       Upper side, Implementation B: decimal arithmetic with directed
       rounding. About 11 s; 0.02 GB.
  7. python3 second_lower_engine.py
       Lower side, Implementation B. Reads the record and trial vectors of
       program 1. Uses exact parameters, exact matrices and an a priori
       binary64 error bound. About 19 s; 0.21 GB.

Every program prints a JSON line containing "success": true and writes a
JSON record. Any failed assertion stops the program with an error.

Expected outputs
----------------
The directory expected/ holds the standard output (*.stdout.txt) and the
JSON record of each program from the reference run. Their SHA-256 sums are
in SHA256SUMS.

Programs 2-7 are deterministic. Program 1 chooses its trial vectors by BLAS
power iteration, so on another BLAS build its trial vectors, iteration counts
and last digits of the spectral intervals may differ. What must reproduce
there is "success": true and a ratio margin of about 2.18e-8.

On the reference platform the trial vectors had these SHA-256 sums (they
are also recorded inside the JSON records):
  38a759636ff2e0198f757ebc99f36af4b8496851bda41c3ece74c2f37010296f  lower_..._field0.npy
  4f05a9d3c0dc8917fa39e9281452424f094517460de7cfd6ab270e7b4b126a04  lower_..._field1.npy
  e4407c5f75b2f12b71acaa6d8524710d0a712358589507055cf2e2825f836187  upper_..._trial.npy

Margins on the reference run
----------------------------
Lower: U1/((1-delta) L0) is below the e^{u/20000} bound by
  2.18091e-8 (Implementation A) and 2.18092e-8 (Implementation B).
Upper: log(x_*/A_0^2) exceeds the seed bound by
  0.00274329 (Implementation A),
  0.00434514 (Implementation B), and
  0.02577136 (Implementation B with the exact end-segment cost).
Bridge constant: log(eps) exceeds its requirement by 2.5e-16. A tight but
rigorous margin; Implementation A checks it by an exact 625th-power
comparison.

What each file checks
---------------------
lower_two_tail_certificate.py
  Builds the two-exponential reference interaction and the finite
  polynomial tensor transfer matrix. Proves outward Collatz bounds at the
  fields H and H+1/20000. Exact test U1/((1-delta)L0) < sum_{k<=24}
  (u/20000)^k/k!, and 1 - 2 beta u^2 > 0.
upper_refine_certificate.py
  Proposes the bootstrap constants and the seed size. Certifies the bridge
  constant, the residual transfer bound, the tiled denominator and the
  minority cost. Exact final log comparison.
check_tail_minorants.py, check_upper_scalars.py, check_seed_combinatorics.py
  Exact rational re-derivations, as listed under Commands.
second_upper_engine.py, second_lower_engine.py
  Independent re-implementations of the two acceptance tests.

Labels in program comments
--------------------------
Some comments and record fields use short labels for the upper-side
inequalities of the appendix:
  U1  the bridge-constant condition on eps in the overlap-recursion lemma;
  U2  the overlap recursion itself;
  U3  the invariant threshold of the iteration lemma;
  U4  the colour factor, U5 the smooth minority cost (C_s = C_phi),
  U6  the residual run-length transfer bound, in the seed lemma;
  U7  the final seed bound of the seed lemma.
In the lower-side programs, K0 denotes the reference kernel G of the appendix.
