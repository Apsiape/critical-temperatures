Which critical temperatures are computable?
Uncomputable in long-range chains and with hard constraints, computable for finite-range Ising ferromagnets
Seth Douglas and Nidhal Mghirbi
Version 2.0.0, November 2026

The finite critical inverse temperatures of computable summable translation-
invariant one-dimensional Ising pair ferromagnets are exactly the positive
left-c.e. reals. Effective summability is part of the input. At prescribed
positive rational row T, the range is exactly the left-c.e. reals above 1/T.

For every left-c.e. T in (b(1),b(0)), Theorem K computes from a lower
enumeration of T one translation-invariant finite-range hard-tile magnet on
Z^2, with a finite tile alphabet and nearest-neighbour Ising bonds of
strength 1 or 2, whose spin-ordering point is T. Here b(x) is
the unique positive root of 2 beta (1+x)+log(tanh beta)=0. Below T every
Gibbs law has uniform exponential spin-correlation decay; above T fully
translation-invariant opposite ordered states exist. The assertion at T is
limited to the periodic-fibre clause in the theorem. Every c.e. degree occurs,
and dimension two is minimal for this finite-range spin-flip dichotomy.

Theorems S and T replace each hard constraint by a finite rational penalty E
per forbidden pattern. On tables built by the construction, whose hard shift
is conjugate by a letter map to that of a fixed output of Theorem K, no
algorithm computes the spin-ordering onset C_E from the table at any fixed
rational E>0: neither one-sided approximation is uniform, and no algorithm has
worst-case error below half of the window (b(1),b(0)). At E=1, on tables with
the same bit image, strict disorder versus a positive magnetization gap at one
fixed rational inverse temperature is undecidable; the ordered side is
co-c.e.-complete. Also at E=1, every odd list of distinct rational fugacities
inside the window is exactly the list of alternating transitions of one table,
and one conjugate table is ordered at log(2)/2 and disordered at every other
inverse temperature in [0,2/5]. One conjugate table has onset log(3)/3 at E=1
and onsets tending to log(2)/2 as E increases to 1. Every onset these theorems
determine exactly is computable.

Theorems L-R give computable finite-energy onsets for reflection-compatible
Potts and coupled agreement rewards (including cubic integer-q Potts in d>=3),
measured planar colours with auxiliary equality/subgroup tests, and the stated
annealed attractive tile environments. The physical-ray result assumes,
besides supermodularity, increasing rewards or nonnegative Walsh coefficients.
Theorem R assumes the strong palette size divides the alphabet size (always
true for one strong colour).
One finite-range finite-rational-energy magnet with a noncomputable single
spin-ordering onset and the stated strict phases remains an open problem.
Finite-energy uncomputable phase diagrams already exist, as discussed in the
paper; the open problem asks for this single-cut form.

For ideal gases of fixed positive rational density and total hopping, with
effective summability and positive coordinate-neighbour hopping, the finite
saturation points in dimensions one and two are exactly the left-c.e. reals
above log(1+1/rho)/T. Each value is realized by a hopping whose canonical
condensation onset on periodized cubic lattices at N=floor(rho*volume) is that
value. In dimensions at least three, saturation is uniformly computable from
these hopping data.

Theorem J gives a terminating algorithm for finite-range periodic Ising pair
ferromagnets with positive rational couplings in dimension at least two. Its
lower search uses subcritical sharpness on weighted quasi-transitive graphs, an
extension stated without proof by Duminil-Copin, Raoufi and Tassion; an
appendix gives a proof. For one spin per site of Z^d, d>=2, with computable
couplings, an effective l1 tail and a finite first moment, the onset is
uniformly computable on the promise of finiteness, and 1/(1+beta_c) is
uniformly computable without that promise.

At inverse-square decay, the critical jump inequality is saturated. This is an
open problem of Aizenman, Chayes, Chayes and Newman (1988), first claimed in a
2026 preprint by Bhattacharya. Lower tail certificates approaching the
asymptotic coefficient make the onset computable; without effective approach,
every c.e. degree occurs at fixed rational row and coefficient. For the unit
inverse-square chain J(r)=1/r^2, the analytic bracket is 0.5645 < beta_c < 16.
A computer-assisted bracket, verified by two independently written programs,
is 631/1000 < beta_c < 11544/7225 (= 1.59778...), with m(11544/7225) >= 17/20.
The half-line and full-line critical points coincide, answering Problem 1 of
Berger, Johansson and Öberg (2025); we found no earlier solution. Nothing is
claimed about half-line order at the critical point itself.

For long-range hopping, the infinite-volume limit of a canonical vacancy on the
specified monotone rings can have degree 0'. The grand-canonical ideal vacancy
at density one is 1/2. For one fixed nearest-neighbour gas in three dimensions,
computable nested slab sequences realize every finite limit-computable
zero-mode onset at or above the cubic onset. The noncomputable information lies
in specially chosen infinite-range tails, a hard tile language, or the box
sequence; these are infinite-volume assertions, not finite-data readouts.

The theorem proofs are given in the text, including the finite-injury budgets
and the singular-integral averaging construction. The external inputs are named
explicitly.
Archive and programs: https://github.com/Apsiape/critical-temperatures

Build from this directory using an existing pdfLaTeX installation, three times:
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
MiKTeX users may add -disable-installer.
No bibliography processor, shell escape, or package installation is required.

Run the exact finite arithmetic verifications with Python 3.10 or later
(standard library only), from this directory. Use python3 where that is the
name of the Python 3 interpreter.
python programs/verify.py
Expected final line: PASS: all finite arithmetic verifications

python programs/new_checks.py
Expected final line: PASS: all new finite arithmetic verifications

Each block of checks prints PASS or FAIL with the number of checks it
exercised; a failed check, or a block that exercises no checks, ends the run
with FAIL. The new standard-library program certifies the displayed b(0), b(1)
roundings by rational Taylor bounds and checks the layered polynomial, bit
reversal, dyadic flow and annealed residual-score identities. The finite
checks supplement the general proofs.

The computer-assisted bracket has its own programs in programs-bracket/. They
need Python 3.10 or later, and numpy for three of the seven programs.
programs-bracket/README.txt gives the exact commands, running times (about
eight minutes in total) and expected outputs with their SHA-256 sums.

main.pdf is the built paper; main.tex and its included sources form the complete
source. The quasi-transitive appendix proves sharpness, the bracket appendix
proves the computer-assisted bracket, and the reproducibility appendix describes
each finite verification.
