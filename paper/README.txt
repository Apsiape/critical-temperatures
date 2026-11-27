Which critical temperatures are computable?
Ising pair ferromagnets and ideal Bose gases
Seth Douglas and Nidhal Mghirbi
Version 1.0.0, November 2026

The finite critical inverse temperatures of computable summable translation-
invariant one-dimensional Ising pair ferromagnets are exactly the positive
left-c.e. reals. Effective summability is part of the input. At prescribed
positive rational row T, the range is exactly the left-c.e. reals above 1/T.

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
in specially chosen infinite-range tails or in the box sequence; these are
infinite-volume assertions.

The theorem proofs are given in the text, including the finite-injury budgets
and the singular-integral averaging construction. The external inputs are named
explicitly.
Archive and programs: https://github.com/Apsiape/critical-temperatures

Build from this directory using an existing pdfLaTeX installation, three times:
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
MiKTeX users may add -disable-installer.
No bibliography processor, shell escape, or package installation is required.

Run the exact finite arithmetic verifications with Python 3.10 or later:
python3 programs/verify.py
The program uses only the standard library and exact rational arithmetic and
finishes in well under a second. Expected final line:
PASS: all finite arithmetic verifications

The computer-assisted bracket has its own programs in programs-bracket/. They
need Python 3.10 or later, and numpy for three of the seven programs.
programs-bracket/README.txt gives the exact commands, running times (about
eight minutes in total) and expected outputs with their SHA-256 sums.

main.pdf is the built paper; main.tex and its included sources form the complete
source. Appendix A proves the quasi-transitive sharpness proposition, Appendix B
proves the computer-assisted bracket, and the reproducibility appendix describes
each finite verification.
