# Which critical temperatures are computable?

## Uncomputable in long-range chains and with hard constraints, computable for finite-range Ising ferromagnets

Seth Douglas and Nidhal Mghirbi. Preprint, version 2.0.0, November 2026. [Archive DOI](https://doi.org/10.5281/zenodo.24613542) (all versions); version 2.0.0: [10.5281/zenodo.24665146](https://doi.org/10.5281/zenodo.24665146); version 1.0.0: [10.5281/zenodo.24613543](https://doi.org/10.5281/zenodo.24613543)

Version 1.0.0 was titled *Which critical temperatures are computable? Ising pair ferromagnets and ideal Bose gases*.

## Abstract

A model given by finite computable data has computable finite-volume quantities; is its critical temperature computable? We show that the answer depends on the model class, in terms of left-c.e. reals: numbers a computer can approximate from below, in general without ever knowing how close it is, such as Chaitin's halting probability Ω. On the integer line, the finite critical inverse temperatures of translation-invariant Ising pair ferromagnets with an effectively summable tail are exactly the positive left-c.e. reals, answering for this class a question of Spandl (2008). At finite range with rational couplings, critical points are computable for periodic Ising pair ferromagnets in d ≥ 2, nearest-neighbour integer-q Potts ferromagnets in d ≥ 3 and further finite-energy classes. With hard constraints, noncomputable values return: for every left-c.e. inverse temperature in an explicit interval, values built from Ω included, one translation-invariant finite-range model of Ising spins on a hard-constrained square-lattice tile layer, tiles and spins in equilibrium together, orders exactly above it, with uniformly exponentially decaying spin correlations in every Gibbs measure strictly below and two ordered translation-invariant states strictly above. With a fixed finite penalty per forbidden pattern instead, no algorithm computes these ordering points from the model data, even with worst-case error strictly smaller than half of that interval, and order can set in, disappear and return as the temperature falls; whether a single finite-range model with finite energies can have a noncomputable ordering point is open. Ideal Bose gases in one and two dimensions show the same phenomenon in their saturation points, with no interaction at all. These are infinite-volume statements; they give no way to read a noncomputable number from finite data.

## Results

The finite critical inverse temperatures of computable summable translation-invariant one-dimensional Ising pair ferromagnets are exactly the positive left-c.e. reals. Effective summability is part of the input. At prescribed positive rational row T, the range is exactly the left-c.e. reals above 1/T.

For every left-c.e. T in (b(1),b(0)), Theorem K computes from a lower enumeration of T one translation-invariant finite-range hard-tile magnet on Z^2, with a finite tile alphabet and nearest-neighbour Ising bonds of strength 1 or 2, whose spin-ordering point is T. Here b(x) is the unique positive root of 2 beta (1+x)+log(tanh beta)=0. Below T every Gibbs law has uniform exponential spin-correlation decay; above T fully translation-invariant opposite ordered states exist. The assertion at T is limited to the periodic-fibre clause in the theorem. Every c.e. degree occurs, and dimension two is minimal for this finite-range spin-flip dichotomy.

Theorems S and T replace each hard constraint by a finite rational penalty E per forbidden pattern. On tables built by the construction, whose hard shift is conjugate by a letter map to that of a fixed output of Theorem K, no algorithm computes the spin-ordering onset C_E from the table at any fixed rational E>0: neither one-sided approximation is uniform, and no algorithm has worst-case error below half of the window (b(1),b(0)). At E=1, on tables with the same bit image, strict disorder versus a positive magnetization gap at one fixed rational inverse temperature is undecidable; the ordered side is co-c.e.-complete. Also at E=1, every odd list of distinct rational fugacities inside the window is exactly the list of alternating transitions of one table, and one conjugate table is ordered at log(2)/2 and disordered at every other inverse temperature in [0,2/5]. One conjugate table has onset log(3)/3 at E=1 and onsets tending to log(2)/2 as E increases to 1. Every onset these theorems determine exactly is computable.

Theorems L-R give computable finite-energy onsets for reflection-compatible Potts and coupled agreement rewards (including cubic integer-q Potts in d>=3), measured planar colours with auxiliary equality/subgroup tests, and the stated annealed attractive tile environments. The physical-ray result assumes, besides supermodularity, increasing rewards or nonnegative Walsh coefficients. Theorem R assumes the strong palette size divides the alphabet size (always true for one strong colour). One finite-range finite-rational-energy magnet with a noncomputable single spin-ordering onset and the stated strict phases remains an open problem. Finite-energy uncomputable phase diagrams already exist, as discussed in the paper; the open problem asks for this single-cut form.

For ideal gases of fixed positive rational density and total hopping, with effective summability and positive coordinate-neighbour hopping, the finite saturation points in dimensions one and two are exactly the left-c.e. reals above log(1+1/rho)/T. Each value is realized by a hopping whose canonical condensation onset on periodized cubic lattices at N=floor(rho*volume) is that value. In dimensions at least three, saturation is uniformly computable from these hopping data.

Theorem J gives a terminating algorithm for finite-range periodic Ising pair ferromagnets with positive rational couplings in dimension at least two. Its lower search uses subcritical sharpness on weighted quasi-transitive graphs, an extension stated without proof by Duminil-Copin, Raoufi and Tassion; an appendix gives a proof. For one spin per site of Z^d, d>=2, with computable couplings, an effective l1 tail and a finite first moment, the onset is uniformly computable on the promise of finiteness, and 1/(1+beta_c) is uniformly computable without that promise.

At inverse-square decay, the critical jump inequality is saturated. This is an open problem of Aizenman, Chayes, Chayes and Newman (1988), first claimed in a 2026 preprint by Bhattacharya. Lower tail certificates approaching the asymptotic coefficient make the onset computable; without effective approach, every c.e. degree occurs at fixed rational row and coefficient. For the unit inverse-square chain J(r)=1/r^2, the analytic bracket is 0.5645 < beta_c < 16. A computer-assisted bracket, verified by two independently written programs, is 631/1000 < beta_c < 11544/7225 (= 1.59778...), with m(11544/7225) >= 17/20. The half-line and full-line critical points coincide, answering Problem 1 of Berger, Johansson and Öberg (2025); we found no earlier solution. Nothing is claimed about half-line order at the critical point itself.

For long-range hopping, the infinite-volume limit of a canonical vacancy on the specified monotone rings can have degree 0'. The grand-canonical ideal vacancy at density one is 1/2. For one fixed nearest-neighbour gas in three dimensions, computable nested slab sequences realize every finite limit-computable zero-mode onset at or above the cubic onset. The noncomputable information lies in specially chosen infinite-range tails, a hard tile language, or the box sequence; these are infinite-volume assertions, not finite-data readouts.

The theorem proofs are given in the text, including the finite-injury budgets and the singular-integral averaging construction. The external inputs are named explicitly.

## Archive contents

- `paper/` contains the manuscript PDF, the LaTeX sources, the plain-text abstract, build instructions and its own `SHA256SUMS`.
- `paper/programs/` holds the exact finite arithmetic verifications (Python standard library only): `verify.py` and, for the hard-tile and finite-energy identities, `new_checks.py`.
- `paper/programs-bracket/` holds the two independent implementations behind the computer-assisted bracket for J(r) = 1/r², with expected outputs.
- The root contains citation metadata, licensing information and `SHA256SUMS`, the SHA-256 digest of every distributed file except the checksum list itself. Verify it from the archive root with `sha256sum -c SHA256SUMS`.

## Build the paper

From `paper/`, run three pdfLaTeX passes:

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

MiKTeX users may add `-disable-installer`. No bibliography program, external images or shell escape is required. [Build instructions](paper/README.txt)

## Reproduce the checks

From `paper/`, with Python 3.10 or later and the standard library only:

```sh
python3 programs/verify.py
python3 programs/new_checks.py
```

The expected final lines are `PASS: all finite arithmetic verifications` and `PASS: all new finite arithmetic verifications`. The bracket programs need Python 3.10 or later and numpy for three of the seven programs; `paper/programs-bracket/README.txt` gives the exact commands, running times and expected outputs.

## Changes in version 2.0.0

The title now states the answer. The sections, proofs and statements of version 1.0.0 are unchanged, apart from the introduction, the discussion and the reproducibility appendix. The abstract and introduction are rewritten around the question, and the discussion states the open question that remains. New results:

- Theorem K: for every left-c.e. inverse temperature T between b(1) and b(0), about 0.3047 and 0.4407, one translation-invariant finite-range model of Ising spins on a hard-constrained square-lattice tile layer, computed from a lower enumeration of T, orders exactly above T. Below T every Gibbs measure has uniformly exponentially decaying spin correlations; above T two ordered translation-invariant states exist. Every c.e. degree occurs, and dimension two is minimal for this dichotomy at finite range.
- Theorems L-R: computable ordering points for finite-energy classes: reflection-compatible Potts and agreement rewards, including nearest-neighbour integer-q Potts ferromagnets in d >= 3, coupled colour layers, a measured planar colour with auxiliary equality and subgroup tests, and attractive annealed tile environments under the stated hypotheses.
- Theorems S and T: with a fixed finite rational penalty per forbidden pattern in place of each hard constraint, no algorithm computes the ordering point uniformly from the constructed tables, not even one-sidedly or with worst-case error strictly smaller than half of the window, and single tables can order, disorder and order again as the temperature falls, order at one isolated temperature, or have an ordering point that jumps as the penalty varies. A new appendix gives the proofs.
- The open question: one finite-range magnet with finite rational energies whose spin order sets in at a single noncomputable inverse temperature.

A new program, `paper/programs/new_checks.py`, checks the finite identities of the new sections; `exact_checks.py` now counts and reports each block of checks.

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *Which critical temperatures are computable? Uncomputable in long-range chains and with hard constraints, computable for finite-range Ising ferromagnets*. Version 2.0.0. [Archive DOI](https://doi.org/10.5281/zenodo.24613542) · [Repository](https://github.com/Apsiape/critical-temperatures) · [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; the programs under MIT or Apache-2.0, at your option. [Licensing details](RIGHTS.md)
