# Which critical temperatures are computable?

## Ising pair ferromagnets and ideal Bose gases

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.0.0, November 2026. [Archive DOI](https://doi.org/10.5281/zenodo.24613542) (all versions); version 1.0.0: [10.5281/zenodo.24613543](https://doi.org/10.5281/zenodo.24613543)

## Abstract

Which critical inverse temperatures can a computable interaction have? For translation-invariant Ising pair ferromagnets on the integer line, with an effective summable tail, the finite values are exactly the positive left-c.e. reals. This answers Spandl's 2008 question. For ideal Bose gases with the same effective hopping data, positive coordinate-neighbour hopping and fixed positive rational total hopping and density, saturation points in dimensions one and two are exactly the left-c.e. reals above an explicit floor, and each value is realized by a hopping whose canonical condensation onset is that value. In dimensions at least three, saturation is computable. For finite-range periodic Ising pair ferromagnets with positive rational couplings in dimension at least two, a terminating algorithm computes the critical point; its lower search uses a proof, given here, of the quasi-transitive sharpness extension stated by Duminil-Copin, Raoufi and Tassion. A finite first moment gives a one-spin corollary. At inverse-square decay we prove saturation of the magnetization jump inequality, an open problem of Aizenman, Chayes, Chayes and Newman first claimed in a 2026 preprint by Bhattacharya. We also prove that the half-line and full-line critical points coincide there, answering a question of Berger, Johansson and Öberg. For couplings 1/r², a computer-assisted bracket, verified by two independently written programs, is 0.631 to 1.598. Lower tail certificates approaching the asymptotic coefficient make the critical point computable, while every c.e. degree can occur in the approach to a fixed coefficient. For long-range hopping, the infinite-volume limit of a canonical empty-site probability can have the degree of the halting problem. For one fixed three-dimensional nearest-neighbour gas, computable nested slabs realize every finite limit-computable zero-mode onset at or above the cubic onset.

## Results

The finite critical inverse temperatures of computable summable translation- invariant one-dimensional Ising pair ferromagnets are exactly the positive left-c.e. reals. Effective summability is part of the input. At prescribed positive rational row T, the range is exactly the left-c.e. reals above 1/T.

For ideal gases of fixed positive rational density and total hopping, with effective summability and positive coordinate-neighbour hopping, the finite saturation points in dimensions one and two are exactly the left-c.e. reals above log(1+1/rho)/T. Each value is realized by a hopping whose canonical condensation onset on periodized cubic lattices at N=floor(rho*volume) is that value. In dimensions at least three, saturation is uniformly computable from these hopping data.

Theorem J gives a terminating algorithm for finite-range periodic Ising pair ferromagnets with positive rational couplings in dimension at least two. Its lower search uses subcritical sharpness on weighted quasi-transitive graphs, an extension stated without proof by Duminil-Copin, Raoufi and Tassion; an appendix gives a proof. For one spin per site of Z^d, d>=2, with computable couplings, an effective l1 tail and a finite first moment, the onset is uniformly computable on the promise of finiteness, and 1/(1+beta_c) is uniformly computable without that promise.

At inverse-square decay, the critical jump inequality is saturated. This is an open problem of Aizenman, Chayes, Chayes and Newman (1988), first claimed in a 2026 preprint by Bhattacharya. Lower tail certificates approaching the asymptotic coefficient make the onset computable; without effective approach, every c.e. degree occurs at fixed rational row and coefficient. For the unit inverse-square chain J(r)=1/r^2, the analytic bracket is 0.5645 < beta_c < 16. A computer-assisted bracket, verified by two independently written programs, is 631/1000 < beta_c < 11544/7225 (= 1.59778...), with m(11544/7225) >= 17/20. The half-line and full-line critical points coincide, answering Problem 1 of Berger, Johansson and Öberg (2025); we found no earlier solution. Nothing is claimed about half-line order at the critical point itself.

For long-range hopping, the infinite-volume limit of a canonical vacancy on the specified monotone rings can have degree 0'. The grand-canonical ideal vacancy at density one is 1/2. For one fixed nearest-neighbour gas in three dimensions, computable nested slab sequences realize every finite limit-computable zero-mode onset at or above the cubic onset. The noncomputable information lies in specially chosen infinite-range tails or in the box sequence; these are infinite-volume assertions.

The theorem proofs are given in the text, including the finite-injury budgets and the singular-integral averaging construction. The external inputs are named explicitly.

## Archive contents

- `paper/` contains the manuscript PDF, the LaTeX sources, the plain-text abstract, build instructions and its own `SHA256SUMS`.
- `paper/programs/` holds the exact finite arithmetic verifications (Python standard library only).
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

```sh
python3 paper/programs/verify.py
```

The expected final line is `PASS: all finite arithmetic verifications` (Python 3.10 or later, standard library only). The bracket programs need Python 3.10 or later and numpy for three of the seven programs; `paper/programs-bracket/README.txt` gives the exact commands, running times and expected outputs.

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *Which critical temperatures are computable? Ising pair ferromagnets and ideal Bose gases*. Version 1.0.0. [Archive DOI](https://doi.org/10.5281/zenodo.24613542) · [Repository](https://github.com/Apsiape/critical-temperatures) · [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; the programs under MIT or Apache-2.0, at your option. [Licensing details](RIGHTS.md)
