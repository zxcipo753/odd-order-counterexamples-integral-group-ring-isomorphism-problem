# Five groups of odd order and a central Picard class of their common integral group ring

Qian Peng and Peiwei Wu &middot; Version 1.0.3 &middot; First released January 1, 2027

[Manuscript](main.pdf) &middot; [Manuscript source](main.tex) &middot; [Verification program](verify.py) &middot; [Citation](CITATION.cff) &middot; [Concept DOI](https://doi.org/10.5281/zenodo.25859617) &middot; [Repository](https://github.com/zxcipo753/odd-order-counterexamples-integral-group-ring-isomorphism-problem)

An alternating form classifies 625 linear twists of groups of order $5^{11}\cdot149^{150}\cdot199^{150}$ into five isomorphism types. Each type contains 125 twists. The five groups have a common augmented integral group ring $\mathbb ZG$. The construction also gives an explicit class of exact order five in $\operatorname{Picent}(\mathbb ZG)$.

## Relation to earlier work

Diego Garc&iacute;a-Lucas gave the first public odd-order counterexamples (5 December 2026) via two-prime families in [*Infinite families of odd-order groups with isomorphic integral group rings*](https://github.com/diegog-l/oddiso). For any distinct odd primes $p,q$, [Theorem A](https://github.com/diegog-l/oddiso/blob/c7a48a90b12910bffead870e2003bd22c2c8e316/odd_iso_family.tex#L66-L80) gives $p$ pairwise non-isomorphic, directly indecomposable groups with isomorphic integral group rings. This already gives five groups for $p=5$. We adapt the elementary factorization and single-scalar approximation of [Lemmas 2.3&ndash;2.4](https://github.com/diegog-l/oddiso/blob/c7a48a90b12910bffead870e2003bd22c2c8e316/odd_iso_family.tex#L144-L206) to two normal factors. Deleting either factor in our family makes all the twists isomorphic.

[Keating](https://doi.org/10.1112/S0025579300009682) obtained nontrivial Picard classes from outer automorphisms of groups of prime-power order. Here the quotient detects a class on the full three-prime group ring.

## Reading the proof

- **Sections 2&ndash;4** define the actions and classify the twists. For $E=\mathbb F_{25}$, $\omega^2=2$ and $f(x)=\omega x^5$, the invariant is $\partial F(x,y)=\operatorname{tr}(xF(y)-yF(x))$. Evaluating it at $(1,\omega)$ gives $0,2,4,1,3$ for $G_{tf}$ with $t=0,1,2,3,4$, separating all ten pairs.
- **Sections 5&ndash;9** compare the localized isomorphisms. When the stabilizer lines coincide, a group element restores commutation with the stabilizer and a permutation unit restores the action on coefficients. The comparison factors as $\prod_j(1+n_j)$ with $n_j^2=0$. Every word in the $n_j$ has denominator dividing $5^3|N|$, where $|N|=149^{150}199^{150}$.
- **Section 10** scales all factors by one Chinese remainder scalar. The integral isomorphism uses the least nonnegative $d_a(199)$ congruent to 1 modulo $199^a$ and 0 modulo $5^a$ and $149^a$. Every integer precision $a\ge150$ suffices. The proof makes no claim of minimality.
- **Section 11** keeps the factor order fixed and uses $F=f$ and $d_{150}(5)$. The bimodule class has exact order five over the integers and the 5-adic integers. It becomes trivial over the $p$-adic integers for every other prime $p$.
- **Section 12** describes the scope of the classification and the finite checks.

## Running the checks

The program requires Python 3.8 or later and only the standard library. From this directory, run

~~~sh
python3 -I -B -W error verify.py
~~~

A successful run exits with status 0 and ends with

~~~text
PASS: finite checks only. See main.tex for the algebraic proofs.
~~~

The program checks field arithmetic, carries, representation identities and the commutator tensor. It tests the proposed lift for all 625 twist differences. The counts 480, 48 and 2 are numbers of linear maps surviving successive necessary conditions.

For $F=f$ the program tests local coefficient identities and transport on two sets of subspaces. Each test uses one grid per ordered pair of subspaces except $(X,X)$.

| Lines tested | Orbits | Cells | Transports | Nonzero corrections |
|---|---:|---:|---:|---:|
| All six lines | 159 | 3,135 | 78,375 | 24 |
| Three lines realized by Fourier labels | 84 | 1,680 | 42,000 | 12 |

The counts omit Fourier multiplicities. The transport check records the correcting unit by its action label and uses the fifth-power identity proved in Section 7. A separate nonlinear example tests the matched coordinates, trace pairing and reciprocal scalar actions in both coefficient fields.

The program checks the quotient projectors by integer convolution. At precision 150 it tests all three residues for each of the two scalars. In the integral group ring of a cyclic group of order five it checks a product of 24 scaled transvections, the reversed inverse, both inverse products and the required congruences. Evaluation in the actual corner, integral descent and the order of the Picard class are proved in the paper. The program does not construct the full group rings or enumerate all Fourier terms.

## Formalization in Lean 4

The accompanying [Lean 4 archive](https://github.com/zxcipo753/odd-order-counterexamples-integral-group-ring-isomorphism-problem/releases/download/v1.0.3/odd-order-isomorphism-problem-integral-group-rings-lean4-v103.tar.gz) formalizes the sixteen numbered results of the manuscript (Theorem A, eleven lemmas, and four propositions) in Lean 4.35.0 against Mathlib, with independent replay checks using `leanchecker`, `leanchecker-paranoid`, and `nanoda_bin` under `propext`, `Classical.choice`, and `Quot.sound`. The archive contains **36,462,307 bytes** and has SHA-256 digest `3f0a2023dba581da83b02e264f082f9e02a566933152d2f8c91840d4353e1a07`. Examples 8.2–8.3 and unnumbered remarks remain outside the formalization; finite orbit representatives and complements are chosen via classical choice rather than the optional lexicographic convention of Section 10, and no Lean proof depends on `verify.py`. The archived `replay.sh` (`a521dd6b...`) differs from the script digest (`39575655...`) recorded in the historical dual-replay logs only in `nanoda_bin` executable path discovery and log formatting; the pinned kernel binary digests, proof exports, and historical replay logs are preserved verbatim.

Unpack the archive into a `lean4/` subdirectory beside `main.tex` and `verify.py` to run its integrity check:

~~~sh
mkdir -p lean4
tar -xzf odd-order-isomorphism-problem-integral-group-rings-lean4-v103.tar.gz -C lean4
(cd lean4 && shasum -a 256 -c SHA256SUMS && python3 -I -B -W error audit.py && python3 -I -B -O -W error audit.py)
~~~

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

## Citation and licensing

[CITATION.cff](CITATION.cff) gives the software citation. The manuscript (`main.tex` and `main.pdf`) and the standalone verification program (`verify.py`) in this repository are distributed under [Creative Commons Attribution 4.0 International](LICENSE) (see also [`.zenodo.json`](.zenodo.json)). The Lean 4 formalization library and its audit scripts inside the separate Lean 4 release archive are distributed under the MIT License included in that archive.

Correspondence goes to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
