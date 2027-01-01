# Five groups of odd order and a central Picard class of their common integral group ring

Qian Peng and Peiwei Wu · January 1, 2027 · Release 1.0.2

[Manuscript](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/odd-order-counterexamples-integral-group-ring-isomorphism-problem)

An alternating form classifies all 625 linear twists in a family of groups of order $5^{11}\cdot149^{150}\cdot199^{150}$. The five isomorphism types have a common augmented integral group ring $\mathbb ZG$. We construct an explicit class of exact order five in $\operatorname{Picent}(\mathbb ZG)$.

## Prior work and release history

Diego García-Lucas gave the first public odd-order counterexamples in [*Infinite families of odd-order groups with isomorphic integral group rings*](https://github.com/diegog-l/oddiso), dated **5 December 2026**. [Theorem A](https://github.com/diegog-l/oddiso/blob/c7a48a90b12910bffead870e2003bd22c2c8e316/odd_iso_family.tex#L66-L80) gives $p$ pairwise non-isomorphic, directly indecomposable groups with isomorphic integral group rings for every pair of distinct odd primes $p,q$. These two-prime families already include five groups when $p=5$. [Lemmas 2.3–2.4](https://github.com/diegog-l/oddiso/blob/c7a48a90b12910bffead870e2003bd22c2c8e316/odd_iso_family.tex#L144-L204) give the single-scalar Chinese remainder approximation and the elementary factorization used to apply it.

[Version 1.0.0](https://doi.org/10.5281/zenodo.25859618) omitted this prior work. [Version 1.0.1](https://doi.org/10.5281/zenodo.25860674) corrected that omission and explained which parts of the construction depend on the two normal factors of this three-prime family. Version 1.0.2 attaches the accompanying Lean 4 formalization archive (`odd-order-isomorphism-problem-integral-group-rings-lean4-v102.tar.gz`) without altering any numbered mathematical statement. Deleting either normal factor makes all twists in this family isomorphic. The proof for this family is self-contained.

## Formalization

The release archive `odd-order-isomorphism-problem-integral-group-rings-lean4-v102.tar.gz` (distributed under the MIT License for its original Lean 4 sources and verification scripts) formalizes all sixteen numbered results of the manuscript (Theorem A, eleven lemmas, and four propositions) in Lean 4.35.0 against Mathlib, with independent replay verification using Lean's kernel checker, `leanchecker-paranoid`, and `nanoda_bin` under the standard foundational axioms (`propext`, `Classical.choice`, and `Quot.sound`). Examples 8.2–8.3 and unnumbered discussion remain outside the formalization; classical choice fixes finite orbit representatives and complements rather than imposing the optional lexicographic ordering of Section 10, and no Lean proof depends on `verify.py`.

## Reading the proof

- **Sections 2–4** define the actions and classify the twists. For $E=\mathbb F_{25}$, $\omega^2=2$ and $f(x)=\omega x^5$, the invariant is $\partial F(x,y)=\operatorname{tr}(xF(y)-yF(x))$. The representatives $G_{tf}$ for $t=0,1,2,3,4$ give values $0,2,4,1,3$ at $(1,\omega)$. This separates all ten pairs. Each fiber contains 125 twists.
- **Sections 5–9** compare two localized isomorphisms. When the stabilizer lines coincide, a central correction and a permutation of matrix units reconcile the actions. The comparison factors as $\prod_j(1+n_j)$ with $n_j^2=0$. Every word in the $n_j$ has denominator dividing $5^3|N|$, where $|N|=149^{150}199^{150}$.
- **Section 10** constructs a rank-one generator by scaling all the $n_j$ by one CRT integer. Any integer precision $a\ge150$ suffices. For the integral isomorphism take the least nonnegative $d_a(199)$ congruent to 1 modulo $199^a$ and 0 modulo $5^a$ and $149^a$. The bound is not claimed to be minimal.
- **Section 11** takes $F=f$, $a=150$ and distinguished prime 5. The resulting central Picard class has order five over the integers and over the 5-adic integers. It becomes trivial at every other prime.
- **Section 12** states the scope of the classification and the finite checks.

## Run the checks

Use Python 3.8 or later with the standard library. From the directory containing `verify.py`, run

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
~~~

A successful run exits with status 0 and ends with

~~~text
PASS: finite checks only. See main.tex for the algebraic proofs.
~~~

The standalone deterministic program checks field arithmetic, carries, the representation relations, the commutator tensor and the linear conditions for classification. For **$F=f$** it tests the local coefficient identities and transport on two sets of subspaces. Each uses one grid per ordered pair of subspaces, excluding $(X,X)$.

| Lines included | Orbits | Cells | Transports | Nonzero corrections |
|---|---:|---:|---:|---:|
| All six lines in the enlarged test | 159 | 3,135 | 78,375 | 24 |
| Three lines realized by Fourier labels | 84 | 1,680 | 42,000 | 12 |

These counts omit Fourier multiplicities. The transport check tracks the correcting unit by its action label and uses the proved fifth-power identity. A separate nonlinear example tests the matched coordinates, trace pairing and reciprocal scalars in both coefficient fields.

The program checks quotient projectors by integer convolution. At precision 150 it checks both CRT integers, the 24 ordered transvections of a five-entry quotient block, their reversed inverse and the local congruences. It does not enumerate the full groups or their characters, construct the full rings, or expand the final integral basis. The algebraic proofs are independent of the program.

## Citation and license

Use [CITATION.cff](CITATION.cff) for this release. [Zenodo metadata](.zenodo.json) accompanies the source. The manuscript and Python verification program are distributed under [Creative Commons Attribution 4.0 International](LICENSE); the accompanying Lean 4 formalization archive is distributed separately under the MIT License. Correspondence may be sent to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
