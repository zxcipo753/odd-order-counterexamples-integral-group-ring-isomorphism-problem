# Non-isomorphic finite groups of odd order with isomorphic integral group rings

Qian Peng and Peiwei Wu · January 1, 2027 · Release 1.0.0

[Manuscript](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/odd-order-counterexamples-integral-group-ring-isomorphism-problem)

Five pairwise non-isomorphic groups of order $5^{11} \cdot 149^{150} \cdot 199^{150}$ have isomorphic integral group rings. The isomorphisms preserve augmentation. The same construction gives a class of order five in the central Picard group of the common ring.

## Reading the proof

- Sections 2–3 specify all groups, actions and field elements. Write $E=\mathbb F_{25}$, choose $\omega^2=2$, and put $f(x)=\omega x^5$.
- Section 4 classifies the 625 linear twists $G_F$ by the alternating form $\partial F(x,y)=\operatorname{tr}(xF(y)-yF(x))$. Each of the five representatives $G_{af}$, with $a\in\mathbb F_5$, accounts for 125 twists.
- Sections 5–9 construct the two localized maps and factor their rational comparison into units $1+n_j$ with $n_j^2=0$. Section 8 includes a line on which omitting the central correction would invalidate the comparison.
- Section 10 gives the integral isomorphism by the Chinese remainder theorem. In the ordered product $u_a=\prod_j(1+d_a n_j)$ take $a=150$ and set $d_a$ equal to 1 modulo $199^a$ and 0 modulo $5^a$ and $149^a$.
- Section 11 changes the distinguished prime to 5 and proves that the resulting bimodule class has exact order five. Section 12 discusses the scope of the result and the finite checks.

The manuscript includes its bibliography. The proof is independent of the computation.

## Run the checks

Use Python 3.8 or later with the standard library. From the directory containing `verify.py`, run

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

A successful run exits with status 0 and ends with

```text
PASS: finite checks only. See main.tex for the algebraic proofs.
```

The program checks the field arithmetic, multiplication with carries, representation relations, commutator tensor, twist classification, local coefficient identities and transport. It also checks the projectors by integer convolution and tests elementary matrix identities and CRT approximation in small examples. The orbit calculations cover 159 orbits and 78,375 translations, including 24 nonzero line corrections.

The counts refer to the permitted subspaces and linear conditions. The program does not enumerate the full groups or their characters, construct the full group rings, or compute the coefficients of the final group basis. It uses the proved fifth-power relation for the Fourier correction.

## Citation and license

Use [CITATION.cff](CITATION.cff) for citation metadata. [Zenodo metadata](.zenodo.json) accompanies this release. The manuscript and program are distributed under [Creative Commons Attribution 4.0 International](LICENSE). Correspondence may be sent to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
