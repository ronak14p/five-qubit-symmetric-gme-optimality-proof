# Exact Global Optimality and Uniqueness of the Maximally Entangled 5-Qubit Permutation-Symmetric Pure State

Ronak Patel (Avon Labs) · December 13, 2026

[Read the paper](paper/five-qubit-symmetric-gme-optimality.pdf) · [LaTeX source](paper/five-qubit-symmetric-gme-optimality.tex) · [Verification receipt](RUN_RECEIPT.md)

The square-pyramid state maximizes logarithmic geometric entanglement among permutation-symmetric pure states of five qubits. The computer-assisted proof combines an analytic estimate near the five product contacts with exact exclusion of competitors in four coordinate charts.

## Theorem

Let $M$ be the root in $(0.2988,0.2990)$ of

$$12824T^4 - 32316T^3 + 27634T^2 - 9141T + 1024 = 0.$$

The minimum squared maximum product overlap and maximum geometric entanglement are

$$\Lambda_5^* = M = 0.29889922303584485766\ldots,\qquad E_G^*(5) = -\log_2 M = 1.74226894803458823626\ldots.$$

Equality holds exactly on the orbit of $\sqrt M\,|D_5^0\rangle + \sqrt{1-M}\,|D_5^4\rangle$ under collective $SU(2)$ rotations and global phase. Here $D_5^j$ denotes the normalized Dicke state of weight $j$. The result concerns the symmetric subspace only.

## Reproduce the finite proof

Use Python 3 with the standard library from the repository root. The archived trees are sufficient for offline replay.

```sh
python3 -B verify_primary.py
python3 -B verify_independent.py
```

Each program reads `certificates/constants.json` and `certificates/chart2.gz` through `chart5.gz`. The primary verifier uses dyadic boxes and separable quadratic bounds. The independent verifier checks all 64 vertices of each affine leaf. Each covers 296,843 product witnesses and 326 local leaves across four charts and rejects 16 negative controls. The local leaves rely on the five-contact lemma in Section 4. Both commands must exit 0. Check file integrity with `sha256sum -c SHA256SUMS.txt`.

## Prior work and review

[Martin et al. (2010)](https://arxiv.org/abs/1003.0593) identified the pyramid numerically and gave the equivalent polynomial for the overlap deficit. [Aulbach, Markham and Murao (2010)](https://arxiv.org/abs/1003.5643) described the contacts and algebraic parameters. The contribution claimed here is a global exclusion and uniqueness proof over all symmetric pure states of this degree. The literature search cannot establish priority.

AI assisted development and writing. A separate Gemini model reviewed the proof and code, replayed the certificates and tested perturbations and altered inputs. Human peer review remains outstanding. The programs certify finite arithmetic and coverage. They do not formally verify the analytic arguments.

## License

The code and certificate data use the MIT License. The manuscript uses CC BY 4.0. See [LICENSE](LICENSE).
