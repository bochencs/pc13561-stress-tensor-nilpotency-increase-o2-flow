# Stress-Tensor Nilpotency Increases from 3 to 5 in a Mass Deformation of the Free $O(2)$ Theory (PC-13561)

Complete negative resolution (counterexample) to OpenPhysics Commons **PC-13561** (`PC-013561`): *RG monotonicity of the stress-tensor nilpotency index of 4d $\mathcal{N}=2$ SCFTs* (Deb, Meneghelli, and Rastelli, `arXiv:2503.05975`, Conjecture 2).

## Main Result

**Answer: No.** The stress-tensor nilpotency index in Zhu's $C_2$ algebra $R_V = V/C_2(V)$ is **not** monotonically non-increasing along 4d $\mathcal{N}=2$ renormalization group flows. Under the $\mathcal{N}=2$-preserving hypermultiplet mass deformation
$$\mathcal{N}=4\ O(2) \xrightarrow{\ \mathcal{N}=2\ \text{hypermultiplet mass}\ } \mathcal{N}=2\ \text{pure}\ O(2),$$
the chiral algebras are $V_{\mathrm{UV}} = (\mathrm{Sb} \otimes \mathrm{SF})^{\mathbb{Z}_2}$ and $V_{\mathrm{IR}} = \mathrm{SF}^+$, and both endpoints have finite nilpotency index with
$$n_{\mathrm{UV}} = 3 < 5 = n_{\mathrm{IR}}.$$
The same $3 \to 5$ increase holds for any $m \ge 1$ sign-odd neutral hypermultiplets, and taking $k$ decoupled copies yields $n_{\mathrm{UV}} = 2k + 1 \to n_{\mathrm{IR}} = 4k + 1$, ruling out any universal additive bound on the increase.

## Exact Rational Verification

`check_13561.py` (pure Python standard library, verified identically on Python 3.9 and 3.15; output in `check_output.txt`) computes the exact $C_2$-subspace ranks in the neutral charge sector and verifies stress-tensor power membership via both Wick contraction and Virasoro commutators (`weight 4: rank 16/20, zero False`; `weight 6: rank 79/81, zero True`; `IR weight 8: rank 11/12, zero False`; `IR weight 10: rank 23/23, zero True`, plus the $m=2$ multi-hypermultiplet extension).

```bash
python3 check_13561.py
```

## Repository Contents

- `PROOF.md`: Complete self-contained analytic proof.
- `paper.tex`, `paper.pdf`, `paper/main.pdf`: Typeset manuscript.
- `check_13561.py`, `check_output.txt`: Exact rational OPE / $C_2$-span verification script and output.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl`: AI-assisted derivation and verification record.
- `CITATION.cff`, `SHA256SUMS`: Citation metadata and file integrity checksums.

## Attribution

- **Contributors**: Bo Chen | University of Hong Kong | | bochencs | solver
- **AI models and settings**: GPT-6 series
