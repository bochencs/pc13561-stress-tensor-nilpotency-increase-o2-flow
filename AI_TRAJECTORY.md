# AI Collaboration and Verification Trajectory (PC-13561)

- **Author**: Bo Chen (University of Hong Kong, GitHub: `bochencs`)
- **AI models and settings**: GPT-6 series
- **Problem**: Physics Commons PC-13561 (`PC-013561`) — RG monotonicity of the stress-tensor nilpotency index of 4d $\mathcal{N}=2$ SCFTs
- **Trace file**: `trace/session_trace.jsonl` (91 events, UTC span `2026-12-26T03:55:05.128Z` to `2026-12-26T04:11:07.319Z`)

## Summary of Workflow

1. Identified the 4d $\mathcal{N}=2$ hypermultiplet mass flow from $\mathcal{N}=4\ O(2)$ to pure $\mathcal{N}=2\ O(2)$ (Argyres–Martone `arXiv:1611.08602`), where both endpoints have finite nilpotency indices in their $C_2$-quotient Poisson algebras $R_{\mathrm{UV}}$ and $R_{\mathrm{IR}}$, with $V_{\mathrm{UV}} = (\mathrm{Sb} \otimes \mathrm{SF})^{\mathbb{Z}_2}$ and $V_{\mathrm{IR}} = \mathrm{SF}^+$.
2. Computed the weight-4 and weight-6 OPE derivative relations in $R_{\mathrm{UV}}$ analytically using divided derivatives and symplectic rotation averaging, proving $t_{\mathrm{UV}}^3 = 0$ and constructing an explicit $C_2$-vanishing linear functional $\ell$ with $\ell(t_{\mathrm{UV}}^2) = -4 \ne 0$, establishing $n_{\mathrm{UV}} = 3$.
3. Independently verified $n_{\mathrm{IR}} = 5$ for $\mathrm{SF}^+$ (matching Adamović–Čeperić `arXiv:2005.13842` Prop. 5.4 and Deb–Meneghelli–Rastelli `arXiv:2503.05975` (2.31)) via an explicit weight-8 functional $\ell_8$ with $\ell_8(F_6) = 1$ and weight-10 vanishing $F_8 = 0$.
4. Extended the counterexample to arbitrary $m \ge 1$ sign-odd neutral hypermultiplets (still $n_{\mathrm{UV}} = 3 \to n_{\mathrm{IR}} = 5$) and $k$ decoupled copies yielding unbounded jump $2k + 1 \to 4k + 1$.
5. Independently verified the exact $C_2$-subspace ranks and stress-tensor power membership in exact rational arithmetic via `check_13561.py`.
