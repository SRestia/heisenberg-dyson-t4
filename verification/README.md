# Verification record

- **Authorship.** GPT (OpenAI) wrote the manuscript. Claude (Anthropic, Opus 5.5) wrote no part of it and reviewed it.
- **Standard.** Both final reviews used the ordinary standard for a research paper. Routine omitted derivations and normal citations were accepted. Details a peer can fill in directly count as minor revisions. Only gaps that affect the conclusion count as blocking. The external preprints were checked for version, statement and hypotheses, not re-proved.

## Reviews

| Review | Object | Verdict |
| --- | --- | --- |
| Claude final review | Whole manuscript, including Appendix A | **Minor revision, then accept.** Covers the whole problem. No blocking gap and no counterexample. Eleven groups of minor revisions. |
| GPT final review (separate) | Same version | **Accept.** Covers the whole problem. |
| Revision check (Claude) | Revised manuscript | All eleven groups addressed; the theorem and the constant unchanged. |

## Coverage of the Claude review

Every section was reviewed in full by a separate sub-reviewer, and each report was checked against the manuscript.

| Part | Verdict | Checked by hand |
| --- | --- | --- |
| §1 limits, pinning, fixed-order moments | Minor revision | Use of P: non-sparse test sets enter only as pins, never as test sets. The chain from the pinned-cycle bound to $\mathbb P_D(T_0\subset B_D)\le C_m\lambda^{3m}$, including the Nash step $\beta^{-3/4}$ and the flow duality $\beta^{-1/4}$. |
| §2 static infrared bound (2) | Minor revision | Cofactor identity (IR4), checked by exact enumeration in a toy model. Energy closure has no circularity. (19) needs a leading-coefficient error $o(\lambda^{2.9})$; (2) gives $C\lambda^3$ with no $\lambda^{-C\delta}$ loss. |
| §3 equations of motion | Minor revision | Repulsion algebra (3) checked numerically for two sites and $l=1,2,3$ ([script](scripts/repulsion_algebra_eq3.py)). All downstream times lie in $[0,Ct_*]$. |
| §4 normal order and short-time propagation | Minor revision | (9)–(12) re-derived, including the $\lambda^{-C\delta}$ losses and the window $s\le s_0$ of (12). |
| §5 currents and KMS | Minor revision | KMS integration by parts (17) re-derived in GNS form, with no boundary term. The only cancellation in §5.5 is a signed zero sum, used before absolute values are taken. |
| §6 low momentum | Minor revision | Decomposition of $\mu$ and positivity of the remainder (18). Power counting in the very soft region and on the annulus. The stay time $G$ solved directly agrees with (28) to $4\times10^{-11}$ for $l=1,\dots,4$ ([script](scripts/stay_time_G.py)). |
| §7 two-body contact | Minor revision | The single-defect factor is odd in each momentum, so the cancellation is genuine. Errors between the repulsive and independent walks have powers above 8. |
| §8 high momentum and assembly | Minor revision | The $\lambda^6$ terms cancel exactly. The parity cancellation is genuine. The final constant $3\zeta(3/2)\zeta(5/2)/(512\pi^3S^5)\,(1+2G)$ was re-derived independently. |
| §9 constants and Dyson | Minor revision | $\alpha,\Gamma$ and the bracket recomputed three ways ([script](scripts/constants_g.py)). Rational intervals reproduced. §9.3 rederives the coefficient from Dyson's scattering equation. |
| Appendix A (second route) | Minor revision | Reproves P's pinning inputs without circularity; constants do not grow with the order. Together with §2.4a, the route does not use P. |

**Checked only for structure:** the passage of real-time approximations and strip bounds to the limit state in §1.1; the parameter choices in §5.2 (checked at the level of powers); the contraction count (8a).

**Dyson's original.** The scans of Dyson I and II could not be opened during the review. The comparison with Dyson's printed table values (1.68, and 10 and 0.52 for the simple cubic lattice) therefore rests on the manuscript's transcription. The agreement with the exactly solved scattering equation was checked directly.

## Prior art

Two independent searches before release (GPT, Claude), covering arXiv, the openai/math repository, Zenodo, hexagonmath, GitHub repositories, issues and code, and the web, found no earlier rigorous proof or public claim of the $T^4$ term. The closest items:

- OpenAI, *The first lattice correction to Bloch's law* (5 October 2026): agreement with the full ideal-magnon density only up to $o(T^{5/2})$.
- D. Goel, *Dyson's (1956) Free-Energy Correction Holds for Quantum Heisenberg Ferromagnets*, v201 ([Zenodo 10.5281/zenodo.25316905](https://doi.org/10.5281/zenodo.25316905); [repository at commit bedebae](https://github.com/david44hello/paper_heisenberg-ferromagnet-dyson/tree/bedebae725395285726062b62a9cbb62836b319c), 17 December 2026): free energy to $T^{7/2}$ and magnetization to $T^{5/2}$ for $d\ge3$. It states that the $T^4$ magnetization term remains open (Open Question 11.1).

The coefficient itself is Dyson's 1956 prediction. What is new here is a proof.

## Files

| File | Contents |
| --- | --- |
| [Claude-独立终审结论.md](Claude-独立终审结论.md) | Claude's final review report (Chinese) |
| [Claude-核实记录.md](Claude-核实记录.md) | Verification log of the sub-reports (Chinese) |
| [Claude-独立查新.md](Claude-独立查新.md) | Claude's prior-art search (Chinese) |
| [scripts/](scripts/) | The three numerical checks cited above |

The sub-reports themselves are kept in the project workspace and are not published.
