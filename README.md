# The first interaction term in the magnetization of the three-dimensional quantum Heisenberg ferromagnet

**Status:** complete proof with a verification record. Not peer reviewed. The main route uses results from unrefereed OpenAI preprints; Appendix A gives a second route for those inputs (see below).

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　 **105.5 · 6-low**　 ·　 Outside the two-point boundary band

Consider the nearest-neighbour quantum Heisenberg ferromagnet on the simple cubic lattice,
$H_\Lambda=\sum_{\{x,y\},\,|x-y|_1=1}(S^2-\mathbf S_x\cdot\mathbf S_y)$, with each undirected bond counted once and fixed spin $S\in\{\tfrac12,1,\tfrac32,\dots\}$. Let $m_S(T)$ be the spontaneous magnetization: take the thermodynamic limit of the pressure first, then its right derivative at zero field, and let $T\downarrow0$ last. Let $\epsilon_p=2S\sum_{i=1}^3(1-\cos p_i)$ be the exact lattice one-magnon dispersion and $\rho_{\mathrm{free},S}(T)=\int_{[-\pi,\pi)^3}(e^{\epsilon_p/T}-1)^{-1}\,\frac{dp}{(2\pi)^3}$ the full ideal-magnon density. The paper proves

$$
\lim_{T\downarrow0}\frac{S-m_S(T)-\rho_{\mathrm{free},S}(T)}{T^4}
=\frac{3\,\zeta(3/2)\,\zeta(5/2)}{512\,\pi^3S^5}
\left(1+\frac{\alpha}{3S}+\frac{4\Gamma}{3(2S-\Gamma)}\right),
$$

where, with $g(z)=\int\frac{\cos(p\cdot z)}{2\sum_i(1-\cos p_i)}\frac{dp}{(2\pi)^3}$ the lattice Green function, $\alpha=6g(0)-1=0.5163860592\ldots$ and $\Gamma=6[g(e_1)-g(e_1+e_2)]=0.1852374570\ldots$. For $S=\tfrac12$ the bracket is $1.6473926582\ldots$

This is the first spin-wave interaction term predicted by F. J. Dyson ([Phys. Rev. 102, 1230 (1956)](https://doi.org/10.1103/PhysRev.102.1230)). The coefficient equals the one obtained by solving Dyson's two-magnon scattering equation with the lattice integrals kept exact. The value 1.68 printed by Dyson for $S=\tfrac12$ corresponds to the rounded inputs $\alpha\approx0.52$, $\Gamma\approx1/5$.

**Previously known:**
- *Prediction.* Dyson (1956) derived the $T^4$ term, the first place where magnon interactions enter the magnetization. Later effective-field-theory work (e.g. Hofmann, [arXiv:1510.08930](https://arxiv.org/abs/1510.08930)) recomputes it, but not as a theorem.
- *Rigorous results.* OpenAI's preprints prove spontaneous magnetization ([P](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Spontaneous-magnetization-in-the-quantum-Heisenberg-ferromagnet-September-24-2026), 24 September 2026), Bloch's $T^{3/2}$ law, and agreement with the full ideal-magnon density up to $o(T^{5/2})$ ([O](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-first-lattice-correction-to-Blochs-law-October-5-2026), 5 October 2026). D. Goel ([Zenodo 10.5281/zenodo.25316905](https://doi.org/10.5281/zenodo.25316905), 17 December 2026) proves the two-term free-energy expansion and the $T^{5/2}$ magnetization law for $d\ge3$ and lists the $T^4$ magnetization term as open. Correggi, Giuliani and Seiringer proved the leading free-energy asymptotics ([arXiv:1207.4050](https://arxiv.org/abs/1207.4050)).

This paper proves the $T^4$ term with remainder $o(T^4)$ for every fixed spin.

[Zenodo (DOI 10.5281/zenodo.25665908)](https://doi.org/10.5281/zenodo.25665908) · [Paper (PDF)](paper/heisenberg-dyson-t4.pdf) · [Manuscript (Markdown)](manuscript/heisenberg-dyson-t4.md) · [Chinese original](manuscript/zh/heisenberg-dyson-t4.md) · [Verification record](verification/README.md)

The paper is in English. Version 1.1 (27 December 2026) translates version 1.0, which was in Chinese. The mathematics is unchanged, and the Chinese original is kept in [`manuscript/zh/`](manuscript/zh/).

## Dependence on the OpenAI preprints

The main text uses the following results as inputs and does not re-prove them. Section 1.2 of the paper lists the exact statements.

| Preprint | Date | What is used |
| --- | --- | --- |
| [P] *Spontaneous magnetization in the quantum Heisenberg ferromagnet* | 24 September 2026 | Proposition 3.1, Lemma 4.4 (pinned-cycle bound); Theorem 7.5, Proposition 5.4 (regularity of the obstacle configuration); Propositions 5.6, 6.2 (local Nash inequality and unit flows) |
| [O] *The first lattice correction to Bloch's law* | 5 October 2026 | Propositions 4.1(1), 4.2 (far-cluster tail and multi-point estimates), and its energy argument, which §1.3 extends to every fixed order |

Neither preprint is peer reviewed. Appendix A proves the pinning inputs from P (Proposition 3.1, Lemma 4.4, Theorem 7.5, Proposition 5.4) directly, and §2.4a proves the Nash and unit-flow inputs, so the second route does not use P's theorems. The two routes are independent. The final review found both of them sound within its coverage.

## What has and has not been checked

- **Review.** Claude (Anthropic, Opus 5.5) reviewed the whole manuscript, including Appendix A, section by section. Verdict: *minor revision, then accept*; no gap that changes the conclusion. Claude wrote no part of the manuscript. GPT ran a separate final review and reached the same conclusion.
- **Revision.** The eleven groups of minor revisions were made and checked; the theorem and the constant did not change.
- **Constants.** $\alpha$, $\Gamma$ and the bracket were recomputed three independent ways (Bessel integrals, the Watson integral, and a direct solution of the relative repulsive walk in §6.5), agreeing to all printed digits. `manuscript/dyson_bounds.py` gives rigorous rational intervals.
- **Not checked line by line:** the passage of real-time local approximations and strip bounds to the limit state in §1.1; the parameter choices in §5.2 (checked at the level of powers); the contraction count (8a). The external preprints were checked for version, statement and hypotheses, not re-proved.
- **Prior art.** Independent searches before release found no earlier rigorous proof or public claim. See [verification/README.md](verification/README.md).

## Outline

1. **Limits and moments (§1).** Pinning and the thermodynamic limit; the zero-field state with deficit $S-m_S(T)$; same-time sparseness at every fixed order.
2. **Static infrared bound (§2).** A two-insertion bound controls the spectral mass near zero momentum, including a possible atom at the origin.
3. **Equations of motion and propagation (§§3–4).** The repulsive kernel, hierarchical truncation and short-time propagation of creation and annihilation operators.
4. **Currents and KMS (§5).** One KMS integration by parts controls the spin-current remainder.
5. **Low momentum (§6).** The one-body spectrum splits into a Bose term, a first-order energy correction and a positive remainder; on the annulus only the vacuum two-magnon contraction survives, which brings in the return time $G$ of the relative repulsive walk.
6. **Two-body contact (§7) and high momentum (§8).** The contact correlation to second order, and the cancellation of the $T^3$-order terms between high momentum, the magnetization count and the zeroth-order commutator.
7. **The constant (§9).** $1+2G$ equals the bracket above; comparison with Dyson's papers and rigorous numerical intervals.

## Difficulty in our project

**[v2 · S18](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读) · 2026-12-30**　**105.5 · 6-low** · Claude 105.9 · GPT 105.0. Outside the two-point boundary band.

The rating estimates the difficulty of the full original problem before a solution. It does not certify the proof or establish priority. Scores on the two scales are not directly comparable.

### Original rating and scale (v1, historical)

In our project this problem is rated **104.7/120, layer 6-low**, the screening score from two vendors (GPT 105; Gemini 105 and 104). After the final review Claude rated it independently at 109 ± 3 (6-medium); weighting the three vendors equally gives about 106.2, still 6-low. The score rates the problem itself, Dyson's 1956 $T^4$ term, as it stood before it was solved; it is not lowered because recent OpenAI preprints supply inputs.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |

## Contributors

| | Contribution |
|---|---|
| **Shuo Zhang** (author, [ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)) | Selected the problem, designed the research process and its acceptance standards, and made the strategic decisions |
| **GPT** (OpenAI; GPT-6.3 Astra) | Found the route and wrote the proof, the paper and the revisions; independent final review; prior-art search |
| **Claude** (Anthropic; Opus 5.5) | Independent final review; prior-art search; English translation; release |
| **Gemini** (Google) | Problem screening |

## How to cite

Shuo Zhang, *The first interaction term in the magnetization of the three-dimensional quantum Heisenberg ferromagnet*, preprint, version 1.1, Zenodo, 2026. [doi:10.5281/zenodo.25665908](https://doi.org/10.5281/zenodo.25665908) (all versions: [doi:10.5281/zenodo.25503020](https://doi.org/10.5281/zenodo.25503020)).

## Building the PDF

`paper/build.py` typesets `manuscript/heisenberg-dyson-t4.md` with pandoc and XeLaTeX.

    cd paper
    python build.py

`manuscript/constants_check.py` (exact finite-matrix checks) and `manuscript/dyson_bounds.py` (rational intervals for the constants) are review aids; they do not verify the asymptotic analysis.
