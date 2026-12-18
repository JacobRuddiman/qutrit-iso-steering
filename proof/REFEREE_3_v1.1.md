# Referee report: "Exact POVM Steering Bound for Two-Qutrit Isotropic States" (v1.1)

Read cold from `paper_v11.tex`, `appendices.tex`, `refs.bib` and the cited literature only. Cut short by a hard deadline (about 45 min of work instead of 2.5 h); what was not done is listed at the end.

## Verdict

**Minor revision.** I found no error in any step the main theorem depends on. The errors are in explanatory text, in the comparison with Zhang-Chen, and in attribution.

**Probability that the main theorem (Corollary 1) is correct: about 93%.** The residual is for a subtle measure-theoretic slip I missed in Appendix E or A in a fast read, not for any identified gap.

## What I verified

Re-derived by hand, line by line:
- **Lemma 1, mixing, low-eta model (A3):** correct. The Haar moment, non-negativity for -1/8 <= eta < 0, and normalisation all check.
- **Prop. A.1 (finite closure) and Prop. A.2 (general outcome spaces, Steps 1-6):** correct as written.
- **Lemma B.1 (i)-(vi) and the properties of D:** correct.
- **Appendix C:** every entry of the symmetry list, Lemma C.1, the three sums in Prop. C.2, the finite-h correction and E[X | X <= h] = 1 - tau_h are correct.
- **Lemma D.1:** correct. T(I) = (5/4 - tau/4) I, the traceless block is invariant and >= 5/4, and T is self-adjoint, so T >= 1.
- **Prop. D.2:** correct. Delta_a = 11/96 I - 1/2 P_a + 15/32 F_a, tr Delta_a = 0, ||Delta_a||_HS <= 0.855 < 1, and 1 - tau_h <= h/2 (in fact for all h > 0; the case split at h = 2 is unnecessary).
- **Appendix E:** the integrated rate (E1), non-explosion, the change of variables, the flow integration by parts, the adjoint identity, (E2), the one-step identity, the first-jump decomposition, Theorem E.8, Cor. E.9 and Prop. E.10 (telescoping and all finiteness claims) are correct.
- **Corollary 1** follows from these pieces.

Numerical checks (scripts in `scripts/`, logs in `logs/`):

| Check | Script | Result |
|---|---|---|
| Pair identities, D, S_a, T_h >= 1, exact error formula, norm bound | `check_algebra.py` | Pass to 1e-15 on ONB, tetrahedral, random tight frames (n = 4, 5, 7, 12, 30, unequal weights), a frame with a repeated vector, a near-parallel pair. Min eigenvalue of T is exactly 1 at tau = 1. |
| Lemma C.1 symbolically in c, alpha, nu0, nu1; all rational coefficients | `check_plane_sympy.py` | Exact. |
| Independent C Monte Carlo of the jump process, written from the paper text | `jump_mc.c`, `analyse_mc.py`, `detail_mc.py` | 4e7 particles per configuration; ONB, tetrahedral, random n = 5 and n = 7, glued bases at h = 1.0 and 0.3; tetrahedral, random n = 5, glued at h = 0.05. Labelled moments match the finite-h formula of Theorem 2 (650 z-scores, rms 1.09, max 3.7). The same data are 12 to 240 sigma away from the h -> 0 target, so the test resolves the O(h) term. Gaussianity tests pass (moments of r up to third, E X_j, E X_j^2, histograms in a generic direction, a pair normal, a phase). Mean kicks per particle match 1/(e^h - 1). No kick from w = 0. |
| Negative controls | same | alpha = 1 keeps Gaussianity and breaks the moments (67 sigma). Rate 1/h breaks Gaussianity (500 sigma). |
| Appendix F side-claim (frame-vector kicks, tetrahedral) | `check_appF_variant.py` | 0.41229 +- 0.00004 against the paper's 0.41228. Confirmed. |
| Does the P_a coefficient fix kappa? | `check_kappa_family.py` | No. See error 1. |
| Discretised LP for the Haar-parent threshold, independent of the construction | `lp_haar_parent.py` | Incomplete. See below. |

Two caveats on the Monte Carlo:
- The pooled chi-square assuming independent entries gives p = 0.001. Entries within a label are correlated, and the runs across frames share random streams, so that p-value is not valid as stated.
- The two worst configurations (ONB h = 0.3, a 3.6 sigma entry driven by a low label-1 count; tetrahedral h = 1.0) were rerun with fresh seeds at 8e7 and 1.6e8 particles and the deviations did not persist. The label count is set at birth by my sampler, so it could not have been evidence against the paper in any case.

LP check, partial: at 1350 and 5400 Haar points the maximal eta was ONB 0.404 / 0.403 (exact value 5/12, so discretisation noise is about 0.015), tetrahedral 0.482 / 0.482, e3 + trine 0.412 / 0.410, random n = 5 0.434 / 0.435. No frame falls below the ONB calibration. This is weakly supportive only. The run was stopped at the deadline, the rerun never executed, and `logs/lp_haar_parent.log` holds only the raw output of the first run (three frames complete, a fourth with two of three sizes), including a 21600-point pass that gave ONB 0.419 and solver failures on the next two frames.

## Errors

1. **Minor (wrong explanation; proof unaffected). Sec. V, paragraph "The constants are fixed by two requirements", and Remark 3.** The text says the P_a coefficient of (9) fixes kappa = 3/4. It does not. For every kappa, with nu0 = 1 - kappa, nu1 = kappa/2 and affine Psi, the identity and F_a coefficients give Psi0 = 1 and Psi1 = 11 kappa / (3 (kappa + 2)), and the P_a coefficient is then satisfied automatically by the trace identity. Appendix C itself says the P_a coefficient "agrees automatically", which contradicts Sec. V. What fixes kappa is that the label probability must be valid for all overlaps: |alpha(c)| = |1 - Psi1 c| / sqrt(1 - c) <= 1 as c -> 1 forces Psi1 = 1, hence kappa = 3/4. Fix:
   `For every $\kappa\in(0,1]$ the requirement~\eqref{eq:require} is met by the bias $\alpha(c)=(1-\Psi_1c)/\sqrt{1-c}$ with $\Psi_1=11\kappa/(3\kappa+6)$; the $P_a$ coefficient then holds automatically, by the trace identity. This is a valid label probability for all overlaps $c\in[0,1)$ only if $\Psi_1=1$, which gives $\kappa=3/4$, $\nu_0=1/4$, $\nu_1=3/8$ and $\alpha_{jk}=\sqrt{1-c_{jk}}$.`
   Side remark worth adding: on frames with bounded overlap (an ONB in particular) a range of kappa works.

2. **Serious (misstatement of prior work). Sec. VIII: "the D-type term in their bookkeeping has a positive coefficient".** Zhang-Chen (arXiv:2612.03902) has no such term. Their direction j is chosen with probability p_j independently of z and of the label; each update adds h P_j and the average is h I/d. In this paper's notation their chi is 0 and xi is 0, not chi > 0. Delete the sentence or replace it with:
   `In their construction the direction is chosen with the state-independent probability $p_j$, so each update adds $h\,\id/d$ on average and no pinching term appears ($\chi=0$, $\xi=0$ in the notation of Section~\ref{sec:require}).`

3. **Serious (inaccurate). Sec. VIII: "Their kick acts along a single direction, with a strength tied to one coordinate".** Their step is fixed at sqrt(h) and their rate is constant; only the phase of the step depends on the coordinate. Sec. VIII also omits three real differences: Zhang-Chen has no flow between updates, uses discrete geometric stopping (stop with probability 1 - e^{-h}) rather than an exponential clock, and has state-independent rates. Its birth is gamma conditioned on X_a < h for the label a itself. Rewrite the paragraph with these.

4. **Serious (attribution). Sec. V, Eq. (12), Fig. 1(b), Step 3 of Sec. VII.** The tangential kick z -> z +- i sqrt(h) (component / |component|), which raises one squared coordinate by exactly h, and the fact that X + h has the law of X conditioned on X >= h (the factor e^h, tau_h = h/(e^h - 1)), are Zhang-Chen's Eq. (6)-(8). The paper introduces them without credit and only says later that "both" constructions use jumps. Add at Eq. (12): `The kick map is that of Zhang and Chen~\cite{ZhangChen26}, applied to the pair normal instead of a frame vector.` State in Sec. VIII what is new here: pair normals, state-dependent rates, the flow, the label rule, the adjoint and first-jump proof of Gaussianity.

5. **Minor. Sec. VIII: "by tightness and weak compactness"; "Both are jump constructions".** Zhang-Chen say a weakly convergent subsequence exists because the marginals are fixed, plus a tail bound on |z|^2. They do not use the words tightness, jump or kick. Reword to "by a weakly convergent subsequence and a uniform-integrability bound".

6. **Minor. Code and data statement.** The public GitHub repository, as fetched today, has `code/`, `paper/`, `proof/` and a README naming release v1.0.1. It has no `verify_appendices.py`, no `verify_appendices.log` and no v1.1 paper. Appendix G and the Code section say they are there. Push them before submission or change the sentence. I could not read the Zenodo DOI (fetch service rate limit, two attempts).

7. **Minor. Intro: "some three-outcome POVMs detect steering that no two-outcome measurement detects [NG20]".** Nguyen-Gühne show this for three-outcome measurements, which in d = 3 include projective ones (R_2 = 1 - 1/sqrt(3) = 0.4226 > 5/12 for the isotropic state). Write "three-outcome measurements".

8. **Minor. Sec. II: "It is a state for -1/8 <= eta <= 1, because its eigenvalue on Phi+ is ..."** The upper end comes from the other eigenvalue, (1 - eta)/9. Give both.

9. **Minor. Definition 1 and the phrase "a POVM does not steer".** A single measurement never steers; steering is a property of a set of measurements with one ensemble. The mathematics is right because the ensemble is fixed, but the definition should be named for what it is ("admits a response over the Haar ensemble"), and Corollary 1 should say: `the Haar ensemble with these responses is an LHS model for the set of all POVMs`.

10. **Typo-level.**
    - Appendix G uses "E_1, E_2" for what the paper calls X_+, X_-.
    - The appendices say "jump" and "fires"; the main text and Table 1 say "kick".
    - Fig. 2 is cited in the Introduction before Fig. 1 and appears in Sec. VI.
    - Lemma E.3 uses gamma for both the measure and its density.
    - Example 1 uses b as an outcome index although b is the coefficient in (7) and Sec. II reserves a, j, k, l for indices.
    - In Prop. D.2 the case split "for h < 2 ... for h >= 2" is not needed.

## Overclaims and replacement wording

- **Abstract and Sec. I: "this settles the POVM steering thresholds of both families".** The Werner half rests on a two-week-old unrefereed preprint, and this proof is, by its own disclosure, not human-reviewed. Replace with: "Together with the recent preprint of Zhang and Chen on Werner states, this would determine the POVM steering thresholds of both families of two-qutrit states."
- **Sec. IV: "produce the same second-moment map and an exactly Gaussian output".** The Gaussianity of the frame-vector variant is only asserted ("the argument of Appendix E then applies"). Write "and, by the same argument (not written out here), an exactly Gaussian output". I confirm the number 0.4123 numerically, so "not independently checked" can go, but say what "gives eta =" means: the coefficient of P_a in M_a, which is of isotropic form on this frame by symmetry.
- **Sec. IV: "On other frames the coefficient of F_a in the births fixes chi".** True only where F_a is linearly independent of the identity and P_a (on the tetrahedral frame F_a = 2/9 P_a + I/27). Say "on a generic frame".
- **Sec. IV: "Appendix F gives an example of the latter".** Ambiguous. Write "Appendix F gives a single-direction variant that falls short on one frame."
- **Remark 1** is correctly hedged, and Lemma F.1 is correct as stated.
- **Disclosure.** Honest on the main points. Two fixes: say whether "the reader" thanked in the Acknowledgements was a person or an AI review (the repository README says the checks were by AI referee agents); and "attributed to weak seeding" in Appendix G is a guess, so say "not reproduced with fresh seeds".
- **Fig. 2** marks an unreviewed GitHub manuscript as an "earlier bound". The caption hedges; keep the hedge, or drop the mark.

## Readability

An expert can follow the strategy from the main text. Remaining hard spots, with fixes:

1. **Sec. VII Step 3.** G and K are used but "defined by formulas in Appendix E". Display both in the main text: G psi(z) = integral of e^{-s - Upsilon_s(z)} psi(z_s) ds, and K = sum over pairs of Gamma_jk J_jk G.
2. **Sec. IV comes before the construction** and leans on forward references ("births start near the plane of a pair", the 15/32). Either move it after Sec. V or cut it to the single equation (9) with a sentence.
3. **nu0, nu1 against v_jk and v-bar.** nu and v are nearly the same glyph. Rename the kick strength (for example s_jk).
4. **zeta (stopping time), varsigma (Haar measure), xi, Xi.** Too close. Use mu_Haar or omega for the Haar measure.
5. **Three thetas** (theta phase, vartheta measure, Theta in Appendix F) and several meanings of n (number of outcomes, kick index, Bloch vector n_j, n_0). m is both a Bloch vector and a sequence index in Prop. A.2. X_j is both a function of a vector and of a matrix. The claim "each symbol has one meaning" in Sec. II is not true as written; soften it or rename.
6. **Step 1:** "each label receives mass 1/2 from each pair" should read "half of the pair's weight pi_jk".
7. **The conjugate frame** is mentioned after Lemma 1 but not in the proof of Corollary 1. Add "applied to the conjugate frame".
8. **Headline range.** -1/8 <= eta < 0 is covered by a two-line explicit model and the state is separable for eta <= 1/4. Say so in one sentence so the reader knows the content is eta in (1/4, 5/12].

## References

Checked against the sources:
- WJD thresholds, the Almeida et al. value 8/27, 8275/23328 = 0.3547, Quintino15 (footnote in Sec. II.A, Werner states), the Uola review (Sec. III.B.3), the N21 page, Bavaresco17 (numerical evidence, finite sets), ZC24 and Renner24: correct.
- Zhang26 (arXiv:2607.27757): the description is accurate, but that paper is phrased for depolarising channels and joint measurability, not isotropic states. Say so.
- Zhang-Chen: the title, the 1 - 1/d result, the group averages I + tau_h (I/d - P_a), the binning and compactness for continuous outcomes, and the shared letter eta are correct. The errors are items 2 to 5 above.

Missing:
- **The paper does not state its own corollary for Zhang26.** By Zhang's Corollary 2 (an equivalence for the Haar parent), this result proves his open geometric inequality (35) at d = 3. By the steering and joint-measurability correspondence [UBGP15] it also shows that all qutrit POVMs under depolarising noise at 5/12 are jointly measurable with the Haar parent. Both deserve a sentence, and the first is an independent check a reader can run.
- Nguyen-Gühne's all-POVM Werner bound (43/108 at d = 3) as the previous best on the Werner side.
- Jia et al., arXiv:2512.21848 (numerical conjecture, listed on the N21 page).
- Optional: Cavalcanti-Skrzypczyk review; Designolle et al. on incompatibility robustness.

## Not done, and tool problems

- No page-by-page inspection of the PDF layout; I worked from the sources and a text extraction.
- No exact rational-arithmetic run on a frame with rational projectors (floats to 1e-15 only, plus symbolic for the plane lemma).
- The LP check is incomplete (above).
- Zhang-Chen and Zhang26 were read through a fetch tool that answers questions about the page, not by reading the PDFs directly. Direct download from arxiv.org was blocked by the session's network settings (HTTP 403). Every statement above about those papers rests on those answers.
- The Zenodo record could not be read (fetch-service rate limit, twice).
- I did not check the Wang manuscript, the Kiukas et al. definition of weak kernels, or the textbook citations.
