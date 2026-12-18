# Reproduction journal: "Exact POVM Steering Bound for Two-Qutrit Isotropic States" (v1.1)

Reader persona: steering researcher, not a Markov-process specialist. Sources used: paper_v11.tex and appendices.tex only (no cited literature was fetched, no other files opened). The session was cut short by a hard deadline: wall-clock about 15 minutes (13:40 to 13:55 UTC), not the planned 2.5 hours. What was and was not done is stated at each step.

## Log

### 13:40 Step 1. Main text read, before the appendices

My understanding, written before opening appendices.tex.

- Problem: show rho_eta (d=3 isotropic) has an LHS model for all POVMs up to 5/12, the PVM threshold, with the Haar ensemble.
- Strategy: (1) Lemma 1 turns it into finding (A,Z), Z exactly complex Gaussian, with E[ZZ^dag 1{A=a}] = p_a(7/12 id + 5/4 conj P_a). (2) A killed jump process gives Z ~ gamma exactly at every h, with labelled second moments obeying a closed linear equation. (3) h -> 0 plus compactness gives the exact moments.
- Gaussian reduction: the radial part of gamma is independent of the direction, so weighting by |Z|^2/3 turns a Gaussian statement into a Haar one. Clear.
- Label drawn at birth: the label then rides along as a passive tag, so the labelled law obeys the same linear equation as the unlabelled one with the labelled birth law as source. Clear after Sec. IV.
- Pair normals: (1-c)P_perp is affine in P_j and in P_k (eq. 12), so pair sums collapse under the tight-frame condition and only D appears. Also in d=3 the normal is a single complex coordinate, independent of the in-plane part under gamma, which the kick change of variables needs. Clear.
- Strength 1/4 + 3/8(X_j+X_k): depends only on the in-plane part (so it passes through the kick change of variables), gives chi<0 and xi>0, and nu0 = 1-kappa, nu1 = kappa/2 cancel the interior source in eq. (22). I could derive (22) myself from the two ingredients given.
- Bias sqrt(1-c): only stated as "makes the F_a coefficient 15/32". Not understood from the main text; I had to compute it (see step 2c).
- Flow: supplies the -kappa(1 - r/3) term that cancels the kick source. Understood from (22).
- h and e^h-1: kick raises X_perp by exactly h; the shifted Exp(1) has density e^h on {X>h}; rate 1/(e^h-1) makes e^h/(e^h-1) - 1/(e^h-1) = 1, leaving only the slab source {X_perp <= h} with weight 1/(1-e^-h). I checked that with rate 1/h an interior source ((e^h-1)/h - 1) * sum(pi v) is left. Clear.
- Limit: finite-h moments are off by O(h); compactness of label kernels gives exact moments.

Points where the main text did not let me understand why (marked before reading the appendices):

1. Sec. IV, the sentence "Killing at unit rate gives E[f(Z)1] - E[(Af)(Z)1] = E[f(z0)1]": no reason given. I reconstructed it (Dynkin plus E int_0^zeta g(z_t)dt = E g(z_zeta) for zeta ~ Exp(1)), but a steering reader will stall here.
2. Sec. IV, "their F_a coefficient is +15/32 p_a, so they require chi = -3/8": reads as if births are given and chi follows. But the births use the density v, which contains nu1 = -chi. It is a self-consistency condition, not a one-way implication.
3. Sec. V, "flow -kappa z/6": the 6 is never explained (real dimension of C^3; divergence of the flow field is -kappa).
4. Sec. V after the process, "The P_a coefficient of (10) then fixes kappa = 3/4 ... the id and F_a coefficients then fix alpha": I could not see how one coefficient fixes kappa before alpha is known. See step 2c: I believe this sentence is wrong as ordered.
5. Sec. V birth step: "draw y with density v_jk(y) relative to the Gaussian" gives no sampling recipe. Needed for anyone who wants to simulate.
6. Sec. V(i) "the rates are tuned so that this law is gamma": at that point of the text nothing supports it; it only becomes clear at eq. (22), two sections later.

### 13:41 Step 2. Derivations (own working first, then the paper)

a. Lemma 1 (Gaussian reduction). Derived unaided; the paper's three-step proof is complete. Checked (1-5/12)/3 = 7/36 and that the conjugate frame is the right one.

b. Orthonormal basis example. Derived unaided (max of three Exp(1) has mean 11/6; trace argument gives 7/36). Paper is enough.

c. Birth moments (App. C). Derived unaided from the hints in Sec. VII Step 1, with Bloch-sphere working: under the plane Gaussian r_y ~ Gamma(2), Bloch direction m uniform and independent. I got
   E[v yy^dag] = (nu0+2nu1)Q + nu1(P_j+P_k),  E[v yy^dag sgn] = (nu0+3nu1)(P_j-P_k)/(2 sqrt(1-c)),
   hence S_{j|jk} = 1/2 Q + 17/32 P_j - 5/32 P_k for alpha = sqrt(1-c), and after the sum over k: S_a = p_a(11/32 id + 25/16 P_a + 15/32 F_a), S_a^h = S_a + 1/2 p_a(1-tau_h)(id-P_a). Matches eq. (17) and Lemma C.1/Prop. C.2 (their form agrees with mine after P_j+P_k-Q regrouping). Paper's proof was easy to follow afterwards.

   Finding (script s1_family.py, sympy): with general kappa (nu0 = 1-kappa, nu1 = kappa/2, b = kappa/3) and Psi(c) = alpha sqrt(1-c) = Psi0 - Psi1 c, the three coefficient equations have rank 2. The solution is Psi0 = 1, Psi1 = 11 kappa/(6+3 kappa), and the P_a equation holds identically for every kappa. So the P_a coefficient does not fix kappa. What fixes kappa = 3/4 is Psi1 = 1, which is exactly the condition that alpha = (1 - Psi1 c)/sqrt(1-c) stays in [-1,1] as c -> 1, i.e. that the label rule is a probability on every frame. The appendix (end of App. C) says the same thing as I found for the fixed kappa = 3/4 ("P_a coefficient then agrees automatically"), which contradicts the main-text sentence in point 4 above. Simulation support below (kappa = 1/2 run).

d. Pair identities (App. B). I used them in (c) before reading App. B; proofs are short and correct as far as I checked ((P_j-P_k)^2 = (1-c)Q, sum_k p_k C_jk = (id-P_j)/3). Not re-verified symbolically on frames for lack of time; the simulation exercises them indirectly.

e. Second-moment equation, invertibility, error formula (App. D). All derived unaided from the main text: (9) from the killing identity, the coefficient check 35/48 + 7/96 - 11/24 = 11/32, T_h block structure, and Delta_a = 11/96 id - 1/2 P_a + 15/32 F_a by subtracting the h -> 0 equation. My bound ||Delta_a||_HS <= 0.418 + 0.156 < 1. Paper sufficient; no stuck points.

f. Exact Gaussianity (App. E). Derived eq. (22) unaided. The passage from the adjoint identity to "law of Z = gamma" I could not have done alone; the paper's route (G, K, one-step identity gamma = birth G + gamma K, iterate, a probability measure dominated by a probability measure equals it) I could follow line by line: Lemma E.4 (differentiate G psi along the flow), Prop. E.5, Lemma E.6, Thm E.7, and the labelled extension Prop. E.9 including the finiteness of the telescoping terms. I found no gap in one careful read. I did not have time to try to break it (e.g. measurability details, the claim G psi in C), so this is "followed", not "independently verified".

g. Closure and eta range (App. A). Finite closure (Banach-Alaoglu on label kernels, zz^dag in L^1(gamma)) is short and convincing. Mixing and the explicit model for -1/8 <= eta <= 1/4 checked by hand (coefficients (1-4eta)/9 + eta/3 = (1-eta)/9). General outcome spaces (Prop. A.3): read once, steps plausible, not verified in depth.

h. Corollary: follows from the above.

### 13:43 Step 3. Simulation from the paper's description only

Scripts: frames.py (frames), sim.c (process), compare.py (prediction by solving T_h(M) = S_a^h + tau nu0 p_a id/3 numerically, plus comparison). Choices the paper left to me: sampling y as a mixture (prob 1/4 plain plane Gaussian; prob 3/8 each with |<phi_j,y>|^2 or |<phi_k,y>|^2 drawn Gamma(2)); kick times by inverting the integrated total rate along the flow (Newton); pair chosen proportional to pi_jk v_jk at the pre-kick state; normal u = conj(phi_j x phi_k) normalised. My first implementation agreed with the paper, so the description is unambiguous enough to implement.

Results (z = deviation in standard errors over all real and imaginary entries of all labelled moments):

| run | N | max z vs finite-h formula | rms z | max z vs h->0 target | E r^2 (12) | chi2 of r hist (7 dof) |
|---|---|---|---|---|---|---|
| tetrahedral, h=0.3 | 4e6 | 1.55 | 0.63 | 22.6 | 11.997 | 4.1 |
| tetrahedral, h=0.3 | 2e7 | 3.21 | 1.01 | 49.0 | 12.001 | 6.6 |
| random 5-outcome, h=0.4 | 4e6 | 2.09 | 1.04 | 28.9 | 11.991 | 11.0 |
| random 5-outcome, h=0.4 | 2e7 | 2.10 | 0.92 | 61.9 | 12.000 | 10.4 |
| random 5-outcome, h=0.05 | 3e6 | 2.55 | 1.03 | 4.4 | 12.004 | 4.8 |
| tetrahedral, kappa=1/2, Psi1=11/15, h=0.05 | 3e6 | 2.59 | 0.89 | 5.5 | 11.998 | 4.9 |
| tetrahedral, kappa=1/2, Psi1=11/15, h=0.3 | 4e6 | 1.93 | 0.86 | 26.8 | 12.002 | 7.4 |
| tetrahedral, hard rule alpha=1, h=0.3 | 4e6 | 2.57 | 1.17 | 2.9 | 11.991 | 11.3 |

Reading: label masses equal p_a within 1.2 standard errors; the output is consistent with gamma (r moments, histogram of r, E X_a^2 = 2); labelled moments follow the finite-h formula of Theorem 2 and are clearly off the h -> 0 target at h = 0.3 to 0.4, approaching it at h = 0.05. The single 3.2 sigma entry among 60 in the large tetrahedral run is the largest deviation seen; the 4e6 run with another seed shows nothing there, and I had no time for a third seed. The kappa = 1/2 runs agree with my generalised formula, which supports the finding in 2c (a different kappa works on a frame whose overlaps keep the bias in range). The hard-rule run agrees with my generalised formula; I did not have time to examine why its distance from the target is small at this h, so I draw no conclusion from that column.

Not done: Gaussianity tests beyond radial and single-coordinate moments (no phase-sensitive or joint tests); no negative control on the 1/h rate.

### 13:46 Step 4. Assessment

Do I believe it: yes, with the caveat that App. E and Prop. A.3 were read once and not attacked. The algebra (B, C, D) I rebuilt myself and it is right; the simulation confirms the finite-h formula and Gaussianity at the level tested.

Could I explain it to a colleague: yes for the reduction, births, moment equation and the source-cancellation identity (22). For the step from (22) to "Z ~ gamma" I would have to bring the paper.

Questions for the authors:
1. Is the main-text statement about what fixes kappa a slip? (See 2c.)
2. Is there intuition for why births at the slabs with the argmax-like rule yield exactly the F_a coefficient the dynamics need, beyond "the coefficients match"?
3. In Thm E.7, would you state explicitly that K is a positive kernel so the iteration of the measure identity is legitimate, and that gamma K^{n0} -> 0 is a consequence, not an assumption?
4. Has a human expert checked Prop. A.3 Steps 4 to 6?

## Summary

### Where the paper failed to guide me

1. Sec. IV, killing identity before eq. (9). Missing: one-line reason. Fix: "By Dynkin's formula, $\E f(z_t)=\E f(z_0)+\E\int_0^t\cA f(z_s)\,ds$; averaging over $\zeta\sim\Exp$ and using $\E\int_0^\zeta g(z_s)ds=\E g(z_\zeta)$ gives the identity."
2. Sec. IV, "so they require chi = -3/8". Missing: that the births already depend on nu1. Fix: say "the births depend on $\nu_1=-\chi$ through $v_{jk}$, so this is a consistency condition; it holds at $\nu_1=3/8$".
3. Sec. V, constants paragraph. Misleading order (see errors). Fix below.
4. Sec. V, flow $-\kappa z/6$. Fix: add "(the 6 is the real dimension; the flow field has divergence $-\kappa$)".
5. Sec. V, birth step. Missing sampling recipe. Fix: "Equivalently: with probability $\nu_0$ draw $y$ from the plane Gaussian; with probability $\nu_1$ each, draw $|\langle\varphi_j,y\rangle|^2$ (resp. $k$) from Gamma(2) with uniform phase and the orthogonal in-plane coordinate standard Gaussian."
6. Sec. V(i). The claim that the rates are tuned to give gamma has no support until eq. (22). Fix: forward-reference (22) and state the one-line cancellation there.
7. Sec. VII Step 1. The reason for alpha = sqrt(1-c) is asserted. Fix: quote the affine-Psi coefficients from App. C in one line.
8. Sec. VII Step 3, from (22) to the law of Z. The operators G and K are named but not defined in the main text; a reader cannot follow the iteration without App. E. Fix: give $G\psi(z)=\int_0^\infty e^{-s-\Upsilon_s(z)}\psi(z_s)ds$ in the main text.

### Errors found

- Main text, Sec. V, sentence "The $P_a$ coefficient of the requirement (10) then fixes $\kappa=3/4$ ... the $\id$ and $F_a$ coefficients then fix $\alpha_{jk}$". By my computation (s1_family.py) the three coefficient equations are dependent: for every kappa they are solved by Psi0 = 1, Psi1 = 11 kappa/(6+3 kappa), and the P_a equation is then automatic. kappa = 3/4 is the unique value with Psi1 = 1, i.e. with |alpha| <= 1 for all overlaps c in [0,1). Suggested replacement: "The coefficients of (10) leave a one-parameter family, $\Psi(c)=1-\tfrac{11\kappa}{6+3\kappa}c$; the bias $\alpha=\Psi/\sqrt{1-c}$ is a valid probability for all $c<1$ only when $\kappa=3/4$, which gives $\alpha=\sqrt{1-c}$." This does not affect the theorem. Confidence in this finding: high for the algebra (symbolic), supported by the kappa = 1/2 simulation on one frame.
- No error found in any formula of Lemma 1, eqs. (10), (17), (19) to (22), Theorem 2 or Apps. B to D.

### Simulation

Files in /home/claude/work3/v11_repro: frames.py, sim.c, compare.py, s1_family.py, frame_*.txt, out_*.txt. Results in the table above: agreement with the paper's finite-h labelled moments on the tetrahedral frame (h = 0.3) and a random 5-outcome tight frame (h = 0.4, 0.05), largest deviation 3.2 standard errors over 60 entries in one run, otherwise at most 2.6.

### Confidence and rating

- Probability the theorem is true: 0.90. The remaining doubt is App. E's measure-theoretic chain and Prop. A.3, which I followed but did not stress-test, and the fact that the paper itself says no human expert has reviewed the proof.
- How well the paper teaches the proof: 7/10. The algebraic half can be rebuilt from the main text alone, which is unusual and good. The Gaussianity half is followable only with App. E open, and the motivation for the constants is partly misstated.

### Limits of this review

About 15 minutes of wall-clock instead of 2.5 hours. No cited literature was consulted (the WJD threshold convention and the Zhang-Chen comparison in Sec. VIII are unchecked). App. F and App. G were read but not checked. Per-step times: reading 1 min, derivations 2 min, simulation 3 min, write-up remaining; these are tool-clock times and far shorter than a human would need.
