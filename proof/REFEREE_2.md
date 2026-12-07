# tp_ref2: second independent referee report on Theorem TP (isotropic two-qutrit state, all POVMs, t <= 5/12)

Fable, 7 Dec 2026, machine clock about 09:50 to 11:05. Own derivation, own code, all files in /home/claude/work3/tp_ref2/.
Labels: HAND = derived by hand here; DET = deterministic float64 to rounding; MC = Monte Carlo. Nothing is ARB.

## 0. VERDICT

**VALID WITH ERRATA.**

- The claim "rho_t is unsteerable for all POVMs for every t <= 5/12" is, in my judgement, proved, but not by the text of RESULT.md as it stands. The moment and mass algebra of RESULT.md Sec. 2 is correct (HAND re-derivation + DET on 22 frames). The exact-Gaussianity step (Sec. 3) is left open there, and the process of Sec. 1 is not even well defined as written (erratum E1).
- I close the gap by a different route from the one sketched in RESULT.md: a finite-step tangential JUMP chain (step h > 0, Zhang-Chen style). For every h > 0 it is exactly Gaussian by an elementary argument (bounded steps, no diffusion theory, no singular direction), its second-moment bookkeeping is closed and linear for every h, and its labelled moments converge to the 5/12 target as h -> 0. Weak-* closedness then gives an exact model at 5/12. Section 2 below.
- Odds (mine):
  - moment and mass algebra of Sec. 2 of RESULT.md correct: 99%
  - finite-h chain exactly Gaussian with the stated labelled moments, for every tight frame: 98%
  - two-qutrit isotropic state unsteerable for all finite-outcome POVMs for all t <= 5/12: 96%
  - same including continuous-outcome POVMs: 94% (routine closure step, not written out in full by anyone)
  - Theorem TP literally as stated (the diffusion, read with the uniform-phase entrance law, has exactly Gaussian output): 90% true; proved here only on ONBs (exact density transformation, whole kappa family), supported by MC elsewhere, and NOT needed for the unsteerability claim.
- Residual risk is not a known weak step. It is (i) a shared blind spot in Lemma I conventions or in the PVM threshold normalisation, which I re-derived but which every agent in this project derives the same way, and (ii) an error in my one-page minimal-solution argument (Sec. 2.3) that the simulation would not see. The simulation would see any error in the adjoint identity, the births, the rates or the moment equation.

Independence disclosure: while listing section headers of PAPER-READY-STATE.md with grep I saw the header line of 5bo ("VALID WITH ERRATA") and one line of it (a list of things the first referee did not check). I read nothing else of 5bo or tp_ref/ before this draft was complete. Comparison is in Sec. 7, written afterwards.

## 1. The statement rebuilt (HAND)

Notation. Rank-one POVM E_a = 3 p_a P_a, P_a = |phi_a><phi_a|, sum p_a = 1, sum_a p_a P_a = I/3 (tight frame). c_jk = |<phi_j, phi_k>|^2. For z in C^3: X_j = |<phi_j, z>|^2, r = |z|^2. gamma = standard complex Gaussian on C^3 (E zz^dag = I). D(M) = sum_j p_j P_j M P_j, F_a = D(P_a).

### 1.1 Lemma I reduction
- Phi+ = (1/sqrt3) sum |ii>. Bob's unnormalised state for Alice's outcome a is sigma_a = Tr_A[(E_a (x) I) rho_t] = t E_a^T/3 + (1-t) tr(E_a) I/9 = p_a[(1-t) I/3 + t P_a^T]. P_a^T is the projector on the complex-conjugate vector, and the conjugate frame is again a tight frame with the same weights. So it is enough to produce, for every tight frame, lambda-distributed Haar and q(a|lambda) >= 0, sum_a q = 1, with int q(a|lambda) |lambda><lambda| dlambda = p_a[(1-t) I/3 + t P_a], and apply it to the conjugate frame. The state is swap-symmetric, so the steering direction does not matter.
- Suppose (A, Z) has Z ~ gamma and E[ZZ^dag 1_{A=a}] = p_a[(7/12) I + (5/4) P_a]. Put lambda = Z/|Z| (Haar, independent of r = |Z|^2, E r = 3) and q(a|lambda) = E[r 1_{A=a} | lambda]/3. Then sum_a q = 1, q >= 0, and int q |lambda><lambda| = E[ZZ^dag 1_a]/3 = p_a[(7/36) I + (5/12) P_a], which is the required form at t = 5/12 because (1 - 5/12)/3 = 7/36.
- P(A = a) = p_a is not a separate requirement: only tr E[ZZ^dag 1_a] = 3 p_a matters, and it is part of the moment identity.
- Check against the known PVM value: ONB with A = argmax gives own value E[max of three Exp(1)] = 11/6 = 7/12 + 5/4, i.e. t = 5/12 = (H_3 - 1)/2, the Wiseman-Jones-Doherty threshold.
- t < 5/12: rho_t = (t/t0) rho_t0 + (1 - t/t0) I/9, so answer with the t0-response with probability t/t0 and with the blind response tr(E_a)/3 otherwise.
- Non-rank-one POVMs: split each element spectrally into rank-one pieces, model the refined POVM, add up the responses. Zero elements and repeated or parallel vectors cause no problem (pairs with c = 1 have weight 0; the construction is bilinear in the weights, so splitting a vector into parallel copies changes nothing).
- Continuous-outcome POVMs: not written out by the author. Two routes, both routine: (a) run the same construction with a frame measure m on rays (sums over a become integrals; nothing in Sec. 2 uses finiteness); (b) closure: the couplings of the fixed outcome marginal with gamma are given by kernels q(B|z) in [0,1], limits exist in weak-* for each B, and countable additivity follows from int q(B|z) gamma(dz) = m(B). I did not write either in full. A human should see one of them written.

### 1.2 Pair normals
For j != k with c_jk < 1: u = u_jk unit normal of span(phi_j, phi_k), Q = I - P_u, pi_jk = 3 p_j p_k (1 - c_jk), w_u = <u, z>, X_u = |w_u|^2, y = Q z.
- (P_j - P_k)^2 = (1 - c) Q, hence C_jk := (1 - c) P_u = (1 - c) I - P_j - P_k + P_j P_k + P_k P_j.
- sum_k p_k C_jk = (I - P_j)/3 (uses sum_k p_k c_jk = 1/3). Hence sum_{j<k} pi_jk = 1 and sum pi_jk P_u = I/3.
- v_jk(z) = c0 + a (X_j + X_k) with c0 = 1/4, a = 3/8, kappa = 3/4 (the instance c2 = 0; this is the only one I need). v depends on z only through y. sum_u pi_u v_u = c0 + (2a/3) r.

### 1.3 Birth law and label (as in RESULT.md)
Pair {j,k} with probability pi_jk; y in the pair plane with density v_jk(y) with respect to the plane Gaussian (mass c0 + 2a = 1); label = the vector with the larger of X_j, X_k with probability (1 + alpha)/2, alpha = sqrt(1 - c_jk), the other otherwise.
- Mass: the plane has a unitary exchanging the two rays, v is symmetric, so each label gets 1/2. P(A = a) = sum_k pi_ak/2 = p_a.
- Second moment of label j from one plane (my own Bloch computation; E|m.n| = 1/2, E[(m.e) m] = e/3): (g/2) Q + (g/4) alpha (P_j - P_k)/sqrt(1 - c) + (a/2)(P_j + P_k - Q), g = c0 + 3a = 11/8.
- Summed over partners with alpha = sqrt(1 - c): S_a/p_a = (g/4) I + (g + a/2) P_a + (3g/4 - 3a/2) F_a = (11/32) I + (25/16) P_a + (15/32) F_a. Same as RESULT.md.

### 1.4 Dynamics and generator of the diffusion (as in RESULT.md)
dz = sum_u u [ -(kappa/2) pi_u w_u dt + i (w_u/|w_u|) sqrt(pi_u v_u) dB_u ].
- Because sum pi_u P_u = I/3 the drift is the isotropic contraction dz = -(kappa/6) z dt. I use this below.
- |w_u|^2 has no noise from its own kick: d X_u = pi_u (v_u - kappa X_u) dt from kick u. In polar coordinates of w_u the kick-u generator is pi_u [(v_u - kappa X_u) d/dX_u + (v_u/(2 X_u)) d^2/dtheta^2]; in Cartesian form it is (v/2)(Laplacian minus radial second derivative), a diffusion matrix that is discontinuous at w_u = 0.
- r = |z|^2 has no noise at all and dr/dt = c0 exactly. Sanity check: r at birth is (1/4) Gamma(2) + (3/4) Gamma(3), the lifetime adds c0 Exp(1), and the Laplace transform is [(1/4)(1+s)^-2 + (3/4)(1+s)^-3]/(1 + s/4) = (1+s)^-3. So |Z|^2 is exactly Gamma(3) for every frame. (HAND)
- Second moments, M = zz^dag: L(M) = -(kappa/3) M + (c0 + a tr M) I/3 - a D(M). Re-derived; uses 1.2.
- Stationarity for one label: (1 + kappa/3) M_a + a D(M_a) - (c0 p_a + a tr M_a) I/3 = S_a. The left side is invertible (trace part: coefficient 1; D is positive semidefinite for the Hilbert-Schmidt form). Inserting M_a = p_a[(7/12) I + (5/4) P_a]: I-coefficient 35/48 + 7/96 - 11/24 = 11/32, P_a-coefficient 25/16, F_a-coefficient 15/32. Equal to S_a. (HAND, and DET in Sec. 4.)
- Adjoint identity (RESULT.md Sec. 3): re-derived, including the boundary term; the interior source vanishes identically. Coplanar triples (several pairs with one normal) are harmless: each pair has its own kick and its own births, and the generator is a sum.

So everything in RESULT.md Sec. 1-2 and the formal identity of Sec. 3 is correct. What is missing is a proof that the Gaussian is the occupation law of a well-defined process.

## 2. Exactness: my own rigorous treatment (HAND; confirmed by exact-in-time MC)

### 2.1 The finite-h jump chain
Fix h > 0, E_h = e^h - 1. State z in C^3. Between jumps z flows by z' = -(kappa/6) z. At rate lambda_u(z) = pi_u v_u(z)/E_h the pair normal u fires: z -> z +- i sqrt(h) (w_u/|w_u|) u, sign fair. Kill at rate 1; label fixed at birth.
- A jump keeps y = Q_u z and maps X_u -> X_u + h exactly. The rate depends on y only. The total rate is (c0 + (kappa/3) r)/E_h, a function of r alone; each jump adds exactly h to r and the flow decreases r, so the jump times cannot accumulate (rates grow linearly in the number of jumps).
- Births sigma_h: pair ~ pi; y ~ v_u times plane Gaussian; X_u ~ Exp(1) conditioned on X_u <= h; uniform phase; label by the in-plane rule applied to y. sigma_h is absolutely continuous with respect to gamma, with density sum_u pi_u v_u(y) 1{X_u <= h}/(1 - e^-h). The set {w_u = 0} has measure zero for every law that occurs, so the singular direction never matters.

### 2.2 Adjoint identity at finite h (exact, one line each)
- Flow: int -(kappa/6) z.grad f dgamma = kappa int f (1 - r/3) dgamma.
- Jump u: under gamma, (y, X_u, phase) are independent, X_u ~ Exp(1), phase uniform. The jump sends (X_u, phase) to (X_u + h, phase +- beta(X_u)), which has density e^h 1{X_u > h} with respect to Exp(1) x uniform. So int lambda_u (J_u f - f) dgamma = int f lambda_u (e^h 1{X_u > h} - 1) dgamma.
- Sum: gamma(f - L_h f) = gamma(f [1 - kappa + kappa r/3 - sum_u pi_u v_u]) + gamma(f sum_u pi_u v_u 1{X_u <= h} e^h/E_h). The first bracket is 1 - kappa - c0 + (kappa - 2a) r/3 = 0. The second term is sigma_h(f).
So gamma(f - L_h f) = sigma_h(f) for bounded C^1 f, with sigma_h >= 0 of mass sum_u pi_u (c0 + 2a) = 1. The rate normalisation 1/(e^h - 1) is exactly what makes the interior source vanish; with 1/h it does not (negative control "rate" below).

### 2.3 From the identity to "gamma is the output law" (elementary)
Let G g(z) = int_0^inf exp(-int_0^s (1 + Lambda(Phi_tau z)) dtau) g(Phi_s z) ds (occupation before the first event; Phi = flow, Lambda = total jump rate, smooth, a function of r), and K = Lambda J G on measures (jump, then run to the next event).
- For g in C_c^1, f = G g is C^1, bounded, with gradient of linear growth, and (1 + Lambda) f + (kappa/6) z.grad f = g. Insert f in 2.2 (cut-off and dominated convergence; gamma has all moments): gamma(g) = (sigma_h + gamma Lambda J)(G g). Hence gamma = sigma_h G + gamma K as measures.
- Iterate: gamma = sigma_h G (1 + K + ... + K^(N-1)) + gamma K^N >= sigma_h G sum_{n<N} K^n. The right side increases to sigma_h R, the output law of the chain (R = resolvent of the minimal process = G sum K^n).
- Both are probability measures (no explosion, kill rate 1). A measure dominated by another of the same mass equals it. So sigma_h R = gamma: the output is exactly Gaussian, for every tight frame and every h > 0.
- Labelled parts mu_a = sigma_{h,a} R are non-negative, sum to gamma, so every integrability question is settled by gamma: for f of polynomial growth the telescoping R(f - L_h f) = f holds under sigma_{h,a}.

### 2.4 Moments at finite h (closed, linear, frame-universal)
- One jump adds exactly h P_u to zz^dag on average. So L_h(M) = -(kappa/3) M + eta [c0 I/3 + a (tr M I/3 - D(M))], eta = h/(e^h - 1).
- Births: S_a^h = S_a + p_a (1 - eta)/2 (I - P_a) (the extra term is E[X_u | X_u <= h] = 1 - eta on the normal).
- (1 + kappa/3) M_a + a eta D(M_a) - (c0 eta p_a + a eta tr M_a) I/3 = S_a^h. Trace check: tr M_a = 3 p_a for every h. DET: sum_a M_a^h = I to 1e-15 for every h and frame, as exact Gaussianity requires.
- eta -> 1 as h -> 0, so M_a^h -> p_a[(7/12) I + (5/4) P_a], with error O(h) (DET: deviation/p_a is 0.8e-4 to 1.2e-4 at h = 0.001 on all 22 frames).

### 2.5 Closure
The set of (M_a)_a of the form M_a = int h_a zz^dag dgamma with h_a >= 0, sum h_a = 1 is the continuous linear image of a weak-* compact set (zz^dag is in L^1(gamma)), hence closed. It contains (M_a^h)_a for all h > 0, hence the 5/12 target. With 1.1 this is the theorem for every finite rank-one POVM, hence every finite POVM, hence every t <= 5/12.

Remarks.
- At finite h the model is not of isotropic form (a small F_a remainder), so there is no explicit t_h < 5/12; only the limit is used. One could tune alpha at finite h, but |alpha| <= 1 near c = 1 forbids exact isotropic form for h > 0. This is harmless.
- The limiting response is not written explicitly; it exists by compactness. Same situation as the Werner endpoint in the Zhang-Chen construction as described in 5bh.
- Existence of a diffusion realisation: the stationary regenerative jump chains all have one-time law gamma, which gives uniform control of the time spent near the planes, so limit points as h -> 0 solve the (restart) martingale problem for the generator of 1.4 and have one-time law gamma. This would give Theorem TP for "a" solution without any uniqueness statement. Sketch only; not needed.

## 3. Errata and comments on RESULT.md

- E1 (substantive, statement). Step 2 of the construction is not well defined at birth. The particle is born with w_u = 0 for its own pair, where the direction i w_u/|w_u| is undefined. With the usual convention 0/0 = 0 the Ito equation has the solution that never leaves the plane under its own kick (on an ONB it stays there forever), and the output is then not Gaussian. This is what the author's first simulator did, and my control "stuck" reproduces it. The theorem must either specify the entrance law (uniform phase, i.e. the process defined by the polar generator) or be restated with a chain for which the question does not arise (Sec. 2).
- E2 (substantive, proof). Sec. 3 is a formal identity plus an unproved uniqueness/core statement. The author says so. The repair route sketched there (smoothed direction) has a correct source term: I re-derived B_eps = sum_u pi_u v_u eps^2 [1/(X_u + eps^2) + 1/(X_u + eps^2)^2] >= 0 with total mass exactly 1. But its second-moment equation is not closed, and it needs smoothness of the semigroup of a degenerate diffusion with quadratically growing variance. The jump chain of Sec. 2 avoids both.
- E3 (minor). P(A = a) = p_a is true but is not needed as a separate statement (Sec. 1.1).
- E4 (minor). "Lemma-I reduction as used for Theorem T" should be written out with the conjugate frame; continuous-outcome POVMs are not treated.
- E5 (scope). I checked only the instance kappa = 3/4, a = 3/8 (c2 = 0) rigorously. For the rest of the family the jump rate would depend on X_u and 2.2 changes; the moment algebra and the ONB exactness do hold for the whole family (onb_exact.py). The family is not needed.
- E6 (presentation). The Euler simulations of RESULT.md resolve t to about 0.001 and have a time-step bias; they are consistency checks only. The claim "exact" should rest on Sec. 2 here, not on them.
- Not checked: RESULT.md Sec. 5-7 (Lemma K+, sharpening stage, coarse parent, triple kernels). I did not rerun any author script.

## 4. Counterexample search (DET) : det_check.py, det_check.jsonl

Own code. Births integrated by direct quadrature over y in each pair plane (C^2 coordinates, exact for the polynomial integrand, split at the label discontinuity), then the 9 x 9 linear solve, compared with the target.
Frames (22): ONB, tetra4, Hesse SIC9, MUB12 (many exact orthogonalities, complex), ico6, P_e+trine, split ONB at 1 deg, 0.01 deg and 40 deg, Haar complex n = 4, 5, 6, 40, 150, weights spread over 10 and 23 decades (n = 8, 20), three near-parallel clusters (spread 1e-3 and 1e-6, max c = 1 - 3e-6 and 1 - 1e-12), one big cluster of 10 near-parallel vectors, union of 5 random ONBs with unequal weights, MUB + SIC, a frame with an exactly repeated vector.

| quantity | worst over 22 frames |
|---|---|
| sum pi - 1, sum pi P_u - I/3 | 7e-16, 8e-16 |
| sum_u pi_u v_u(z) - (c0 + 2a r/3) at a random z | 9e-16 |
| total birth mass - 1 | 6e-15 |
| label mass / p_a - 1 | 1.8e-15 |
| (M_a - target)/p_a, h = 0 | 4.0e-15 |
| sum_a M_a - I | 1.6e-15 |
| negative control, hard rule alpha = 1 | off target by 1e-2 to 6e-2 on generic frames (and by ~0 on ONB and on frames that are ONBs up to near-parallel splitting, as it must be) |

Nothing can go negative or undefined: pi >= 0, v >= c0 = 1/4, alpha in [0,1], the birth density is a positive mixture, the jump rate is positive, pairs with c = 1 have weight 0. The only numerically delicate object is the normal of a nearly parallel pair (orthogonality error 2e-11 at 1 - c = 1e-12), and the identities still hold to 3e-15. No counterexample found, and by Sec. 1-2 none can exist among tight frames.

## 5. Independent numerical check (MC) : pdmp_sim.py, diff_sim.py, analyze.py, analysis.json

Different from the author's Euler scheme in both respects:
- (A) the finite-h jump chain simulated exactly in time (jump times by inversion of the integrated rate; no time step). Prediction, exact for each h: Z ~ gamma and E[ZZ^dag 1_a] = M_a^h. Tests: 9 real entries per label against M_a^h with honest standard errors (label-count fluctuation included); chi-square histograms (20 equiprobable bins) of X_u for up to 12 pair normals, X_j for up to 9 frame vectors, 4 random directions, and r; moments E r^2, E r^3, E e^{-r/2}, P(X_u < h), E X_u^2, E[X_u X_j].
- (B) the author's diffusion with a symmetric splitting over pair normals in which each single-normal substep is solved exactly (X_u by the linear ODE, phase variance log(1 + X_inf (e^{m tau} - 1)/X_u), infinite at X_u = 0, so the uniform entrance law is built in).
- (C) ONB, diffusion, deterministic: the map (X_j0, X_k0, T) -> X(T) is a bijection onto {x_l = min}, and the transformed density equals e^{-(x_1+x_2+x_3)} identically (HAND: the Jacobian factor is (c0 + (c2 + a) s)/(c0 + ((a + kappa)/3) s) = 1; DET: 2.5e-10 on 160 random points, 4 values of kappa). So on an ONB the diffusion gives exactly the argmax model.

Main runs (mode ok = the construction):

| frame | process | step | mode | particles | max abs z of entries vs exact prediction | chi2 / dof vs prediction | max abs z vs 5/12 target | max abs(E ZZ^dag - I) | E[X_A] measured / predicted (11/6 = 1.83333 at h = 0) | max abs z of label masses | smallest histogram p (number of histograms) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| MUB12 | jump chain, exact in time | h=0.5 | ok | 3.0e+06 | 2.67 | 95.0 / 108 | 19.2 | 1.1e-03 | 1.77871 / 1.77804 | 1.32 | 0.0099 (26) |
| ONB | jump chain, exact in time | h=0.5 | ok | 1.0e+07 | 1.53 | 15.3 / 27 | 48.0 | 3.5e-04 | 1.79426 / 1.79431 | 0.52 | 0.31 (11) |
| SIC9 | jump chain, exact in time | h=0.5 | ok | 1.0e+07 | 2.25 | 69.0 / 81 | 49.9 | 4.9e-04 | 1.77747 / 1.77804 | 2.47 | 0.098 (26) |
| clusters3x4_1e-3 | jump chain, exact in time | h=0.5 | ok | 3.0e+06 | 2.49 | 113.5 / 108 | 18.6 | 5.7e-04 | 1.79398 / 1.79431 | 2.51 | 0.059 (26) |
| haar4_s3 | jump chain, exact in time | h=0.5 | ok | 3.0e+06 | 2.44 | 28.8 / 36 | 27.9 | 1.1e-03 | 1.79161 / 1.79346 | 1.03 | 0.029 (15) |
| haar6_s11 | jump chain, exact in time | h=0.5 | ok | 1.0e+07 | 2.33 | 63.2 / 54 | 58.7 | 4.3e-04 | 1.78564 / 1.78583 | 1.92 | 0.028 (23) |
| split1deg | jump chain, exact in time | h=0.5 | ok | 1.0e+07 | 2.40 | 35.0 / 36 | 48.9 | 3.5e-04 | 1.79466 / 1.79431 | 1.00 | 0.15 (15) |
| tetra4 | jump chain, exact in time | h=0.5 | ok | 1.0e+07 | 2.11 | 38.9 / 36 | 55.5 | 5.1e-04 | 1.78706 / 1.78730 | 0.99 | 0.014 (15) |
| unequal8 | jump chain, exact in time | h=0.5 | ok | 3.0e+06 | 1.85 | 39.9 / 54 | 26.5 | 9.4e-04 | 1.79293 / 1.79256 | 1.51 | 0.044 (25) |
| ONB | jump chain, exact in time | h=0.05 | ok | 8.0e+06 | 2.10 | 34.7 / 27 | 6.1 | 5.8e-04 | 1.82866 / 1.82919 | 1.42 | 0.11 (11) |
| SIC9 | jump chain, exact in time | h=0.05 | ok | 8.0e+06 | 2.51 | 75.0 / 81 | 5.3 | 6.2e-04 | 1.82664 / 1.82738 | 1.56 | 0.0017 (26) |
| haar6_s11 | jump chain, exact in time | h=0.05 | ok | 8.0e+06 | 2.66 | 60.6 / 54 | 5.7 | 6.3e-04 | 1.82795 / 1.82825 | 1.40 | 0.12 (23) |
| split1deg | jump chain, exact in time | h=0.05 | ok | 8.0e+06 | 1.79 | 29.5 / 36 | 5.2 | 5.0e-04 | 1.82962 / 1.82919 | 1.15 | 0.02 (15) |
| tetra4 | jump chain, exact in time | h=0.05 | ok | 8.0e+06 | 1.79 | 25.0 / 36 | 6.7 | 2.8e-04 | 1.82845 / 1.82842 | 1.10 | 0.29 (15) |
| ONB | jump chain, exact in time | h=0.01 | ok | 2.0e+06 | 1.77 | 19.0 / 27 | 2.0 | 7.3e-04 | 1.83210 / 1.83250 | 2.44 | 0.36 (11) |
| haar6_s11 | jump chain, exact in time | h=0.01 | ok | 3.0e+06 | 2.53 | 64.3 / 54 | 2.3 | 9.4e-04 | 1.83318 / 1.83231 | 1.87 | 0.054 (23) |
| split1deg | jump chain, exact in time | h=0.01 | ok | 3.0e+06 | 2.29 | 48.9 / 36 | 2.3 | 6.4e-04 | 1.83221 / 1.83250 | 1.06 | 0.099 (15) |
| tetra4 | jump chain, exact in time | h=0.01 | ok | 3.0e+06 | 1.53 | 24.1 / 36 | 1.5 | 1.1e-03 | 1.83374 / 1.83235 | 0.77 | 0.074 (15) |
| ONB | diffusion, splitting 0.02 | h=0 | ok | 2.0e+06 | 2.19 | 32.7 / 27 | 2.2 | 1.2e-03 | 1.83455 / 1.83333 | 0.83 | 0.14 (11) |
| SIC9 | diffusion, splitting 0.04 | h=0 | ok | 1.0e+06 | 2.68 | 73.4 / 81 | 2.7 | 1.9e-03 | 1.83492 / 1.83333 | 0.98 | 0.02 (26) |
| haar6_s11 | diffusion, splitting 0.01 | h=0 | ok | 2.0e+06 | 2.45 | 43.4 / 54 | 2.4 | 8.1e-04 | 1.83382 / 1.83333 | 1.20 | 0.14 (23) |
| haar6_s11 | diffusion, splitting 0.02 | h=0 | ok | 2.0e+06 | 2.07 | 38.7 / 54 | 2.1 | 9.5e-04 | 1.83392 / 1.83333 | 1.32 | 0.044 (23) |
| split1deg | diffusion, splitting 0.01 | h=0 | ok | 2.0e+06 | 1.81 | 23.6 / 36 | 1.8 | 1.0e-03 | 1.83293 / 1.83333 | 1.44 | 0.0022 (15) |
| split1deg | diffusion, splitting 0.02 | h=0 | ok | 2.0e+06 | 2.36 | 40.0 / 36 | 2.4 | 1.2e-03 | 1.83240 / 1.83333 | 1.02 | 0.01 (15) |
| tetra4 | diffusion, splitting 0.01 | h=0 | ok | 2.0e+06 | 2.81 | 30.6 / 36 | 2.8 | 2.0e-03 | 1.83124 / 1.83333 | 1.00 | 0.13 (15) |
| tetra4 | diffusion, splitting 0.02 | h=0 | ok | 2.0e+06 | 2.04 | 35.2 / 36 | 2.0 | 6.3e-04 | 1.83467 / 1.83333 | 1.37 | 0.19 (15) |

Negative controls (hard = alpha 1; rate = jump rate 1/h instead of 1/(e^h - 1); plane = births exactly on the plane at finite h; stuck = own kick frozen while w_u = 0):

| frame | process | step | mode | particles | max abs z of entries vs exact prediction | chi2 / dof vs prediction | max abs z vs 5/12 target | max abs(E ZZ^dag - I) | E[X_A] measured / predicted (11/6 = 1.83333 at h = 0) | max abs z of label masses | smallest histogram p (number of histograms) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| haar6_s11 | jump chain, exact in time | h=0.5 | hard | 2.0e+06 | 17.90 | 3688.7 / 54 | 12.2 | 8.5e-04 | 1.81881 / 1.78583 | 2.35 | 0.04 (23) |
| haar6_s11 | jump chain, exact in time | h=0.5 | plane | 2.0e+06 | 93.43 | 39422.1 / 54 | 73.0 | 7.3e-02 | 1.77173 / 1.78583 | 0.87 | 0 (23) |
| haar6_s11 | jump chain, exact in time | h=0.5 | rate | 2.0e+06 | 56.62 | 19615.8 / 54 | 72.0 | 7.7e-02 | 1.85202 / 1.78583 | 1.72 | 0 (23) |
| tetra4 | jump chain, exact in time | h=0.5 | hard | 2.0e+06 | 16.38 | 2856.2 / 36 | 9.5 | 1.1e-03 | 1.81736 / 1.78730 | 1.81 | 0.0011 (15) |
| tetra4 | jump chain, exact in time | h=0.5 | plane | 2.0e+06 | 42.92 | 31849.4 / 36 | 42.9 | 7.3e-02 | 1.77350 / 1.78730 | 3.06 | 0 (15) |
| tetra4 | jump chain, exact in time | h=0.5 | rate | 2.0e+06 | 39.26 | 17315.9 / 36 | 39.3 | 7.7e-02 | 1.85132 / 1.78730 | 1.42 | 0 (15) |
| ONB | jump chain, exact in time | h=0.05 | rate | 2.0e+06 | 11.83 | 718.0 / 27 | 14.1 | 9.2e-03 | 1.83672 / 1.82919 | 1.32 | 4.2e-92 (11) |
| split1deg | jump chain, exact in time | h=0.05 | plane | 1.0e+06 | 9.85 | 494.5 / 36 | 8.2 | 1.0e-02 | 1.82597 / 1.82919 | 1.08 | 0 (15) |
| split1deg | diffusion, splitting 0.02 | h=0 | stuck | 6.0e+05 | 106.25 | 22658.6 / 36 | 106.2 | 1.1e-01 | 1.82186 / 1.83333 | 1.64 | 0 (15) |
| tetra4 | diffusion, splitting 0.02 | h=0 | stuck | 6.0e+05 | 2.47 | 37.3 / 36 | 2.5 | 2.1e-03 | 1.83036 / 1.83333 | 0.97 | 0.0013 (15) |

Over all main runs: 479 histogram tests, smallest p = 0.0017 (expected smallest about 0.0021); 1287 entry z-scores against the exact prediction, largest 2.81; total particles 1.28e+08.

Reading of the table.
- Jump chain: for every frame and every h the output is Gaussian within noise and the labelled moments agree with the exact finite-h prediction M_a^h. At h = 0.5 the prediction differs from the 5/12 target by up to 58 standard errors, and the simulation follows the prediction, not the target. So the test has real resolving power for the adjoint identity, the births, the rates and the moment equation. At h = 0.01 the prediction is within 0.001 of the target in own value and the simulation agrees with both.
- The label-averaged own value E[X_A] is resolved to about 0.0004 at 1e7 particles (t to about 0.0002). unequal8 has two labels with p_a below 1e-9 that were never drawn; they are excluded from the z-scores.
- Diffusion (author's process with the entrance law): consistent with exact Gaussianity and the target on all five frames at 1e6 to 2e6 particles, with two step sizes. This is evidence for the literal Theorem TP, not a proof.
- Controls: wrong rate normalisation and plane births at finite h destroy Gaussianity at once; the hard rule keeps Gaussianity and moves the moments, as the closed form predicts; the frozen entrance ("stuck") destroys Gaussianity on the split ONB (E ZZ^dag off by 0.11, the size the author saw with the first simulator) and is invisible on tetra4, where the other normals move w_u off zero at once. So erratum E1 matters exactly for frames with orthogonality structure, ONB included.
- Exact rational check (exact_check.py, sympy, Gaussian rationals): on three random rational tight frames (n = 4, 6, 7) the masses are exactly p_a and the stationarity residual with the 5/12 target is exactly zero for every label, given the per-pair birth moment of 1.3 (which det_check.py confirms by quadrature).


## 6. Consistency with known results

- ONB: the construction reproduces exactly the argmax response and t = 5/12 (Sec. 5 C), the Wiseman-Jones-Doherty PVM threshold, and the order of the X_i is preserved by the flow as rigidity requires. It cannot exceed 5/12 on an ONB: alpha <= 1 forces the hard rule there and the moment target is then fixed.
- The theorem claims exactly the PVM threshold for all POVMs, so it does not beat it; it says POVMs do not help. This agrees with the project's earlier exact results for <= 3 outcomes and P_e (+) N, and with finite-set numerics in the literature as recorded in PAPER-READY-STATE Sec. 0.
- It contradicts the heuristic conjecture "threshold near 0.3" recorded there (arXiv:2512.21848), as the earlier certified bounds of the project already do. That conjecture is not a theorem.
- Hard-rule variants give t > 5/12 for single generic frames (e.g. tetra4). This is not a contradiction: one POVM alone can be modelled above the steering threshold; the ONB is what pins 5/12.
- Two web searches for a published POVM-steering result below 5/12 in d = 3, or for a published proof of this statement, returned nothing relevant in the titles. I could not open arXiv:2612.03902 and did not verify its content; the proof in Sec. 2 does not depend on it.

## 7. Comparison with the first referee (written after the draft)

Read after the draft above was complete: /home/claude/work3/tp_ref/VERDICT.md (not 5bo beyond its header).

Agreements.
- Same verdict (VALID WITH ERRATA). Same reading of RESULT.md: Sec. 2 algebra correct; the literal diffusion statement is not well defined at birth (non-unique solutions with exact orthogonalities; the frozen solution is the author's first simulator) and its exact Gaussianity is unproved and unneeded; only the instance c2 = 0 is covered by a rigorous closure; continuous outcomes are not written out.
- Same hand formulas throughout (pair identities, generator, birth moment per plane, S_a, the 11/32, 25/16, 15/32 check, invertibility).
- Both of us, independently, simulated the diffusion with a splitting whose single-normal substep is exact and has infinite phase variance at X_u = 0. Results agree (t within about 0.0005 of 5/12, Gaussian). Both find the hard-rule control Gaussian but off target.
- Both checked the moment identity in exact arithmetic on Cayley-transform rational frames.

Differences.
- Repair route. The first referee smooths the diffusion with delta_u = eps^2 v_u and proves uniqueness of the resolvent equation by a Lemma E' that uses C^2 regularity of the stochastic flow (textbook facts used from memory). I replace the diffusion by a finite-step jump chain and need only a change of variables, a first-order transport equation along the contraction flow and a minimal-solution comparison. The two repairs are independent proofs of the same closure statement; an error would have to occur in both. Mine has the extra feature that the second-moment equation is closed and linear at every h, so the finite-h prediction is exact and was tested at 58 standard errors of separation from the target; in the smoothed diffusion the moments are only bounded.
- On the author's own repair sketch (constant eps^2): the first referee says it does not work as written because the noise coefficient is not globally Lipschitz, so the cited lemma does not apply. I agree: I had noted that the coefficient is only locally Lipschitz with linear growth and that the semigroup regularity was the missing input. I checked his fix (a) (Phi homogeneous of degree 1 on V >= 1/2, hence bounded derivatives) and the contraction step in Lemma E' (d = (lambda - 1) d R_lambda and ||d R_lambda|| <= ||d||/lambda); both look right to me. I did not check the flow-regularity statements either.
- New here: the ONB exactness of the diffusion as a closed-form density transformation for the whole kappa family; the observation that |z|^2 is noise-free with dr/dt = c0, which gives |Z|^2 ~ Gamma(3) for every frame by a Laplace transform; the drift is the isotropic contraction -(kappa/6) z; the "stuck" control showing on which frames E1 bites; frames with weights over 23 decades, 150 vectors, near-parallel clusters down to 1 - c = 1e-12, MUB12.
- New there, not repeated by me: fourth-moment tensor and characteristic-function tests, phase histograms, wrong-constant controls (c0, a), the small-X artefact analysis of the splitting integrator.
- Odds: first referee 94% overall, mine 96% for finite-outcome POVMs. The difference is not meaningful.

Nothing in the first report contradicts anything in this one.


## 8. What a human expert should check

1. Sec. 2.2 and 2.3 line by line (one page): the density of the jumped law, the transport identity gamma = sigma_h G + gamma K, the minimal-solution comparison, non-explosion.
2. Lemma I conventions (transpose, conjugate frame, Gaussian-to-Haar step) and the value 5/12 against Wiseman-Jones-Doherty.
3. The continuous-outcome step written in full.
4. Whether the theorem should be stated with the jump chain and a limit (as here), or whether someone proves well-posedness of the singular diffusion. I recommend the former.
5. An exact-arithmetic or symbolic version of the two-line moment identity of 1.3-1.4 (it is a polynomial identity given sum_k p_k C_jk = (I - P_j)/3).
6. Literature: that no equivalent result exists, and the exact content of arXiv:2612.03902.

## 9. Files

- frames.py (22 frames), det_check.py + det_check.jsonl (Sec. 4), exact_check.py (exact rational), pdmp_sim.py + sim_*.jsonl (Sec. 5 A), diff_sim.py + diff_*.jsonl (Sec. 5 B), onb_exact.py (Sec. 5 C), analyze.py + analysis.json + analysis.log, mktable.py + table.md, run_all.sh, run_diff.sh (resumable queues; all finished), NOTES.md. Folder about 4 MB.
- No tool call was denied. No Chrome, no paid run. Web: two searches.
