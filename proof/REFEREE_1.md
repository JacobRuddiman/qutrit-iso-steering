# Referee verdict on iso_tri31 (Theorem TP, "tilted pair-normal chain", iso t = 5/12 for all POVMs)

Referee: Fable, 7 Dec 2026. Own derivations and own code only (all files in /home/claude/work3/tp_ref/). Of the author's files I opened RESULT.md, NOTES_running.md and, for the frame definitions only, iso_mart28/frames.py; none of the author's scripts was run. Labels: HAND, EXACT (rational / algebraic arithmetic, no floating point), DET (deterministic float64), FLOAT (Monte Carlo).

## VERDICT: VALID WITH ERRATA

I could not break it. The statement that matters,

> for every rank-one qutrit POVM (tight frame p_a, phi_a) there is a Haar-parent response q(a|lambda) with int dHaar |lambda><lambda| q(a|lambda) = p_a[(7/36) I + (5/12) P_a], hence rho_t is unsteerable for all POVMs for every t <= 5/12,

is, in my judgement, proved, once the proof is routed through a smoothed chain and a closure step (Sec. 3 below, written out). Three things in RESULT.md are wrong or unproved as written, none of them fatal:

- E1. Theorem TP as literally stated (the output of the SINGULAR chain is exactly Gaussian) is not proved, and the singular SDE does not define the process by itself: with exact orthogonalities (ONB, split ONB, P_e+N) the equation has more than one solution from the birth point (the frozen one, w_u = 0 for ever, is the author's "v1 bug"). The theorem should be stated as the existence statement above. I believe the singular chain with the uniform-phase entrance rule is exactly Gaussian too (my simulation says so), but that is not needed and not proved.
- E2. The repair sketched in RESULT.md Sec. 3 does not work as written: with the direction i w/sqrt(|w|^2 + eps^2) the noise coefficient sqrt(v_u) w_u/sqrt(|w_u|^2+eps^2) is NOT globally Lipschitz (its w-derivative is of size sqrt(v_u)/eps and v_u is unbounded), and the noise is unbounded, so Lemma E of p1t_ref (bounded noise, bounded derivatives) does not apply. Fix (mine): smooth with eps^2 v_u instead of eps^2, and replace Lemma E by Lemma E' below, which allows linearly growing noise. With that change every step goes through.
- E3. Continuous-outcome POVMs are not written out (same erratum as for Theorem T). The closure argument is standard and is written in Sec. 5.

Odds (referee):
- Moment and mass algebra (RESULT Sec. 2): 99.9% (re-derived by hand twice, then verified in exact arithmetic on 14 exact frames).
- Formal generator identity E_gamma[f - L f] = sigma(f), including the boundary term: 99.5%.
- Exact Gaussianity of the smoothed chain and the limit eps -> 0 (Sec. 3 here): 96%. Standard inputs used: smooth flows and moment bounds for SDEs whose coefficients have bounded derivatives, the backward equation, weak-* compactness.
- Reduction to all finite-outcome POVMs: 99%; continuous outcomes: 97%.
- Overall: "the two-qutrit isotropic state is unsteerable for all POVMs exactly up to t = 5/12" is a true theorem with this proof: 94%. The residual risk is an error common to my reading and the author's (for example in Lemma I, which I re-checked but which carries the whole reduction), not a known weak point.

## 1. Hand re-derivation (HAND). Everything agrees with RESULT.md

Setting: gamma = standard complex Gaussian on C^3, sum p_a P_a = I/3, sum p_a = 1, c_jk = tr P_j P_k, X_j = <z|P_j|z>, instance kappa = 3/4, a = 3/8, c0 = 1/4, c2 = 0.

- Pair normals. Q_jk = (P_j + P_k - P_j P_k - P_k P_j)/(1 - c_jk) is the projector on span(phi_j, phi_k) (check: Q phi_j = phi_j). So C_jk = (1 - c_jk)(I - Q_jk) = (1 - c) I - P_j - P_k + P_j P_k + P_k P_j, and C_jj = 0, C_jk = 0 for parallel vectors.
- Tightness identity. sum_k p_k (1 - c_jk) = 2/3, sum_k p_k P_k = I/3, sum_k p_k {P_j, P_k} = 2 P_j/3, hence sum_k p_k C_jk = (I - P_j)/3. Then sum_{j<k} pi_jk P_u = (3/2) sum_j p_j (I - P_j)/3 = I/3, and the trace gives sum pi_jk = 1. Correct.
- Dynamics of one normal. dw = -(kappa/2) pi w dt + i (w/|w|) sqrt(pi v) dB (Ito). Then d|w|^2 = pi (v - kappa |w|^2) dt with no noise, and the phase has d theta = sqrt(pi v/X) dB with no drift. Generator pi[(v - kappa X) d_X + (v/(2X)) d_theta^2] = pi[(v/2) d_t^2 - (kappa/2) w.grad], d_t = tangential derivative. X_j, X_k are not changed by the kick on u_jk. Correct.
- Second-moment generator. L_u(zz^dag) = -(kappa/2) pi (P_u M + M P_u) + pi v P_u. Using sum_{j<k} pi_jk (X_j + X_k) P_u = 3 sum_j p_j X_j (I - P_j)/3 = (tr M/3) I - D(M): L(M) = -(kappa/3) M + (c0 + (c2 + a) tr M) I/3 - a D(M). Correct. Coplanar triples (several pairs with the same normal) only add generators; nothing changes.
- Adjoint identity. For fixed y = Q_u z: int_0^inf (v - kappa X) f'(X) e^{-X} dX = -v(0) f(0) + int f (v - d_X v + kappa(1 - X)) e^{-X} dX; the theta-term integrates to zero. With sum pi_u v_u = c0 + c2 r + (2a/3) r and sum pi_u X_u = r/3 (r = |z|^2), the interior source is (1 - c0 + c2 - kappa) - (c2 + 2a/3 - kappa/3) r = 0 for c2 = (kappa - 2a)/3, c0 = 1 - 2(kappa + a)/3. Correct. Births: pair u with weight pi_u, plane density v_u(0, y); mass per plane c0 + 2 c2 + 2a = 1, total 1. Correct.
- Birth moments, done a second way (eigenbasis of P_j - P_k in the plane, eigenvalues +-sqrt(1-c), coordinates with |y_+|^2, |y_-|^2 iid Exp(1); P_j + P_k = Q + sqrt(c) sigma_x there). Label j with probability (1 + alpha sgn(E_1 - E_2))/2. Mass 1/2 for each of the two vectors for every alpha. Second moment g'[Q/2 + alpha (P_j - P_k)/(4 sqrt(1-c))] + (a/2)(P_j + P_k - Q), g' = c0 + 3 c2 + 3a. Same as (II). P(A = a) = sum_k pi_ak/2 = p_a.
- Sum over partners with alpha = sqrt(1-c): S_a/p_a = (g'/4) I + (g' + a/2) P_a + (3g'/4 - 3a/2) F_a = (11/32) I + (25/16) P_a + (15/32) F_a. Left side for M_a = p_a[(7/12) I + (5/4) P_a]: (5/4) M_a + (3/8) D(M_a) - (11/24) p_a I = p_a[(35/48 + 7/96 - 11/24) I + (25/16) P_a + (15/32) F_a], and 35/48 + 7/96 - 11/24 = 11/32. Equal. The linear map M -> (1 + kappa/3) M + a D(M) - ((c2+a)/3)(tr M) I is invertible (trace part: tr M = tr S + c0 p_a; on the rest D is positive semidefinite), so M_a is the unique solution.
- Normalisations: birth density >= 1/4 > 0, total birth mass 1, label probabilities (1 +- sqrt(1-c))/2 in [0,1], v_jk >= 1/4 everywhere, P(A = a) = p_a exactly.
- Degenerate cases: parallel or repeated vectors have pi = 0 and drop out, and the tightness sums still hold with them included (C_jk = 0). Orthogonal pairs give alpha = 1 (hard argmax). On an ONB the three normals are the basis vectors, d(X_i - X_j)/dt = -(3/8)(X_i - X_j), the order is preserved and the label is the argmax of the final |Z_i|^2, as ONB rigidity demands (E max of three Exp(1) = 11/6 = 1 + 2t). Any number n of outcomes is allowed; the chain has n(n-1)/2 driving noises.
- The family kappa in [3/4, 12/11], a = (3 + kappa)/10: algebra confirmed (exact checks at kappa = 1 and 12/11 below), but my closure proof covers only the instance c2 = 0 (kappa = 3/4). That is enough.

## 2. Machine checks of Sec. 1

EXACT (exact.py, exact_qi.py; logs exact.log, exact_qi.log). For each frame: tightness, sum pi = 1, sum pi P_u = I/3, the tightness identity with P_u taken from the cross product (not from the bi-affine formula), L(M) on a matrix basis, the vanishing of the r-coefficient of the interior source, masses p_a, and M_a - L(M_a) - S_a = 0 with the 5/12 target; all are exact zeros.
- sympy, algebraic entries: ONB, tetra4 (also kappa = 1 and 12/11), Hesse SIC9 (36 pairs, coplanar triples), P_e+trine, split ONB at tan(delta/2) = 1/57 (2.01 deg; also kappa = 1, 12/11) and 1/5, ONB with a repeated vector (c = 1 pair), two glued ONBs (many orthogonal pairs).
- own Gaussian-rational arithmetic (fractions.Fraction), generic tight frames with unequal weights from the Cayley transform of rational skew-Hermitian matrices: n = 4 (two frames; also kappa = 1, 12/11), 5 (three kappa), 7, 12, 20 (190 pairs).
- The plane birth moments were obtained by sympy integration over two Exp(1) variables (mass, ++, --, off-diagonal) and agree with (II).

Generator identity beyond quadratics.
- HAND: the identity holds for every C^2 function of polynomial growth. For polynomials it reduces term by term to a E[X^{a-1}] = E[X^a]... = a!, i.e. to the one-dimensional integration by parts, plus the two frame sums above.
- DET (gen1d.py, gen1d.log): the one-plane identity including the boundary term -v f(0), for six non-polynomial, phase-sensitive f(w) and v = 0.25, 1.7: differences <= 3e-16 (the boundary term itself is of size 0.1 to 1.7). Same for the smoothed kick with delta = 0.3 and 0.01. Birth law of the smoothed chain has mass 1.000000000000.
- FLOAT without time step (genmc.py, genmc_summary.txt): full identity in C^3, 4.8e6 Gaussian samples and 4.8e6 birth samples per frame, 8 test functions (cos and sin of linear forms, tanh, rational, Gaussian-damped, a phase-sensitive quartic over 1+|z|^2, |z|^4, linear) on split 2 deg, Haar n = 4, 7, tetra4, SIC9, ONB: 48 tests, largest |z| 2.29, sum z^2 = 59.1. My smoothed chain (eps^2 = 0.05): 48 tests, largest |z| 2.29, sum z^2 = 35.4. The term being tested, E_gamma[L f], is 20 to 150 standard errors in size for the non-trivial functions.

## 3. Exactness: the closure argument, written out (HAND)

The singular chain is not used. Fix a finite tight frame and eps > 0.

Smoothed chain. For each pair u = u_jk put delta_u(z) = eps^2 v_u(z) (v_u = 1/4 + (3/8)(X_j + X_k) does not depend on w_u) and let the kick be
dw_u = -(3/8) pi_u w_u dt + i w_u sqrt(pi_u v_u/(|w_u|^2 + delta_u)) dB_u,
independent Brownian motions for different pairs. The tangential variance rate is pi_u v_u X_u/(X_u + delta_u).

(a) Regularity. The noise coefficient is sqrt(pi_u) Phi(w_u, V_u) i u with V_u = sqrt(v_u) >= 1/2 and Phi(w, V) = V w/sqrt(|w|^2 + eps^2 V^2). Phi is smooth and homogeneous of degree 1 on V >= 1/2, so its derivatives of order k >= 1 are bounded; V_u = sqrt(1/4 + |A z|^2) has bounded derivatives of every order >= 1. So all coefficients are C^inf with bounded derivatives of every order >= 1 (linear growth). (With eps^2 in place of eps^2 v_u this fails; that is erratum E2.) Hence: unique strong solution, all moments finite, flow C^2 in the starting point with E|D Z_t|^p + E|D^2 Z_t|^p <= C e^{Ct}, and for g in C_c^inf the function P_t g is C^2 with |D P_t g| + |D^2 P_t g| <= C e^{Ct} and d/dt P_t g = L_eps P_t g pointwise.

(b) Adjoint identity. The diffusion matrix pi_u (v_u/(X_u + delta_u)) (i w_u u)(i w_u u)^T is smooth, so plain Gaussian integration by parts applies to every C^2 f with f, Df, D^2 f of polynomial growth, with no boundary term. In polar coordinates of w_u:
E_gamma[L_u f] = pi_u E_gamma[f (v X/(X+delta) - v delta/(X+delta)^2 + kappa(1 - X))], X = X_u, delta = delta_u.
Summing and using c0 = 1 - kappa, 2a = kappa: E_gamma[f - L_eps f] = E_gamma[f B_eps],
B_eps = sum_u pi_u v_u delta_u [1/(X_u + delta_u) + 1/(X_u + delta_u)^2] >= 0, E_gamma[B_eps] = 1.
So sigma_eps = B_eps gamma is a probability measure. It is: pair u with probability pi_u; y in the pair plane with the SAME tilted density v_u(y) as in Theorem TP; X_u with density h_delta(X) = delta[1/(X+delta) + 1/(X+delta)^2] e^{-X} (survival function delta e^{-X}/(X+delta), mass exactly 1), delta = eps^2 v_u(y); uniform phase.

(c) Lemma E' (replaces Lemma E of p1t_ref; no semigroup theory). Let the coefficients be as in (a), let gamma, sigma be probability measures with finite second moments and int (f - L f) d gamma = int f d sigma for every C^2 f with bounded derivatives up to order 2. Then gamma = sigma R_1 := int_0^inf e^{-t} sigma P_t dt.
Proof. Take lambda > the constant C of (a), g in C_c^inf, f = R_lambda g = int e^{-lambda t} P_t g dt. Then f is C^2 with bounded derivatives up to order 2 and lambda f - L f = g pointwise (differentiate under the integral; L P_t g is dominated by C e^{Ct}(1 + |z|^2)). So gamma(g) = gamma(lambda f - L f) = (lambda - 1) gamma(R_lambda g) + sigma(R_lambda g). The measure mu = sigma R_1 satisfies the same relation by the resolvent identity R_1 = R_lambda + (lambda - 1) R_1 R_lambda. Hence the signed measure d = gamma - mu satisfies d = (lambda - 1) d R_lambda on C_c^inf, so as measures, and ||d R_lambda|| <= ||d||/lambda gives ||d|| <= ((lambda - 1)/lambda) ||d||, so d = 0. QED.
Consequence: for every eps > 0 the smoothed kill-and-restart chain (birth from sigma_eps, run for an independent Exp(1) time) has output Z exactly standard Gaussian.

(d) Labels and masses. Label the birth by the in-plane rule of Theorem TP applied to y. The label depends on (u, y) only, so P(A = a) = p_a exactly for every eps.

(e) Second moments. With E_eps(z) = sum_u pi_u v_u (delta_u/(X_u + delta_u)) P_u >= 0: L_eps(zz^dag) = L(zz^dag) - E_eps(z), and the births have S_a^eps = S_a + T_a^eps with T_a^eps = sum_k pi_ak E_plane[v r_a m_1(eps^2 v)] P_{u_ak} >= 0, m_1(delta) = mean of h_delta <= delta(2 + log(1 + 1/delta)). Dynkin's formula for the quadratic f (moments are finite and the output is Gaussian, so everything is integrable) gives
Lambda(M_a^eps) = S_a + T_a^eps - E_a^eps, 0 <= E_a^eps = E[1_{A=a} E_eps(Z)] <= E_gamma[E_eps],
where Lambda is the invertible map of Sec. 1 and Lambda(p_a[(7/12) I + (5/4) P_a]) = S_a. By dominated convergence tr E_gamma[E_eps] -> 0 (integrand <= sum pi_u v_u, pointwise limit 0 off the planes) and T_a^eps -> 0. So M_a^eps -> p_a[(7/12) I + (5/4) P_a]. FLOAT (smooth_bound.py): tr E_gamma[E_eps] = 0.224, 0.048, 0.0078, 0.0011 at eps^2 = 0.1, 0.01, 0.001, 0.0001, the same on ONB, tetra4, Haar n = 7.

(f) Closure. By Lemma I each eps gives a response q_eps(a|lambda) = E[r 1{A=a} | lambda]/3 in [0,1], summing to 1, with int |lambda><lambda| q_eps = M_a^eps/3. The set of such responses is weak-* compact (Banach-Alaoglu, L^1(Haar) separable), the moment map is weak-* continuous, so a limit point q has int |lambda><lambda| q(a|lambda) dHaar = p_a[(7/36) I + (5/12) P_a] exactly. This is the model at t = 5/12 for the given POVM.

FLOAT check of the repaired construction itself (tp_sim2.c: my smoothed chain with interior births, exact sub-flows from the implicit solution of the X-equation; tetra4): eps^2 = 0.01: Gaussian by the moment, histogram and characteristic-function tests, masses on target, t = 0.41495 +- 0.0006 (1e6 particles, hmax 0.1) and 0.41595 +- 0.0007 (7.5e5 particles, hmax 0.025), i.e. slightly below 5/12 as (e) predicts; eps^2 = 0.001: t = 0.41651 +- 0.0006 (1e6 particles). In the first run one phase histogram has p = 0.001 and one sine characteristic value is 3.6 standard errors out, both for the direction phi_0. These two statistics carry no signal for any chain of this kind, because births and dynamics are invariant under z -> e^{i theta} z, so I read them as one fluctuation; they are absent in the second run (smallest phase p 0.028, largest characteristic z 1.6).

## 4. Independent simulation of the singular chain (FLOAT)

Integrator (tp_sim.c, my own; nothing Euler): Strang splitting over the pair normals, in which every sub-flow L_u is integrated exactly in time. Under L_u alone, X_u follows the linear ODE exactly, X_1 = v/kappa + (X_0 - v/kappa) E, E = exp(-kappa pi_u tau), and the phase gets an exact Gaussian increment of variance ln(X_1/(X_0 E)); from X_0 = 0 the variance is infinite, i.e. the phase is uniform, which is the entrance law. The Exp(1) lifetime is hit exactly (step = T/ceil(T/hmax), first step graded h/16, h/16, h/8, h/4, h/2). Births are sampled exactly (mixture of the plain plane Gaussian and the two size-biased ones). 5e6 particles per run, 20 independent chunks, xoshiro256**.

Statistics per run: label masses; E[ZZ^dag], E[ZZ^T]; the full fourth-moment tensor (81 entries against delta delta + delta delta); chi-square of |z|^2 against Gamma(3) (50 bins); for every frame vector, every pair normal and 5 random directions d: chi-square of |<d,z>|^2 against Exp(1) (40 bins), of the phase (16 bins), and the counts of |<d,z>|^2 < 1e-3 and < 1e-2; characteristic function at 11 vectors k (|k| = 1, 2, 3, a frame vector, a pair normal); the 9 real entries of E[ZZ^dag | A = a] against the iso target and against my own closed-form solve; E[X_A] and t = (E[X_A] - 1)/2.

| frame | hmax | E[X_A] (target 1.83333) | t | masses, max z | max abs(E ZZ^dag - I) | 4th moments max z | r-hist p | Exp-hist min p (probes) | cond. entries max z |
|---|---|---|---|---|---|---|---|---|---|
| ONB | 0.05 | 1.83400 +- 0.00052 | 0.41700 | 0.2 | 0.0006 | 2.3 | 0.46 | 0.12 (11) | 1.9 |
| tetra4 | 0.1 | 1.83403 +- 0.00056 | 0.41701 | 1.6 | 0.0009 | 2.1 | 0.49 | 0.009 (15) | 2.8 |
| tetra4 | 0.05 | 1.83234 +- 0.00056 | 0.41617 | 2.8 | 0.0007 | 1.8 | 0.30 | 0.058 (15) | 2.7 |
| tetra4 | 0.025 | 1.83288 +- 0.00056 | 0.41644 | 3.1 | 0.0009 | 2.0 | 0.95 | 0.014 (15) | 2.4 |
| tetra4 | 0.0125 | 1.83283 +- 0.00056 | 0.41641 | 2.1 | 0.0009 | 2.7 | 0.90 | 0.044 (15) | 2.4 |
| split ONB 2 deg | 0.1 | 1.83432 +- 0.00052 | 0.41716 | 1.9 | 0.0007 | 1.7 | 0.64 | 0.082 (15) | 2.1 |
| split ONB 2 deg | 0.05 | 1.83276 +- 0.00052 | 0.41638 | 0.7 | 0.0006 | 1.4 | 0.90 | 0.079 (15) | 2.2 |
| Haar n=4 | 0.1 | 1.83321 +- 0.00055 | 0.41661 | 0.8 | 0.0006 | 1.7 | 0.52 | 0.026 (15) | 2.1 |
| Haar n=4 | 0.05 | 1.83336 +- 0.00055 | 0.41668 | 1.5 | 0.0005 | 2.9 | 0.86 | 0.002 (15) | 1.9 |
| Haar n=4 | 0.0125 | 1.83344 +- 0.00055 | 0.41672 | 1.4 | 0.0008 | 2.2 | 0.68 | 0.025 (15) | 2.0 |
| Haar n=7 | 0.05 | 1.83396 +- 0.00058 | 0.41698 | 0.9 | 0.0007 | 2.8 | 0.36 | 0.008 (33) | 3.2 |
| SIC9 | 0.05 | 1.83288 +- 0.00060 | 0.41644 | 1.3 | 0.0007 | 1.9 | 0.74 | 0.067 (50) | 2.4 |

(All figures, including the remaining statistics, are in sim_table.txt and sim_summary.json.)

- Pooled over the 12 runs (6.0e7 particles): E[X_A] = 1.83333 +- 0.00016, t = 0.41667 +- 0.00008 (5/12 = 0.41667). Per frame: tetra4 0.41651 +- 0.00014 (four step sizes, no trend), Haar n = 4 0.41667 +- 0.00016 (three step sizes), split 2 deg 0.41677 +- 0.00018.
- Conditional second moments: about 500 entry tests in the theorem runs, largest |z| 3.2 (Haar n = 7), chi-square per label (9 entries) between 2.9 and 18.9.
- Gaussianity: no signal in second moments, pseudo-covariance, fourth-moment tensor, |z|^2 histogram, Exp histograms (smallest p 0.002 among about 230 histograms), phase histograms, characteristic functions (largest |z| 3.1 among 264).
- One artefact, understood and belonging to MY integrator, not to the chain: the count of |<u,z>|^2 < 1e-3 on pair normals is off by up to -26% / +15% at hmax = 0.05, in the order in which the splitting visits the pairs (the normal kicked last cannot be below about pi v h/2). It shrinks with the step: tetra4 worst ratios 0.909 / 1.118 (h = 0.1), 0.889 / 1.087 (0.05), 0.893 / 1.045 (0.025), 0.951 / 1.022 (0.0125); Haar n = 4 0.906 / 1.193 (0.1), 0.865 / 1.109 (0.05), 0.953 / 1.020 (0.0125). The counts below 1e-2 are within 1% at h <= 0.025, and frame vectors and random directions never show it (smallx.log). So the law near the singular planes converges to the Gaussian one as the step goes to 0.
- Masses: the largest z is 3.1 (tetra4, h = 0.025); pooled over the Haar n = 4 runs available at the time (1.3e7 particles) label 0 was high by 0.15% (z = 3.1). Labels are fixed at birth, so I tested the birth sampler alone: 9e7 births on Haar n = 4 give ratios 0.99974, 0.99998, 1.00007, 1.00025 (largest z 1.4), an independent numpy sampler (2e7) gives largest z 0.5, and 300 consecutive-seed chunks show unit variance and no serial correlation. P(A = a) = p_a is also an exact identity (Sec. 2). I read the 3.1 as chance among about 60 label tests, and report it.

Negative controls (5e6 particles each, hmax 0.05):

| control | effect |
|---|---|
| hard label rule alpha = 1 (Haar n=4) | still Gaussian (all tests pass); iso form broken: E[X_A] = 1.85470 (39 standard errors), entries up to 45 standard errors off the target, and within 2.1 standard errors of my closed-form prediction for the hard rule |
| hard label rule (tetra4) | still Gaussian; E[X_A] = 1.86097, t = 0.43048 (49 standard errors), closed form matched within 2.2 |
| kick constant c0 0.25 -> 0.35, births unchanged (Haar n=4) | Gaussianity destroyed: E[ZZ^dag] off by 0.034, fourth moments 77 standard errors, characteristic function 62 |
| kick tilt a 0.375 -> 0.30, births unchanged (Haar n=4) | Gaussianity destroyed: E[ZZ^dag] off by 0.048, fourth moments 165 standard errors, iso entries 125 |

So the test bench separates a wrong constant from the right one by tens of standard errors, in both the Gaussian and the iso direction.

## 5. Reduction to all POVMs (HAND)

- Lemma I as used: Z = sqrt(r) lambda with lambda Haar and r ~ Gamma(3) independent; q(a|lambda) = E[r 1{A=a} | lambda]/3 sums to E[r | lambda]/3 = 1 because Z is exactly Gaussian; int |lambda><lambda| q = E[ZZ^dag 1{A=a}]/3 = p_a[(1-t) I/3 + t P_a] with t = 5/12, (1-t)/3 = 7/36. Correct.
- Convention. For M_a = 3 p_a P_a the assemblage of rho_t = t Phi+ + (1-t) I/9 is p_a[(1-t) I/3 + t P_a^T]. Apply the construction to the conjugate frame, which is again tight with the same weights. The parent (Haar on pure states) does not depend on the POVM. Correct.
- t < 5/12: mix the response with the blind one tr(M_a)/3. Correct.
- Non-rank-one, finitely many outcomes: spectral refinement into rank-one elements (possibly repeated or parallel vectors, which the construction allows), then coarse-grain the response; the assemblage is linear. Correct.
- Continuous outcomes (not in RESULT.md). Every POVM on a measurable space is a post-processing of a rank-one POVM given by a probability measure nu on CP^2 with int P_phi d nu = I/3. Partition CP^2 into finitely many cells of small diameter, apply the finite theorem to the coarse-grained POVM, spread the response over each cell with nu( . | cell), and take a weak limit of the joint probability measures on (sphere) x CP^2 (compact; the lambda-marginal stays Haar). Testing against continuous functions of phi shows that the disintegration of the limit is a response kernel with the right assemblage for every Borel set. Standard; should be written in the paper.

## 6. Errata list

1. (E1) State the theorem as the existence of the response for every tight frame, proved through the smoothed chains. The singular chain is not well defined by its SDE alone (non-uniqueness at w_u = 0; needs the entrance rule) and its exact Gaussianity is not proved.
2. (E2) The smoothing must be delta_u = eps^2 v_u (or any choice that keeps the coefficients globally Lipschitz); with a constant eps^2 the cited step does not apply. Lemma E of p1t_ref must be replaced by Lemma E' (unbounded noise coefficient).
3. (E3) Continuous outcomes: write the closure (Sec. 5).
4. RESULT.md Sec. 3, "the repaired step 5 of Theorem T applies": false as written (see 2). "Away from birth the process does not return to w_u = 0": not shown, and not needed after the repair.
5. The masses of the smoothed chain are exactly p_a, not only in the limit; only the second moments need eps -> 0.
6. The family kappa in (3/4, 12/11] is confirmed at the level of the moment algebra (exact) and of the formal identity; the closure is written only for c2 = 0. With c2 > 0 the smoothed source is sum pi_u delta[(v - c2)/(X+delta) + v/(X+delta)^2], whose positivity needs a line of argument for kappa > 1. Not needed for the result.
7. Evidence table of RESULT.md: the Euler runs resolve t to about 0.0005; the author's remark about a possible small Euler bias is consistent with my runs, which show no step dependence in t (0.41701, 0.41617, 0.41644, 0.41641 on tetra4 for h = 0.1 to 0.0125).
8. General dimension, Arb: nothing is Arb here, and nothing needs to be: the moment part is exact rational, the rest is analysis.

## 7. Not checked

- Lemma I itself beyond the three lines in Sec. 5 (it was refereed before).
- The textbook statements used in Sec. 3(a) (differentiable flows, moment bounds, backward equation for coefficients with bounded derivatives) were used from memory, not checked against a book.
- Sections 5 to 7 of RESULT.md (Lemma K+, sharpening stage, coarse-parent class, triple kernels): not refereed; they are not needed for Theorem TP.
- The author's scripts and simulations were not rerun.

## 8. Files (all in /home/claude/work3/tp_ref/, about 5 MB)

- exact.py, exact.log; exact_qi.py, exact_qi.log: exact moment checks. Run exact.py with the frame names as arguments (python3 exact.py ONB tetra4 SIC9 P_e split two); its Cayley part does not get through the sympy simplifier (exact_cayley.log, a tool problem, not a counterexample) and is superseded by exact_qi.py.
- gen1d.py, gen1d.log: one-plane adjoint identity with boundary term, singular and smoothed. genmc.py, genmc.jsonl, genmc_summary.txt, genmc_sum.py: full identity by Monte Carlo without time step. smooth_bound.py: size of the smoothing term.
- tp_sim.c (singular chain, exact-kick Strang splitting), tp_sim2.c (same plus my smoothed chain), mkframes.py, frames/, mkjobs.py, jobs.txt, worker.sh, worker_r.sh, worker_s.sh, launch.sh (resumable queue; rerun launch.sh after a restart), out/ (one file per 2.5e5-particle chunk), analyze.py, sim_summary.json, sim_table.txt, smallx.py, smallx.log.
- No tool call was denied. No Chrome, no paid run, no web access.
