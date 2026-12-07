# iso_tri31: a candidate general construction at t = 5/12 (tilted pair-normal chain), plus the two openings

Fable, 7 Dec 2026, machine clock 02:31 to about 04:32 (machine restarts at about 03:03, 03:23 and 03:52, one session interruption at about 03:46; all jobs resume from jsonl files). NOT refereed.
Labels: HAND = derived by hand in this session; FLOAT = float64 quadrature / LP / Monte Carlo; DET = deterministic float64 check to rounding error. Nothing here is ARB.
Read-only inputs: PAPER-READY-STATE.md secs 0-1, 5bh-5bm; iso_gen29, iso_fix30 (results); iso_mart28/frames.py. All output is in /home/claude/work3/iso_tri31/.

## 0. Verdict

- A CANDIDATE GENERAL PROOF of the 5/12 threshold was found (Sec. 1-3). It is one explicit, universal, non-negative-by-construction recipe (the "tilted pair-normal chain", Theorem TP) for every rank-one qutrit POVM. Its output is claimed to be exactly Gaussian with P(A = a) = p_a and E[Z Z^dag | A = a] = (7/12) I + (5/4) P_a for every tight frame.
- Status of the evidence:
  - The second-moment part is a complete hand computation, and it is confirmed deterministically to 1e-14 on 8 frames (birth moments by direct quadrature, then the stationarity equation) and to 1e-15 on 37 frames (closed form).
  - Exact Gaussianity rests on a formal generator identity (HAND), confirmed by Monte Carlo without any time step (48 + 48 tests, largest |z| 2.8) and by direct simulation of the chain on tetra4, Haar n = 4, 5, P_e+trine, split ONB 10 deg (Gaussian by KS, masses within 1%, all conditional second moments within 3 standard errors of the target).
  - One step is NOT rigorous yet: passing from the generator identity to "the Gaussian is the occupation law of the kill-and-restart process" for a diffusion whose tangential noise direction is singular on the planes w_u = 0. A repair route is given in Sec. 3 (smoothed chain with non-negative interior births, then weak-* closedness). This is the same kind of gap the referee found and repaired for Theorem T (p1t_ref).
- It is an opening-1 object: an ONB-hard exact chain whose last stage is neither Zhang-Chen nor in the classes of Theorems B, C, Lemma K. The kick variance on a pair normal depends on the state through the in-plane coordinates X_j + X_k of that pair. That makes the second-moment generator contain -a D(M) (the missing negative F-coefficient), and the tightness identity sum_k p_k C_jk = (I - P_j)/3 keeps the bookkeeping linear and frame-universal.
- Under the user's rule (no write-up unless we get it): this needs an independent referee before anyone calls it a theorem. I recommend refereeing Sec. 1-3 first, and nothing else in this file matters until that is done.
- Other results of the session (Sec. 5-7): Lemma K+ (what any blind Markov stage can and cannot do to the F-coefficient), the simpler "sharpening stage" (exact, tetra4 0.4260, simulated), the Renner-type coarse-parent class (a fixed 216- or 384-cell coarse-graining of the Haar parent plus one adapted unitary reaches 5/12 or more on every frame tested), and opening 2 (triple kernels): no Theorem-S analogue exists at the level "normalised, non-negative, ONB-hard", and the finite LP I built cannot decide the moment question (it does not even detect Theorem S).

## 1. Theorem TP (candidate). HAND + DET + FLOAT

Setting as in iso_gen29: tight frame sum_a p_a P_a = I/3, sum p_a = 1, c_jk = |<phi_j, phi_k>|^2, z in C^3, X_j = |<phi_j, z>|^2, D(M) = sum_j p_j P_j M P_j, F_a = D(P_a) = sum_k p_k c_ak P_k.
For an unordered pair {j,k} with c_jk < 1: u_jk = unit normal of span(phi_j, phi_k), C_jk = (1 - c_jk) P_{u_jk}, weight pi_jk = 3 p_j p_k (1 - c_jk). The weights sum to 1 and sum pi_jk P_{u_jk} = I/3.

Construction (simplest instance kappa = 3/4, a = 3/8):
1. Birth. Draw a pair {j,k} with probability pi_jk. Draw y in the plane span(phi_j, phi_k) with density 1/4 + (3/8)(X_j + X_k) with respect to the standard complex Gaussian of that plane (total mass 1/4 + 3/4 = 1). Label: the vector with the larger of X_j(y), X_k(y) with probability (1 + sqrt(1 - c_jk))/2, the other one otherwise.
2. Evolution. For an independent Exp(1) time run the diffusion in which every pair normal u = u_jk acts on w_u = <u, z> with drift -(3/8) pi_jk w_u and with real tangential noise (direction i w_u/|w_u|) of variance rate pi_jk v_jk(z), where v_jk(z) = 1/4 + (3/8)(X_j(z) + X_k(z)). The label does not change.
3. Output (A, Z) = (label, state at the end).

Claim. For every tight frame: Z is a standard complex Gaussian, P(A = a) = p_a, and E[Z Z^dag | A = a] = (7/12) I + (5/4) P_a. By the Lemma-I reduction (as used for Theorem T) this is a Haar-parent LHS model for the POVM at t = 5/12; non-rank-one POVMs follow by refinement, t < 5/12 by blind relabelling.

Family. The same holds for kappa in [3/4, 12/11], a = (3 + kappa)/10, c2 = (kappa - 2a)/3, c0 = 1 - 2(kappa + a)/3, v_jk = c0 + c2 |z|^2 + a (X_j + X_k), birth density c0 + c2 |y|^2 + a (X_j + X_k), same label rule. kappa = 1 gives a = 2/5, c0 = c2 = 1/15 (this instance was simulated most).

## 2. Proof of the moment and mass statements, given stationarity (HAND, DET)

Notation for the general family: g' = c0 + 3 c2 + 3a = 1 + kappa/3 + a/3.

(I) Second-moment generator. A kick on u contributes -(kappa/2) pi_u (P_u M + M P_u) + pi_u v_u P_u to L(z z^dag), M = z z^dag (the noise is a martingale, so there are no cross terms). Summing:
sum_{j<k} pi_jk (X_j + X_k) P_{u_jk} = (3/2) sum_{j,k} p_j p_k (X_j + X_k) C_jk = 3 sum_j p_j X_j sum_k p_k C_jk.
C_jk = (1 - c_jk) I - P_j - P_k + P_j P_k + P_k P_j is bi-affine, so sum_k p_k C_jk = (I - P_j)/3 (DET 1e-16). Hence
L(M) = -(kappa/3) M + (c0 + (c2 + a) tr M) I/3 - a D(M).
The frame enters only through D, with a NEGATIVE coefficient.

(II) Births. In the plane of {j,k} write y y^dag = R (Q + m.sigma)/2, R = |y|^2 (Gamma(2) under the plane Gaussian, E R = 2, E R^2 = 6), m uniform on the Bloch sphere. With n = contest axis and e = bisector axis: X_j - X_k = R sqrt(1-c) m.n, X_j + X_k = R (1 + sqrt(c) m.e), n.sigma = (P_j - P_k)/sqrt(1-c), sqrt(c) e.sigma = P_j + P_k - Q. With label rule r_j = (1 + alpha sgn(m.n))/2:
- mass of j from this plane = (c0 + 2 c2 + 2a)/2 = 1/2, so P(A = a) = sum_k pi_ak / 2 = p_a.
- second moment of j from this plane = g' [Q/2 + alpha (P_j - P_k)/(4 sqrt(1-c))] + (a/2)(P_j + P_k - Q).
Summing over partners with (1-c) Q_ak = P_a + P_k - P_a P_k - P_k P_a:
S_a / p_a = (g'/2) I + (g'/2 + a/2) P_a + (3 g'/4) sum_k p_k w(c_ak) (P_a - P_k) - (3a/2) F_a, w(c) = alpha(c) sqrt(1 - c).

(III) Stationarity for one label (kill rate 1, label fixed): M_a - L(M_a) = S_a, i.e.
(1 + kappa/3) M_a + a D(M_a) - (c0 p_a + (c2 + a) tr M_a) I/3 = S_a.
The map on the left is invertible (trace part gives tr M_a = tr S_a + c0 p_a = 3 p_a; on the rest it is at least 1 + kappa/3).

(IV) Matching. Insert M_a = p_a[(7/12) I + (5/4) P_a] and w(c) = 1 - w1 c. The F_a terms agree iff (5/4) a = (3 g'/4) w1 - 3a/2, i.e. w1 = 11a/(3 + kappa + a). The P_a and I terms then agree identically. The in-plane rule needs |alpha| <= 1 for all c in [0,1), i.e. |1 - w1 c| <= sqrt(1 - c), which forces w1 = 1 (endpoint c -> 1), i.e. a = (3 + kappa)/10 and alpha = sqrt(1 - c). Kick variances need c0 >= 0 and c2 >= 0: kappa + a <= 3/2 and kappa >= 2a, i.e. kappa in [3/4, 12/11].
Explicit check for kappa = 3/4, a = 3/8 (g' = 11/8): both sides equal p_a[(11/32) I + (25/16) P_a + (15/32) F_a].

So the model is tight in two places at once: w1 = 1 is forced by nearly parallel pairs, and the window for kappa is short. On an ONB the rule is the hard argmax (alpha = 1, and the flow dX_i/dt = (1/3)(c0 + (c2 + a) r - (a + kappa) X_i) preserves order), as ONB rigidity requires.

## 3. Exact Gaussianity: the formal argument and the gap (HAND, FLOAT)

Formal argument. For the kick on u, in polar coordinates of w_u with y = Q_u z fixed, the generator is pi_u [(v_u - kappa X_u) d/dX_u + (v_u/(2 X_u)) d^2/dtheta^2]; v_u does not depend on theta, and X_j, X_k do not depend on w_u because phi_j, phi_k are orthogonal to u. Integrating by parts against e^{-X_u}:
E_gamma[L_u f] = pi_u { - E_plane[v_u(0, y) f(y)] + E_gamma[f (v_u - dv_u/dX_u + kappa (1 - X_u))] }.
With sum_u pi_u (X_j + X_k) = 2|z|^2/3 and sum_u pi_u X_u = |z|^2/3 the interior source is
B = (1 - c0 + c2 - kappa) - (c2 + 2a/3 - kappa/3) |z|^2, which vanishes identically for the stated c0, c2.
So E_gamma[f - L f] = sigma(f), sigma = the plane births of Sec. 1 (non-negative, mass 1). If gamma = sigma R_1 follows, Z is exactly Gaussian.

Gap (to referee). gamma = sigma R_1 needs either a regular solution of f - L f = g in the class where the integration by parts is valid, or a uniqueness theorem for the stationary equation. The tangential direction i w_u/|w_u| is discontinuous at w_u = 0, and v grows quadratically. Away from birth the process does not return to w_u = 0 (own outward drift pi_u v_u >= pi_u c0 > 0 plus non-degenerate cross noise, as in Lemma L of iso_fix30), so the SDE itself is fine; the missing piece is the core/uniqueness statement.

Repair route (HAND sketch, not written out). Replace the direction by i w_u / sqrt(|w_u|^2 + eps^2) (smooth, still a martingale kick). For the instance c2 = 0 the source becomes
B_eps = sum_u pi_u v_u eps^2 [1/(X_u + eps^2) + 1/(X_u + eps^2)^2] >= 0,
an interior birth density of total mass 1 concentrated within eps^2 of the pair planes, with no boundary births. Coefficients are smooth with bounded derivatives of sqrt(v) and v >= 1/4, so the repaired step 5 of Theorem T (p1t_ref) applies and gives an exactly Gaussian model for each eps. Its second-moment bookkeeping differs from (I) by terms bounded by v eps^2/(X_u + eps^2), which vanish as eps -> 0 by dominated convergence, and births within eps^2 of a plane are labelled by the in-plane rule of their projection. So t_eps -> 5/12 with masses -> p_a, and weak-* closedness of the response set gives an exact model at 5/12. Each of these three sentences needs to be checked.

## 4. Checks (DET, FLOAT)

| check | what it tests | result | file |
|---|---|---|---|
| sum_k p_k C_jk = (I - P_j)/3 | (I) | 1e-16 on 3 frames | birth_check.py |
| births by Gauss-Legendre quadrature on each pair plane, then the stationarity equation with the 5/12 target | (II), (III), (IV), masses, independent of my integrals | residual / p_a <= 9.4e-15, mass error <= 4.4e-15; 8 frames (ONB, tetra4, P_e+trine, split 5 and 40 deg, Haar n = 5, 6, near-ONB n = 5), (kappa, a) = (3/4, 3/8) and (1, 2/5) | birth_quad.py, birth_quad.log |
| closed form solved for M_a | (III), (IV) | equals target to 8.9e-16 on 37 frames (ONB, SIC9, tetra4, ico6, P_e+trine, split 2/5/10/40 deg, Haar n = 4..20, near-ONB) | tilt_pred.py |
| E_gamma[f - L f] = sigma(f), no time step, f = q^2, exp(-q), q exp(-q/2), q with q = z^dag H z, random H | Gaussian stationarity identity (Sec. 3) | 6 frames x 2 seeds x 4 functions, two parameter instances (1e6 and 1.5e6 samples): largest abs z-score 2.8 and 1.8 | check_gen.py, check_gen.jsonl |
| direct Euler simulation, dt = 0.004 (one run 0.002), 3e5 to 4e5 particles | everything | see table below | tilt_sim.py, tilt_sim.jsonl |
| negative control | sensitivity | version 1 of the simulator froze the own kick on frames with exact zeros; Gaussianity failed at once (E zz^dag off by 0.11, KS p = 0) | tilt_sim_v1_buggy_zero_phase.jsonl |

Simulation table (own = <phi_a| E[ZZ^dag | a] |phi_a>, target 11/6 = 1.8333; for comparison the plain Zhang-Chen pair flags give 1.7778 (soft) and 1.8047 (hard) on tetra4). "max z" is the largest z-score over the 9 real entries of E[ZZ^dag 1_a] against the target, per label.

| frame | (kappa, a), dt, seed | max abs(E ZZ^dag - I) | smallest KS p (7 tests) | mass ratio | own values | largest abs z of own | max z over entries |
|---|---|---|---|---|---|---|---|
| tetra4 | (1, 0.4), 0.004, s0 (v1 simulator, generic frame unaffected) | 0.0030 | 0.25 | 0.994 to 1.004 | 1.825 to 1.847 | 3.0 | - |
| tetra4 | (1, 0.4), 0.004, s1 | 0.0013 | 0.22 | 0.996 to 1.002 | 1.826 to 1.841 | 1.8 | 1.6 |
| Haar n=5 | (1, 0.4), 0.004, s1 | 0.0016 | 0.12 | 0.995 to 1.007 | 1.826 to 1.844 | 2.0 | - |
| Haar n=5 | (1, 0.4), 0.002, s3 | 0.0028 | 0.03 | 0.994 to 1.004 | 1.826 to 1.835 | 1.7 | - |
| Haar n=5 | (0.75, 0.375), 0.004, s1 | 0.0027 | 0.06 | 0.995 to 1.008 | 1.825 to 1.849 | 2.2 | 2.0 |
| Haar n=5 (seed-1 frame) | (1, 0.4), 0.004, s2 | 0.0030 | 0.08 | 0.993 to 1.002 | 1.823 to 1.845 | 2.9 | 2.9 |
| Haar n=4 | (1, 0.4), 0.004, s1 | 0.0021 | 0.08 | 0.995 to 1.005 | 1.826 to 1.843 | 2.7 | 2.2 |
| P_e+trine | (1, 0.4), 0.004, s1 (two runs) | 0.0023, 0.0016 | 0.39, 0.24 | 0.998 to 1.001 | 1.826 to 1.836 | 1.4 | 2.1 |
| ONB split 10 deg | (1, 0.4), 0.004, s1 (two runs) | 0.0014, 0.0018 | 0.17, 0.15 | 0.995 to 1.004 | 1.828 to 1.841 | 1.6 | - |

| Haar n=6 | (1, 0.4), 0.004, s1 | 0.0022 | 0.32 | 0.996 to 1.003 | 1.831 to 1.839 | 1.3 | 2.5 |
| Haar n=6 (seed-2 frame) | (1, 0.4), 0.004, s2 | 0.0034 | 0.06 | 0.994 to 1.007 | 1.827 to 1.854 | 3.2 | 2.2 |
| Haar n=4 (seed-2 frame) | (1, 0.4), 0.004, s2 | 0.0022 | 0.11 | 0.997 to 1.001 | 1.831 to 1.843 | 2.7 | 1.8 |
| ico6 | (1, 0.4), 0.004, s1 | 0.0015 | 0.19 | 0.995 to 1.006 | 1.828 to 1.844 | 2.1 | 2.9 |
| CONTROL Haar n=5, hard rule alpha = 1 (not the theorem's rule) | (1, 0.4), 0.004, s1 | 0.0016 | 0.12 | 0.994 to 1.007 | 1.838 to 1.906; closed form predicts 1.843 to 1.902 | 2.1 against the closed form, 9.5 against the iso target | 2.3 against the closed form; entries off the iso target by 0.044 |

The control shows that the simulation separates a non-iso model from the target at this sample size, and that the closed form of tilt_pred.py is right in a second regime.
The "z of own" uses the standard error of the mean of X_a given the label only (it ignores the fluctuation of the label count), so it is a little too strict; one value of 3.2 in about 60 label tests is the largest.
Further runs at 4e5 particles (tilt_sim.jsonl): second seeds for Haar n = 4, 5, P_e+trine, split 10 deg, and split 25 deg: all on target (largest entry z-score 2.8). Control tetra4 with the hard rule: own 1.854 to 1.867 against 1.8611 predicted (t = 0.4306), 8.6 standard errors from the iso target. Not run: Haar n = 7, SIC9, split 2 deg, ONB (queue stopped in favour of the high-statistics runs).

Pooling warning. Runs that share a seed share their random stream and are correlated: the mean of E[X_A] over the 19 runs at 4e5 particles is 1.8347, but by seed group it is 1.8336, 1.8366, 1.8306. So those runs resolve E[X_A] to about 0.002 only.

High-statistics runs (instance kappa = 3/4, a = 3/8; 1.5e6 particles each, independent seeds; E[X_A] = label-averaged own value, target 1.83333, standard error per run about 0.0012):

| frame | dt | E[X_A] per run | mean, implied t | smallest KS p | mass ratio | largest entry z, chi-square over 9 entries per label |
|---|---|---|---|---|---|---|
| tetra4 | 0.004 | 1.8326, 1.8335, 1.8325, 1.8320 | 1.83265, t = 0.4163 +- 0.0003 | 0.057 to 0.18 | 0.997 to 1.002 | 2.5; 2.1 to 14.5, one value 26 |
| tetra4 | 0.002 | 1.8336, 1.8339 | 1.83375, t = 0.4169 +- 0.0004 | 0.029, 0.35 | 0.999 to 1.002 | 1.8; 3.1 to 9.1 |
| ONB split 10 deg | 0.004 | 1.8328 (labels 1.8331, 1.8322, 1.8319, 1.8343) | t = 0.4164 +- 0.0006 | 0.005 | 0.999 to 1.000 | 2.3; 2.3 to 13.1 |
| Haar n=4 | 0.004 | 1.8338 (labels 1.8350, 1.8284, 1.8382, 1.8342) | t = 0.4169 +- 0.0006 | 0.12 | 0.997 to 1.002 | 2.2; 6.8 to 14.7 |

So on tetra4 the simulation pins t to 5/12 = 0.41667 within about 0.0005 (the plain Zhang-Chen hard flag is 0.4024, the sharpening stage 0.4260, the hard-rule variant of this chain 0.4306). The dt = 0.004 values sit about one standard error low and the dt = 0.002 values do not, which is what a small Euler bias would look like; the KS p of 0.005 on the split frame (smallest of 56 tests at this sample size, expected smallest about 0.02) may be the same bias or chance. A run at dt = 0.001 would settle it and was not done.
Reading: Monte Carlo resolution is about 0.005 in own value (t to about 0.002 per label, 0.001 per frame). The simulation shows consistency, not exactness; exactness rests on Sec. 2 (DET) and Sec. 3.

## 5. Why the earlier obstructions do not apply, and Lemma K+ (HAND)

- Lemma K+ (positive maximum principle). For any Markov generator L on C^3 and any v orthogonal to z: <v| L(z z^dag)(z) |v> >= 0, because |<v, .>|^2 is non-negative and vanishes at z. If the bookkeeping closes as L(M) = -k M + c (tr M) I + theta D(M) + const, then c |z|^2 |v|^2 + theta <v|D(z z^dag)|v> >= 0 for all orthogonal pairs. So:
  - with c = 0 (no trace-coupled noise) theta >= 0 for every blind stage, jump or diffusion, acting on one, two or three frame directions jointly, linear or not. This extends Lemma K of iso_fix30 to joint kicks, including Gram-block and Cauchy-Binet weighted ones; for random linear maps built from frame projectors the D-coefficient is a sum of squares.
  - theta < 0 is possible only together with noise proportional to |z|^2 I. That is the loophole. Theorem TP uses it: c = (c2 + a)/3, theta = -a.
- Theorem B (class D1) fixes the kick variance as a function of |z|^2 only; Theorem C treats autonomous per-coordinate flows; Lemma K assumes the kick law depends on z through w_j only. The TP kick variance depends on the two in-plane coordinates of the pair. The tetra4 ceiling (1 + sqrt 2)/6 is for a Zhang-Chen last stage.
- Lemma L and Theorem S are about signed rules. Here every ingredient is a probability (birth density, in-plane rule with alpha in [0,1], kick variance), so there is nothing to repair.
- Profile language: the births have profile 1 - c (the same as flag F2) but also the term -(3a/2) F_a from the tilt, and the stage adds +a D on the left of the stationarity equation; together they turn 1 - c into the constant profile 1.

Sharpening stage (the first version found; HAND, FLOAT). For any tight kick ensemble U: variance v_u = c0 + c2 |z|^2 - th X_u, c2 = (kappa + th)/3, c0 = 1 - (2/3)(kappa + th), th <= kappa/2, kappa + th <= 3/2, births on the planes tilted by c0 + c2 R. Then M_a = g (1 + kappa/3 + th D_U)^{-1} M_a^{ZC}, g = 1 + (kappa + th)/3, where M^{ZC} is the plain Zhang-Chen final-stage model with the same plane rule.
- tetra4, hard pair flag, pair-normal ensemble, (kappa, th) = (1, 1/2): beta = 1.2071 x 18/17 = 1.2781, t = 0.4260. Simulation (2e5 particles): Gaussian, own 1.855, 1.859, 1.841, 1.862 against 1.8521 predicted and 1.8047 without the stage (sharp_sim.py).
- Per-frame LP with free in-plane responses (fs_lp.py, pair-normal ensemble, Bloch grid 24 x 48, on which the exact 5/12 reads 0.41701): plain Zhang-Chen -> sharpened: tetra4 0.40255 -> 0.42622, Haar n=4 0.40956 -> 0.42229, Haar n=5 0.4164 -> 0.42666, Haar n=6 (grid 16 x 32, 5/12 reads 0.41742) 0.42449 -> 0.44599; P_e+trine and split 2, 5, 10 deg sit exactly on the 5/12 level in both. Frame-vector ensemble on tetra4: 0.39976 -> 0.41513.
- It is not universal: D_U for pair normals is a determinantal three-body operator that pair births cannot cancel, and for frame-vector kicks the births on frame hyperplanes are too soft (F-coefficient 9/4). The TP stage is the version in which pair-normal kicks produce the two-body operator D.

## 6. Opening 2: signed triple kernels (HAND, FLOAT)

- No Theorem-S analogue at the level "normalised, non-negative, ONB-hard": q(a|lambda) = p_a sum_{k,l} p_k p_l (27/2) |det(phi_a, phi_k, phi_l)|^2 r(lambda; a | k, l), with r any covariant three-way contest that is the argmax on orthonormal triples, is such a kernel (class T3 of iso_gen29). The mechanism of Theorem S (the same function of the configuration appears as an ONB partner and as a P_e (+) N partner) has no counterpart: at first order around an ONB the constraint on sum_k rho(lambda; e_a, e_k, psi) is only "above a tight-null affine function, with equality at the basis vectors", and psi is generic.
- Moment structure (polarisation, as in step 1 of Theorem S): m(a,k,l) = E[lambda lambda^dag rho] must have the form T_a + A_{a,k}[P_l - I/3] + A_{a,l}[P_k - I/3] with covariant superoperator-valued A. So the question is whether the sign freedom plus this compensation can reach the 5/12 moments with a non-negative total. With non-negative per-triple responses the answer is no (T3 LP of iso_gen29: tetra4 0.382).
- LP attempt (poly_sel.py). On the family P_e (+) N with N supported on a regular m-gon of Bloch vectors, a kernel of order r in the frame measure induces a selection of models that is a polynomial of degree r - 1 in the weights; covariance adds nothing there (symmetrise). Result: for r = 2 (pair kernels, impossible by Theorem S) the LP reaches the per-frame benchmark on the hexagon and the octagon (grids 8x4x12 and 8x4x16, value 0.41319 = benchmark). So this tool does not see Theorem S, whose proof needs the continuum of qubit POVMs, and a positive answer for r = 3 would mean nothing. The r = 3 runs were dropped. Inconclusive, recorded as such.
- Given Theorem TP the question is less urgent. Note that TP's response is not a kernel of finite order in the frame measure (it is the posterior of a process), in line with the remark that the Zhang-Chen and Renner responses are not either.

## 7. Renner-type coarse-parent class (FLOAT; new variant, independent of Sec. 1)

Idea from the qubit case (Renner, arXiv:2309.12290, read through a web fetch): the response is constant on the 8 octants of a cube frame adapted to the POVM. Analogue: a FIXED finite coarse-graining {C_s} of the Haar parent on CP^2, cells = (ordering of the three |lambda_i|^2, optionally a sub-triangle) x (k x k boxes of the two relative phases); the frame is rotated by one adapted unitary U; the best post-processing q(a|s) is an LP with n K variables (coarse.py).
- Criterion C1 (c1.py): tau_min = min over phi of the largest tau with I/3 + tau (P_phi - I/3) in the convex hull of the cell means. Needed for the parent to serve an extra outcome of small weight. O6k4 (96 cells): 0.4031 (fails); O6k5, O6k6, O6k8, A3k6, A3k12: exactly 5/12; O24k4 (384 cells): 0.459.
- Results with U optimised (Nelder-Mead from Lowdin bases of frame triples, run_rc.py; values are lower bounds on the class). Design O6k6 (216 cells): ONB, P_e+trine, split 2/5/10/25/40 deg exactly 0.41667; Haar n=4 0.41988 and 0.41689 (two frames); Haar n=5 0.42679; n=6 0.463; n=7 0.46428; n=8 0.48583; n=9 0.52025; tetra4 0.454; ico6 0.52258; SIC9 0.59699. Design O24k4: 12 generic near-ONB frames (n = 4, perturbation 0.05 to 0.4) all between 0.416673 and 0.418138.
- Failures recorded and fixed: O6k4 gave Haar n=4 0.4065, n=5 0.4082 and near-ONB frames 0.378 to 0.416. Reasons: O6k4 fails C1, and Nelder-Mead from the identity did not find the O(eps) rotation. Fix: a design satisfying C1 and the polar-unitary start. After the fix no frame tested is below 5/12.
- P_e (+) N: with cells (argmax, quadrant of the in-plane phase) the problem is exactly Renner's cube problem with the xy-edges shortened by rho = 144 kappa_0/(5 pi) = 0.9524, kappa_0 = int over {x_1 largest} of sqrt(x_1 x_2) = 0.103891 (HAND + FLOAT).
- Structural negatives (HAND): the ramp-plus-pairing post-processing that makes Renner's moments linear cannot be hard on the adapted ONB in d = 3 (it would need a half of an argmax cell on which the mean of the third coordinate is 1/3; the best half gives 5/18). The topological frame lemma has no direct analogue: for the Weyl-Heisenberg orbit (9 cells) the mod-3 Euler class of the reduced regular representation is the degree-8 Dickson invariant, which dies on PU(3)/(Z_3 x Z_3) (recalled from memory, not checked).
- Conjecture RC: for the design O6k6 (or O24k4) every rank-one qutrit POVM at t = 5/12 is a post-processing of a rotated copy of the coarse parent. If Theorem TP stands this is a side remark; if TP falls, RC is the best open route found here (finite certificate per POVM: 8 angles and an n x 216 table).

## 8. Variant table

| # | variant | best value | where and by how much it fails | reason | smallest fix | fix tried, result |
|---|---|---|---|---|---|---|
| R1 | coarse parent O6k4 (96 cells) + adapted U | tetra4 0.4505, Haar n=6 0.441, ico6 0.477, SIC9 0.540, P_e+trine and split ONB exactly 5/12 | Haar n=4 0.4065, n=5 0.4082; near-ONB 0.378 to 0.416 | C1 fails (0.4031); optimiser | finer phase cells; polar start | R2 |
| R2 | coarse parent O6k6 / O24k4 + adapted U, polar starts | all 30 frames tested >= 5/12 (Sec. 7) | none found | - | - | explicit post-processing not found (ramp + pairing impossible, R3) |
| R3 | Renner ramp q = (tr M_a W_s)_+ with paired cells | - | cannot be hard on the adapted ONB | needs mean of third coordinate 1/3 on half an argmax cell, maximum 5/18 | non-ramp post-processing | LP only (R2) |
| T1 | triple kernels: existence of normalised, non-negative, ONB-hard | exists (determinantal) | - | Theorem S mechanism absent | moments | T2 |
| T2 | polynomial-selection LP on P_e (+) m-gon | pair order reaches the benchmark (m = 6, 8) | tool cannot see Theorem S | finite arrangement + grid | continuum of N | not done; question open |
| S1 | blind joint kicks (pairs, triples, Gram blocks), closed bookkeeping without trace-coupled noise | - | theta >= 0 | Lemma K+ | noise proportional to abs(z)^2 I | S2 |
| S2 | sharpening stage v_u = c0 + c2 abs(z)^2 - th X_u, any tight U | tetra4 0.4260 exact (hard pair flag); per-frame LP >= 5/12 on 8 frames | not iso on generic frames with a universal rule | D_U of pair normals is three-body; frame hyperplane births too soft (9/4) | make pair-normal kicks produce the two-body D | S3 |
| S3 | plane-by-plane bi-affine birth ansatz for S2 | unique solution A = 5/36, E = 5/18 with all inequalities tight | net Bloch moment (11/54)(n_j + n_k) in each pair plane | isotropic plane births must be balanced | anisotropic birth tilt, i.e. variance depending on X_j + X_k | S4 |
| S4 | tilted pair-normal chain v_jk = c0 + c2 abs(z)^2 + a (X_j + X_k), alpha = sqrt(1 - c) | exactly 5/12 on every tight frame (Theorem TP) | rigour of gamma = sigma R_1 | singular tangential direction | smoothed chain + closedness (Sec. 3) | sketched, not written |
| S5 | S4 with Haar-direction or frame-vector kicks mixed in | - | births on those planes are soft; loses more than it gains | - | - | - |

## 9. Odds (agent), caveats, what a referee should do

Odds:
- Moment and mass statement of Theorem TP given exact stationarity (Sec. 2): 98% (hand algebra, two deterministic checks that do not share code with the derivation).
- Formal generator identity E_gamma[f - L f] = sigma(f) for smooth f: 95% (hand computation, Monte Carlo without time step, 96 tests).
- The chain's output is exactly Gaussian, i.e. the gap of Sec. 3 closes (directly or through the smoothed chain): 85%.
- Theorem TP is a correct theorem, hence the two-qutrit isotropic state is unsteerable for all POVMs exactly up to t = 5/12: 80%. The main risk is an error I cannot see from inside (this is one session, one author, under an hour from first formula to this file), not a specific known weakness.
- Lemma K+: 95%. Sharpening identity and the tetra4 value 0.4260: 93%.
- Conjecture RC for O6k6: 60% (30 frames; the adversary was a random sample, not a search).

Caveats:
- Nothing is ARB and nothing is refereed. The Euler simulation has time-step bias of unknown size (dt = 0.004 and 0.002 agree within noise) and resolves t only to about 0.001 per frame.
- The simulator needs a uniform random phase when w_u is exactly 0 (entrance law); without it frames with exact zeros fail visibly. That is a property of the simulation, but it marks the place where the rigorous argument needs care (Sec. 3).
- The closedness step uses weak-* compactness of responses, as elsewhere in the project; continuous-outcome POVMs are not written out.
- General dimension d was not examined.
- Renner's construction and the Hausel-Makai-Szucs step were read through a web fetch summary, not the raw paper. The Dickson-invariant remark is from memory.
- coarse.py values are lower bounds from a local optimiser; LP grids in fs_lp.py are optimistic by about 0.0004 to 0.0008 (calibrated on ONB).
- Machine restarts at about 03:03, 03:23 and 03:52 and one session interruption at about 03:46; the interrupted jobs (poly_sel, part of run_rc for O24k4, part of fs_lp) were not all finished and only finished records are quoted. No tool call was denied. No Chrome, no paid run. Web access: two fetches of arXiv:2309.12290 and one search.

Referee list, in order:
1. Re-derive (I)-(IV) of Sec. 2 independently; rerun birth_quad.py and tilt_pred.py.
2. Re-derive the adjoint identity of Sec. 3, including the boundary term at X_u = 0 and coplanar triples (several pairs sharing one normal).
3. Close the gap: either a core/uniqueness argument for the singular diffusion, or the smoothed chain (check B_eps, the labelling of interior births, the convergence of moments and masses, closedness).
4. Independent simulation with a different integrator and at least 5e6 particles on split ONB 2 deg and Haar n = 4 (frames with the smallest slack), and a likelihood-ratio style test of Gaussianity.
5. An Arb or exact-rational version of the Sec. 2 identity is easy (it is a polynomial identity in the frame once sum_k p_k C_jk = (I - P_j)/3 is used) and would make the moment part a formal proof.

## 10. Files

- NOTES_running.md: log with times. launch.sh, run_tilt.sh: restart-safe launchers.
- Theorem TP: tilt_sim.py (simulator, version 3), tilt_sim.jsonl, tilt.log, tilt_sim_v1_buggy_zero_phase.jsonl (first version, kept as negative control); tilt_pred.py (closed form for any in-plane softness); birth_quad.py, birth_quad.log (deterministic); birth_check.py (Monte Carlo of births); check_gen.py, check_gen.jsonl (generator identity).
- Sharpening stage: sharp_sim.py, sharp_sim.jsonl; fs_lp.py, fs_lp.jsonl, fs.log, run_fs.sh.
- Coarse parent: coarse.py, coarse.jsonl, coarse.log, c1.py, c1.jsonl, near_onb.py, near2.py, near3.py, near_onb.jsonl, run_rc.py, rc.jsonl, rc_*.log.
- Triple kernels: poly_sel.py, poly_sel.jsonl, poly.log, run_poly.sh.
