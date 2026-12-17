# P2: an information-based line penalty — derivation, status and limits

Written 2026-12-17 for the P2 study (protocol: `PROTOCOL.md` in this folder). Every statement carries one of three
labels:

- **[R] rigorous** — follows exactly from the stated model; a proof or a direct algebraic check is given.
- **[A] modelling assumption** — a choice; it is stated, and what changes without it is said.
- **[C] computational approximation** — a simplification made so the score stays a sum of per-line prices that the
  MIQPs can use; its error is described.

Units follow the code (`ptid/method/model.py`): H(F) = RSS(F)/(2σ²) + β·k(F), "half-BIC units", where k(F) is the
number of lines and β is the price of one line. The method in use prices a line as β_orig = (p_s/2)·ln N − λ with
p_s = 2 and λ = 1.96, so β_orig = ln N − 1.96, and N = T·n (hours × meters).

## 1. The regression model of one line

LinDistFlow on V² (draft eq. 1; `Model.gram`): meter i's voltage-drop observation is linear in the resistance and
reactance (r_C, x_C) of every line C above it:

    y = X θ + ε,    ε ~ N(0, σ² I_N)  (after the GLS whitening S and the offset removal M; σ² from the saturated fit)

The two columns of line C are 2·P_C(t)·W_Ci and 2·Q_C(t)·W_Ci (P_C, Q_C are the summed time-centred flows of C's
leaves; W is the meter weight after S). θ_C = (r_C, x_C) is a 2-vector.

**[R] Fisher information.** For this Gaussian linear model the Fisher information of θ is I(θ) = X'X/σ², the same
for every θ. For one line C with the other lines held fixed, the information about θ_C is the Schur complement
G_{C|rest} = G_CC − G_C,rest G_rest⁻¹ G_rest,C (the conditional information).

**The feeder information matrix used by P2.** X_i = (P_i − P̄_i, Q_i − Q̄_i), the T × 2 time-centred active and
reactive power of meter i (pu), and

    G_s = Σ_i X_i' X_i  (2 × 2),   eigenvalues μ₁ ≥ μ₂ ≥ 0,   η_s = μ₂ / μ₁ ∈ [0, 1].

G_s is the (r, x) information that the meters' own loads would carry if each meter were alone on its own line, up to
the common factor 4/σ² (which cancels in η_s). It is a feeder-level proxy for every G_C (section 6, [C]).

Reproduction on the 96 development cases (passive 5 days, `P2/eta_dev96.jsonl`): η_s from meters' own (P, Q) and from
the model's leaves agree to 10⁻¹³ (no case has the unmetered-load leaf at 5 days).

## 2. Marginal likelihood and the log-determinant complexity

**[A] Prior.** θ_C ~ N(0, a·I₂) in the pu coordinates (r, x), independently of the other lines (isotropic: r and x
are given the same prior scale, a common number a for both).

**[R] Exact identity.** For y = Xθ + ε, ε ~ N(0, σ²I), θ ~ N(0, τ²I_k), with G = X'X/σ² and a = τ²:

    −2 ln p(y) = N ln(2πσ²) + min_θ { ‖y − Xθ‖²/σ² + ‖θ‖²/a } + ln det(I_k + a G).

Proof: y ~ N(0, σ²I + aXX'). (i) Woodbury: y'(σ²I + aXX')⁻¹y = min_θ {‖y − Xθ‖²/σ² + ‖θ‖²/a} (the ridge
identity). (ii) Sylvester's determinant lemma: det(σ²I_N + aXX') = σ^{2N} det(I_k + aX'X/σ²). □

So in half-BIC units the model's −ln p(y) is a fit term plus the **complexity**

    C(G) = ½ ln det(I + a G) = ½ Σ_j ln(1 + a μ_j).

**[R] One line's increment.** Adding block C to a family "rest" (all with the isotropic prior):
det(I + aG_full) = det(I + aG_rest)·det(I + aS_C), S_C = G_CC − G_C,rest(I/a + G_rest)⁻¹G_rest,C (block determinant
formula). So the exact price of a line is ½ ln det(I + aS_C), with S_C → G_{C|rest} as a grows: the **conditional**
information of the line given the tree, which depends on the rest of the tree.

**What H drops relative to the exact identity** ([C], the same order as what BIC drops):
1. the shrinkage term ‖θ̂‖²/(2a) and the shrinkage of the fit itself (H uses the bounded least-squares fit, not the
   ridge fit). With the calibration below, 1/a = μ₁/(N − 1), so the term is ½ θ̂'θ̂ · μ₁/(N − 1): the signal of one
   average observation in the strongest direction, O(1) per line, bounded as N grows;
2. the box 0 ≤ r, x ≤ BOUND: a Gaussian prior on all of R² ignores positivity. A prior truncated to the positive
   quadrant has 4 × the density there; when the posterior sits inside the quadrant the marginal likelihood rises by
   that factor, i.e. the price falls by ln 4 ≈ 1.39 per line. (Recorded as an observation: it is of the size of the
   method's λ = 1.96, but it is **not** an arm of this study.)
3. S_C (conditional, tree-dependent) is replaced by the feeder-level G_s (section 6).

**P2 is therefore not an exact Bayesian marginal likelihood.** It is the determinant term of the exact Gaussian
marginal likelihood, under an isotropic prior whose scale is fixed by the calibration below, evaluated on a feeder-level
proxy of each line's information, with the O(1) fit-side terms dropped as BIC drops them.

## 3. The calibration and β_P2

**[A] Calibration principle.** The most informative direction contributes exactly one full BIC parameter:

    ½ ln(1 + a μ₁) = ½ ln N.

**[R]** ln(1 + aμ₁) is strictly increasing in a ≥ 0 (μ₁ > 0), so the condition has the unique solution

    a = (N − 1)/μ₁.

The N − 1 is exactly what makes 1 + aμ₁ = N; it is not a degrees-of-freedom correction and no such correction enters.
Then aμ₂ = (N − 1)η_s and

    β_P2 = ½ ln N + ½ ln(1 + (N − 1)η_s) = ½ ln[ N (1 + (N − 1) η_s) ],

    p_eff = 2β_P2 / ln N = 1 + ln(1 + (N − 1) η_s) / ln N   (the equivalent number of BIC parameters per line).

Interpretation [R]: 1/a = μ₁/(N − 1) is (up to N vs N − 1) the information of one average observation in the
strongest direction, so the prior is a unit-information prior (Kass & Wasserman 1995) along the strongest direction,
and isotropic.

## 4. Properties [R]

Write g(η) = ln(1 + (N − 1)η) for N ≥ 2.

1. **Bounds.** 0 ≤ η ≤ 1 gives 0 ≤ g ≤ ln N, so ½ ln N ≤ β_P2 ≤ ln N and 1 ≤ p_eff ≤ 2. Equality: β = ½ ln N iff
   η = 0; β = ln N iff η = 1. (Both ends are exact for every N because of the N − 1 in a.)
2. **Limiting cases.** η = 0 (P and Q exactly collinear over the feeder: one identifiable direction): P2 = BIC with
   one parameter. η = 1 (isotropic information): P2 = BIC with two parameters = pure BIC with p_s = 2.
3. **Monotonicity.** ∂β/∂η = (N − 1)/(2(1 + (N − 1)η)) > 0. ∂β/∂N = ½[1/N + η/(1 + (N − 1)η)] > 0: the price
   rises with data, never falls.
4. **Scale invariance.** η_s is unchanged by G_s → cG_s (c > 0): a common change of the pu base of P and Q, of σ²,
   of the factor 2 in the columns, or replication of the hours. It is unchanged by rotations of the (P, Q) plane
   (eigenvalues). It is **not** invariant to scaling P and Q apart (P → c_P P, Q → c_Q Q with c_P ≠ c_Q), nor to a
   change of prior shape (section 5). Hence "consistent pu scales" is a real assumption [A].
5. **Asymptotics.** For fixed η > 0 and N → ∞: β_P2 = ln N + ½ ln η + O(1/(Nη)), so p_eff → 2 (slowly: the deficit
   is ln(1/η)/ln N). For η = 0, β = ½ ln N for every N. The approximation needs Nη ≫ 1; on the development cases
   Nη ≈ 85 – 860 at the 5 + 1 day end, so the exact and asymptotic λ_eff differ by at most 0.006 H (means: 2.137 vs 2.141 on A, 1.594 vs 1.595 on M).
6. **Relation to the structural discount.** Exactly, β_P2 = ln N − λ_eff with

       λ_eff = −½ ln[ η + (1 − η)/N ]  ≈ −½ ln η_s   (when Nη ≫ 1).

   The method's λ = 1.96 corresponds to η = e^{−3.92} ≈ 0.0198. P2 makes λ a function of the feeder's measured
   (P, Q) geometry instead of a constant from the 84 real feeders (ln(1/ρ), ρ = 0.141).

**Uniqueness of the max-eigenvalue normalisation [R].** Consider normalisations a = (N − 1)/φ(μ₁, μ₂) with φ
positive and homogeneous of degree 1 (so η alone matters). Requiring exact BIC correspondence at both ends —
p_eff = 1 at η = 0 (one identifiable direction is one parameter) and p_eff = 2 at η = 1 — needs
φ(1, 0) = 1 = φ(1, 1). In the power-mean family φ_q = ((μ₁^q + μ₂^q)/2)^{1/q}: φ_q(1, 0) = 2^{−1/q}, φ_q(1, 1) = 1, so
the two hold together only in the limit q → ∞, i.e. φ = max = μ₁. The trace (φ = μ₁ + μ₂) gives β = ln N − ln 2 + O(1/N)
at η = 1 (fewer than two parameters for isotropic information); the mean eigenvalue (φ = (μ₁ + μ₂)/2) gives
β = ½ ln(2N − 1) > ½ ln N at η = 0 (more than one parameter for a single identifiable direction); the geometric mean
is undefined at η = 0. Outside power means other φ with φ(1, 0) = φ(1, 1) exist (e.g. μ₁ + c·μ₂(1 − η)); the
calibration principle itself ("the strongest direction is exactly one parameter at every η") selects φ = μ₁ among
all of them. This is uniqueness *given* the principle; the principle is the assumption (next section).

## 5. Critical examination

**Strongest-direction calibration vs the unit-information (g-) prior [A].** Kass & Wasserman's unit-information prior
uses the full matrix, θ ~ N(0, N·G⁻¹) (Zellner's g-prior with g = N). Then det(I + N G⁻¹G) = (1 + N)², every
direction pays ½ ln(1 + N), and the result is **pure BIC, whatever η is**: the g-prior is invariant to any linear
reparametrisation of (r, x). P2 instead takes an isotropic prior in pu (r, x), scaled to the strongest direction. In
the weak direction its prior variance a = (N − 1)/μ₁ is far below that direction's unit information N/μ₂ (by the
factor η), so the prior is *more* informative than one observation there and the Occam factor of that direction
shrinks. Both are defensible Bayesian choices; they differ in what is assumed a priori about r and x:
- pure BIC: the prior adapts to the design (no preference between r and x beyond what the data's geometry implies);
- P2: r and x of an LV cable are a priori of the same pu scale, isotropically. Physically, LV cables have r/x of
  about 2–10 at 0.4 kV, so an equal-scale isotropic prior is itself an approximation; a prior with τ_r ≠ τ_x would
  change η (section 4, item 4).

**Relative vs absolute information [A].** With a fixed, physical prior scale τ (e.g. from BOUND), the price would be
½ ln(1 + τ²μ₁) + ½ ln(1 + τ²μ₂): it depends on the absolute information (σ², the pu base, the load level) and is not
tied to N. P2 uses only the relative information η_s and puts the absolute scale into N through the calibration.
This is what makes it scale-free; it is also what makes the prior data-dependent (as every g-type prior is, through
the design X, which is treated as fixed).

**Feeder-level vs line-specific conditional information [C].** The exact increment uses S_C, the conditional
information of line C given the tree. It differs from G_s in three ways: (i) a line's columns are the *summed* flows of
its leaves (aggregation can raise or lower the P–Q collinearity); (ii) the weights W_Ci; (iii) conditioning on the
other lines (nested lines share flows, so S_C can be far smaller than G_CC). A line-specific price would make the score
tree-dependent beyond line counts, so the tree MIQP's objective (RSS + Σ β b_C) and the node searches' bounds would
change form. One common β per feeder keeps every MIQP, bound and certificate as it is. This is the main approximation:
P2 is a feeder-level, not a line-level, complexity.

**Holding η_s fixed during probing [A, procedural].** η_s is estimated once from the passive history and only N is
updated as probing hours arrive. The probing orders are chosen to separate rival trees; if they also moved η_s, the
price of every line would move with the decisions themselves (orders inject P with chosen Q, which changes the P–Q
geometry). Fixing η_s keeps the score a fixed function of the data's length within a day.

**What P2 is not.** It is not a consistent estimator of the marginal likelihood under any single prior for all trees
(feeder proxy, dropped O(1) terms, unpriced box), and it is not affine-invariant. Its claim is narrower: among the
log-determinant complexities of isotropic Gaussian priors, it is the one calibrated so that each line costs between one
and two BIC parameters according to how many directions the feeder's data identify.

## 6. Finite termination of Algorithm 1 and strict descent (code at `exp/p2_penalty_20261217`, from dc8faa7)

**Setting.** One call of Algorithm 1 has fixed data and a fixed Model, so H(F) = N·crit(F)/2 is a fixed function of
the family F (σ², γ and β are Model attributes set once in `Model.__init__`; under P2, η_s is computed once from the
first ETA_HOURS hours). The set of laminar families over n + 1 leaves is finite. Under all three arms only β changes,
and it is a constant of the call.

**[R] Each accepted operation strictly lowers H** (checked in the code):
- *Line generation with the wide-node surcharge* (`search.best_addition`): a candidate line is accepted only when
  crit(T) − crit(T ∪ {C}) − e_C > PRICING_TOL, with e_C = γ ln(2^c − c − 2)/(N/2) ≥ 0 at nodes with c > K children,
  else 0 (`node_price`). Since e_C ≥ 0, crit(T ∪ {C}) < crit(T) − e_C − tol ≤ crit(T) − tol: plain H falls by more than
  N·tol/2. The surcharge only removes candidates; it never admits one that plain H rejects. The paired addition
  (`node_miqp_multi`, two lines) uses the same rule with 2e_C. The surcharge is not part of H; H is the common score.
- *Re-selection* (`identify.price`, every pass under D): the tree MIQP over the pass's lines, warm-started with the
  current tree; the result replaces the tree only when crit falls by more than 10⁻¹². A time-limited MIQP returns an
  incumbent no worse than the warm start, so a stopped solve can never raise H.
- *Line swaps* (`search.node_swap`): a swap is made only when crit falls by more than PRICING_TOL (same number of
  lines, no price).
- *Polish* (`node_probe2.polish`, inside the loop): a one-leaf move only when H falls by more than 10⁻³; at most
  `leaves` moves.
- *Stability stop*: the loop stops when a whole pass leaves the tree unchanged (`identify.passes`, until_stable), or at
  the pass limit (8).
- *Dual initialisation* (day end of D): two such loops on the same Model; the lower H is kept (a tie within 10⁻⁹ keeps
  T_N's path). Each loop terminates, so the day end does.

**[R] Termination.** Every change of the tree lowers H by at least δ = min(N·PRICING_TOL/2, 10⁻³, N·10⁻¹²/2) > 0
(the 10⁻¹² of the re-selection is the smallest), H is bounded below (H ≥ min over the finite family set), and every
inner loop is bounded (repairs, swap passes, polish moves). Hence no family repeats within a loop and the loop stops
after finitely many changes even without the pass limit; the pass limit (8) bounds it independently. Algorithm 2's day
is 24 hourly steps, each a finite set of such calls, the order MIQP (time-limited) and the certificates.

**[C] The one caveat.** Different `Fitter` objects solve the bounded fit of the same family separately (Gurobi at
10⁻⁹ tolerances when the unconstrained fit leaves the box), so "the same H" across steps holds to solver precision
(~10⁻⁹ relative), not bit for bit. The descent margins (PRICING_TOL = 10⁻⁷ crit, 10⁻³ H) are far above it; the
re-selection's 10⁻¹² is compared within one Fitter. A cycle would need a sequence of steps whose real H changes sum to
zero while each appears to fall by the margin, which the margins exclude except at the re-selection, where the pass
limit then bounds the loop. Measured: in S0 every loop stopped on stability within 3 passes (173 loops); the study
reports the pass counts and stop reasons for every arm.

**[R] P2 preserves all of this.** β_P2 is constant within a call (η_s fixed, N fixed for the call), positive (≥ ½ ln N),
and enters crit only through α = 2β/N, exactly as β_orig does. Nothing in the descent argument uses the value of β.

## 7. Development numbers (preliminary verification; `PROTOCOL.md` part 3 gives the full tables)

From `P2/eta_dev96.jsonl` before any identification row (`PRELIMINARY.md`), at the 5 + 1 day end (N = 144 n): mean η_s A 0.0139 / M 0.0428; p_eff 1.530 / 1.649; ORIG 7.130 / 7.130; P2 6.953 / 7.497 (the task's numbers, reproduced; P2 is below ORIG in all 48 A cases, by 0.03-0.28, and above it in all 48 M cases, by 0.08-0.71); BIC 9.090. The lowest P2 is 6.699 (no price below m = 4.605). λ_eff = 2.14 (A) and 1.59 (M) against the method's 1.96.

## References

- Schwarz, G. (1978). Estimating the dimension of a model. *Annals of Statistics* 6(2), 461–464.
- Zellner, A. (1986). On assessing prior distributions and Bayesian regression analysis with g-prior distributions.
  In *Bayesian Inference and Decision Techniques*, 233–243. North-Holland.
- MacKay, D. J. C. (1992). Bayesian interpolation. *Neural Computation* 4(3), 415–447 (Occam factor
  ½ ln det of the posterior-to-prior precision; effective number of well-determined parameters).
- Kass, R. E. & Wasserman, L. (1995). A reference Bayesian test for nested hypotheses and its relationship to the
  Schwarz criterion. *JASA* 90(431), 928–934 (the unit-information prior).
- Kass, R. E. & Raftery, A. E. (1995). Bayes factors. *JASA* 90(430), 773–795.
- Raftery, A. E. (1995). Bayesian model selection in social research. *Sociological Methodology* 25, 111–163.
- Rissanen, J. (1996). Fisher information and stochastic complexity. *IEEE Trans. Information Theory* 42(1), 40–47
  (the ½ ln det of the Fisher information in the code length).
- Volinsky, C. T. & Raftery, A. E. (2000). Bayesian information criterion for censored survival models. *Biometrics*
  56(1), 256–262 (effective sample size in BIC).
- Fernández, C., Ley, E. & Steel, M. F. J. (2001). Benchmark priors for Bayesian model averaging. *J. Econometrics*
  100(2), 381–427.
- Spiegelhalter, D. J., Best, N. G., Carlin, B. P. & van der Linde, A. (2002). Bayesian measures of model complexity
  and fit. *JRSS B* 64(4), 583–639 (effective number of parameters).
- Berger, J. O., Ghosh, J. K. & Mukhopadhyay, N. (2003). Approximations and consistency of Bayes factors as model
  dimension grows. *J. Statistical Planning and Inference* 112, 241–258.
- Grünwald, P. D. (2007). *The Minimum Description Length Principle*. MIT Press.
- Liang, F., Paulo, R., Molina, G., Clyde, M. A. & Berger, J. O. (2008). Mixtures of g priors for Bayesian variable
  selection. *JASA* 103(481), 410–423.
- Bayarri, M. J., Berger, J. O., Jang, W., Ray, S., Pericchi, L. R. & Visser, I. (2019). Prior-based Bayesian
  information criterion. *Statistical Theory and Related Fields* 3(1), 2–13 (per-parameter effective sample sizes from
  the information matrix: the closest published relative of P2's direction-wise counting).

Bibliographic details of Kass & Wasserman (1995), Rissanen (1996) and Bayarri et al. (2019) were checked against
publisher/index records on 2026-12-17; the others are standard citations given from memory and should be checked
before the paper.
