# Balances of a moving isolated body

[CheckMotionBalance](../@simulation/src/motion-balance/fn/CheckMotionBalance.cpp) reads the two inventories retained by S05 in one inertial planet frame. The boundary encloses all the matter and its Newtonian field. Exterior pressure, external work, mass flux, applied impulse and applied torque are zero. A law with any of those inputs needs corresponding terms before it can use this balance. Rounding and model error provide no physical work or heat.

Use the same check for each drift, an instantaneous contact impulse, the combined change across a contact and the entire requested interval. [TrialMotion](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp) and [AdvanceMotion](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp) own private trials. [RecordMotion](../@simulation/src/motion-graph/fn/RecordMotion.cpp) checks coverage and the combined S03 interval before publication. A failure identifies the quantity, residual and allowance in physical units for a numerical imbalance. Local errors also carry the owner index. The caller owns retry timing and can discard the candidate without changing the last accepted fields. A root balance alone cannot certify intermediate transfers.

## Spatial integrals

Let each tetrahedron have volume V in m³, geometric centroid c in m, vertex offsets rᵢ = xᵢ − c, mass m in kg, momentum P in kg·m/s, density ρ and momentum density q. S01 stores extensive amounts and affine density slopes. A velocity is q/ρ where ρ is positive. For the affine traces put dᵢ = V q(xᵢ) − P. Then Σ rᵢ = Σ dᵢ = 0. [Powell and Abel, equations 3.2–3.3 and §4.2](https://arxiv.org/pdf/1412.4941#page=15) give the tetrahedral monomial integral, including the weights V/10 and V/20 for equal and distinct barycentric coordinate pairs. Substituting these identities gives the following owner contributions.

| Quantity | Integral |
| --- | --- |
| First mass moment about zero, kg·m | m c + V Σ rᵢ ρ(xᵢ) / 20 |
| Angular momentum about fixed o, kg·m²/s | (c − o) × P + Σ rᵢ × dᵢ / 20 |
| Kinetic energy at constant density, J | P·P / (2m) + Σ dᵢ·dᵢ / (40m) |

The angular integral follows [Peraire and Widnall, equation 2](https://ocw.mit.edu/courses/16-07-dynamics-fall-2009/dd277ec654440f4c2b5b07d6c286c3fd_MIT16_07F09_Lec26.pdf#page=1) by integrating (x − o) × q. It uses no rigid-body constraint. The second term accounts for local rotation even with P = 0. The kinetic integral is ∫ q·q/(2ρ) dV from [Mullen, Hanawa and Gammie, equations 2–5](https://arxiv.org/pdf/2012.01340#page=3). With affine density, reuse the [S09e kinetic enclosure](refinement-flux.md#state-and-energy), including its vacuum condition, [de Boor, equation 52](https://pages.cs.wisc.edu/~deboor/sat/papers/2/2.pdf#page=19) and [DLMF 4.6.4](https://dlmf.nist.gov/4.6.E4). The signed reading uses the midpoint only when the enclosure width fits the existing two-endpoint test for an unchanged state. This passive integral can read a field for which S04 or S05 cannot supply an evolution.

[MeasureOwnerMotion](../@simulation/src/motion-balance-integral/fn/MeasureOwnerMotion.cpp) evaluates offsets relative to the first vertex. At constant density the slope projection directly gives dᵢ. Write ε = 2⁻⁵², s = 32ε and b = 10⁻¹⁰. To decide when to use exact geometry, compare the enclosing box volume with V and the largest row of V |∇q| times the box widths with the largest |dᵢ|. A ratio above b/(8s) ≈ 1759 selects S09e. Each of the six determinant products is bounded by the box volume before division by six. The row estimate bounds absolute dot-product contributions before cancellation. The guard reserves a factor eight for squaring, centering and composing those errors. It is an arithmetic conditioning test, independent of material state and gravity resolution. Exact geometry remains available to the reader for thinner shapes than S05 accepts.

[IntegrateMotion](../@simulation/src/motion-balance-integral/fn/IntegrateMotion.cpp) takes an optional opening inventory and any common fixed origin. It accumulates the two inventories with opposite signs in the same [binary64 endpoint sum](../@world/src/matter/fn/EndpointSum.hpp). Splits and reordering therefore need no matching of owners. The accumulator uses signed multiples of 2⁻¹⁰⁷⁴ and rounds once after reduction, following the fixed-point principle of [Neal, p. 5](https://arxiv.org/pdf/1505.05571#page=5). Bulk and relative kinetic contributions enter separately. Orbital terms use each corner with P/4 and retain subtraction and product remainders by [Ogita, Rump and Oishi, algorithms 3.1 and 3.5](https://ogilab.w.waseda.jp/ogita/math/doc/2005_OgRuOi.pdf#page=8). This preserves the computed binary64 terms. Arithmetic inside each integral still incurs rounding, including near exponent limits. The reader rejects unrepresentable integrals. See the [geometry and numerical credits](credits.md#geometry-and-numerical-methods).

## State, impulses and transport

The mechanical step keeps each Lagrangian owner and corner slot. It requires exact equality of every component key and mass on that owner, which also implies system equality for each constituent. A change of partition belongs to a separately verified remap. A zero-duration impulse leaves positions unchanged. At every owner verify ΔP = Iₚ + I_g, with pressure including contact. Check Σ Iₚ = 0, Σ I_g = 0 and Σ ΔP = 0 independently. All vector comparisons use Euclidean magnitudes.

[CheckMomentum](../@simulation/src/motion-balance/fn/CheckMomentum.cpp) measures the angular residual about the planet origin. For the acceptance test translate it by −o × ΔP to the first opening vertex o, common to all volumes and both times. This isolates local moments from an arbitrary large coordinate offset. For the center of mass, subtract the predicted transport P₀ Δt from the change in first mass moment and divide by total mass. Evaluate each corner displacement before multiplication by m/4. The motion of the whole center uses the initial momentum, including any uniform boost.

The [S09 conservation budget](spatial-accuracy.md#accepted-control-budgets) b applies to contributions before cancellation. The separate s term covers endpoint storage and arithmetic. Thirty-two epsilons allow for two traces, three products per projection, vertex averaging, reconstruction, differencing and norm evaluation on well-conditioned elements. It is a numerical allowance, with explicit controls below. For each owner use A = |P₀| + |P₁| + max |dᵢ₀| + max |dᵢ₁| and B = |Iₚ| + |I_g|.

- Compare the local impulse identity against s A + b B. Sum the allowances for the whole-body momentum test. Each separate impulse sum uses only its own absolute impulse contributions with s Σ A.
- For angular momentum sum b R (A + B) + (ε/2) D A. R is the longest vertex arm about o at either endpoint. D is the largest planet-frame vertex radius. Each barycentric position is a convex combination of the rounded corners, so one coordinate rounding per endpoint contributes at most the unit roundoff times D times the absolute momentum scale, for normal values.
- For center transport sum b Δt (A + B) and the four contributions m/4 [b |Δxᵢ| + s (|xᵢ₀| + |xᵢ₁|)] before division by total mass. These limits cause rejection when the observed error exceeds the available resolution. There is no constant distance or momentum floor.

## Energy and work

Use positive pressure work H for compression and positive gravitational work G for work on matter. W is the full S05 binding energy with each self term and unordered pair counted once. [Mullen et al., equations 4–11](https://arxiv.org/pdf/2012.01340#page=3) give W = ½ ∫ ρ Φ dV and the isolated energy law. The [discussion following equation 57](https://arxiv.org/pdf/2012.01340#page=8) requires gravity to act on the transported mass with the force evaluated over the interval. Here the transported quantities follow the Lagrangian vertices. The force and integration owners supply work for that motion. We independently compare it with endpoint inventories and the changed field. See the [field credits](credits.md#isolated-gravitational-field).

[CheckEnergy](../@simulation/src/motion-balance/fn/CheckEnergy.cpp) computes ΔU, ΔK, ΔW and their signed sum in J using the common integer reduction. For each owner require |ΔU − H| ≤ s (|U₀| + |U₁|) + b |H|, with exact equality when H = 0. Shared tractions can transfer kinetic energy between owners, so the kinetic and potential identities below apply to the isolated system. A dissipative conversion into internal energy would need a declared debit and credit. The balance adds none.

For each checked window let Pₐ = Σ |H|, Gₐ = Σ |G| and E = max(Pₐ, Gₐ). These are the magnitudes of the actual owner work terms over that window. The root receives the accumulated signed work of each owner. Its scale can be smaller than the sum over separately checked drifts. No static thermal stock enters E. For nonzero exchange the relative work ceiling η is the default mechanical error budget 0.001, independent of any trial-specific tightening of the time integrator. It limits work discrepancy to one part per thousand and supplies no estimate of the material-law uncertainty. Verify all four residuals separately.

| Residual in J | Ceiling in J |
| --- | --- |
| Sum of absolute owner discrepancies in ΔU − H | η Pₐ |
| ΔK + Σ H − Σ G in magnitude | η E |
| ΔW + Σ G in magnitude for nonzero Gₐ | η Gₐ |
| ΔU + ΔK + ΔW in magnitude | η E |

With zero gravity work only a changed potential contributes s (|W₀| + |W₁|) to its own tolerance. When E is zero the kinetic test allows s times the opening and closing magnitudes of changed bulk and relative terms. The total then admits the sum of those two rounding allowances. Every nonzero exchange must pass the work-scale test, even when the endpoint storage could explain its loss. Shortening an interval can eventually lose the work below the representable spacing. That condition requires rejection or better numerical resolution. Global energy correction would invalidate this comparison.

## Reproduction and limits

Run `mise run test-core --only motionBalance` from the root and `.out/simulation/simulation-tests --only motionBalance --verbose` for the [integral](../@simulation/test/motion-balance/MotionIntegralTests.cpp) and [balance](../@simulation/test/motion-balance/MotionBalanceTests.cpp) controls. The isolated release build on macOS arm64 ran 42 checks. The manufactured mechanics endpoints test accounting only.

- The unit simplex has centered coordinate variance 3/80 m² and covariance −1/80 m². Its 40 kg rotation at 2 rad/s gives K = 6 J and L = (1, 1, 6) kg·m²/s. The changes survive a common 2⁶⁰ kg·m/s boost. Opposite spin at the same kinetic energy fails. At density 6(1 + x) and constant momentum density (6, 0, 0) in SI units, slicing at x gives K = 1.5 (4 ln 2 − 2.5) J.
- At thickness 2⁻³⁸ m the ill-conditioned shear control initially gave 0.06453046878178914 J instead of 0.06453333333333335 J. The exact branch meets 64ε times the reference. At 6,371,000 m, rounding a 3/80 m drift passes and an additional four coordinate spacings fail. An unresolved nonzero kinetic energy fails.
- Subdivision and reordering preserve a 20 J contribution in either sign. An unchanged 2¹⁰⁹ J stock leaves the 24 J exchange ceiling at 0.024 J. A 12 J debit lost inside such a stock fails. Gravity errors of 0.015 and 0.017 J bracket the 0.016 J limit for a 16 J gravitational exchange. Two invalid half intervals with opposite local energy changes each fail even though their combined endpoints agree.
- At 325 and 488 J the binary64 spacing q is 2⁻⁴⁴ J. Opposite transfers of one q each are resolved. At ±q/4 both disappear and the signed energy residual is still zero. With transfers ±249.75q and ±250.25q the absolute mismatch is q/2 in both cases. The former exceeds the ceiling and the latter passes.

### Time resolution near a collision

At `e3e541eb`, use the two [facing layers](../@simulation/test/motion-reference-layers/LayerDynamics.cpp) at revision 474 with a 1/1024 m gap, speeds ±2 m/s and the reference gas. Advance 1/8192 s, then request 1/4096 s. At elapsed time 0.00012182147713771207 s in the second interval the trial of 2.1086691351607077 × 10⁻¹⁶ s before contact 5/6 failed the pressure test. All twelve thermal stocks lay in [256, 512) J. The smallest possible discrepancy from representing the new stocks is Σ |H − q round(H/q)| = 1.61074862 × 10⁻¹³ J, exactly the measured sum to the shown precision. Its allowance was 1.20433893 × 10⁻¹⁴ J. The total residual was −8.05411375 × 10⁻¹³ J. Halving the duration again raised the pressure discrepancy to 1.91443940 × 10⁻¹³ J and halved its allowance.

To isolate the timing error, repeat `advanceMotionStage` from elapsed time 0.00012134950929947493 s with both adjacent durations 4.7196783843139150 × 10⁻⁷ s and 4.7196783843139155 × 10⁻⁷ s. The shorter passed with a total energy residual of −1.35 × 10⁻¹³ J. The longer crossed the contact. Sweeping between those two trial endpoint geometries measured a gap of 9.203 × 10⁻¹⁷ m against a projected spacing of 1.11023 × 10⁻¹⁶ m. This locates the contact within the spatial resolution of the preceding drift. The energy budget still excludes the unresolved additional drift.

### Smooth expansion

For a separate time sensitivity check at `93c1ec69`, use one unit simplex from [MotionFixtures](../@simulation/test/motion-balance/MotionFixtures.hpp) at the origin with 40 kg, 100 J and zero initial momentum. Use `motionLayout`, `makeMatterView` at revision 0 and `advanceMotion` to revision 1 for 0.01 s with the standalone [reference gas](../@simulation/test/motion-reference/ReferenceGas.cpp). Vary only `maximumSubstepSeconds`. The uncut trial missed the gravity-work limit with −1.32646 × 10⁻¹² J against 4.60101 × 10⁻¹³ J. Refinement accepted the whole interval. The gravity residual falls approximately as the square of the substep duration, consistent with midpoint work on smooth motion.

| Maximum step in s | Accepted drifts | Retries | ΔK in J | ΔW + Σ G in J | Total residual in J |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 2 | 1 | 0.66279679049 | −3.29046 × 10⁻¹³ | −3.26674 × 10⁻¹³ |
| 0.005 | 3 | 0 | 0.66208877024 | −1.46034 × 10⁻¹³ | −1.49278 × 10⁻¹³ |
| 0.0025 | 5 | 0 | 0.66172772271 | −5.25340 × 10⁻¹⁴ | −5.97190 × 10⁻¹⁴ |

Repeat with a vertex translation of (6,371,000, 1234, −20) m, an initial momentum of (80, −40, 20) kg·m/s and both together. All twelve cases completed. At the translated and boosted position the finest run initially exceeded its angular allowance with 3.03241 × 10⁻⁸ against 2.10781 × 10⁻⁸ kg·m²/s. Propagating the represented coordinate spacing admits that drift. At the origin a 10⁻⁸ s single trial loses 1.24 × 10⁻¹⁵ J of pressure work against a 6.67 × 10⁻¹⁶ J allowance. This is a demonstrated resolution limit. The gas control gives no experimental validation of S04.

For a reduction-only timing, prepare disjoint copies of the 40 kg simplex translated to (6371000 + 2i, 1000000.5, −2000000) m, with spin 2 rad/s and momentum (80, −40, 20) kg·m/s. Shift all copies by (1, −0.5, 0.25) m over 0.5 s, hold the test potential at −100 J and pass zero work. Time 21 calls to the balance on preassembled endpoints. At 200, 800 and 3200 owners the median release times were 0.49, 1.98 and 8.05 ms. Process peak resident sizes including both inventories were 2.42, 3.52 and 6.88 MiB in that order. The shared machine showed scheduling outliers up to 145 ms. These timings exclude the solver, field construction, rendering and publication.
