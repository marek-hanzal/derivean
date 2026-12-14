# Equilibrium of condensed material at one point

[The point](matter.md#committed-inventory) supplies component masses in kg, occupied volume in m³ and signed internal energy in J. All present components share pressure and temperature inside that point. Each point has its own equilibrium even when a grid cell contains several points. The calculation reads no point velocity, gap volume, other point or previous phase fraction.

Assume immiscible components in local mechanical and thermal equilibrium with no chemical reaction, excess volume, interface energy or entropy of mixing. This is a closure for unresolved material. It cannot describe separate component temperatures, kinetic delay, phase segregation or chemical partition between components. The component law owns any internal changes of composition within its effective phases. Use the same energy and entropy references for all states of that component. Shifting component `i` by a constant specific energy `cᵢ` requires shifting the input energy by `mᵢ cᵢ` as well. A shift applied to just one phase would change the energy of transformation.

For each component, let `vᵢ, uᵢ, sᵢ` denote specific volume, internal energy and entropy. Use the [equilibrium identities](credits.md#equilibrium-of-condensed-mixtures) twice, between components and across coexistence inside a component.

- `M = Σ mᵢ`, `V = Σ mᵢ vᵢ`, `U = Σ mᵢ uᵢ`, `s = (Σ mᵢ sᵢ)/M`, `ρ = M/V`.
- At a two-state discontinuity use the upper state's mass share to weight both endpoint inventories at the very same pressure and temperature. A branch can already contain melt. A transition inside the solid can leave the liquid mass unchanged.
- Enthalpy is `H = U + pV`. At constant pressure `ΔU = ΔH − p ΔV`. The specific internal energies include the phase change once. On an isochore external volume work is zero and the pressure can change.

## Recovering pressure and temperature

The [public interface](thermodynamics.md#solving-and-publication) accepts positive masses in any order. Ignore zero entries after checking mass signs and key uniqueness. Order the rest by key and use [compensated totals](matter.md#intersections-and-balances). Compute the smaller phase mass directly and the other by subtraction, except for the [liquid mass at the solidus intersection](#two-solids-and-a-melt). A nonzero phase or component whose volume cannot be represented fails the query.

[Initialization](../@simulation/src/mixture/fn/InitializeMixture.cpp) validates supplied fractions against the complete endpoints. When they differ, the upper share is `(requested − lower)/(upper − lower)`. The remaining constraint is on total internal energy. Order the free endpoints by energy, which can differ from their order on heating. An interior target resolves one nonzero jump. Two free jumps or equal energies can leave multiple splits. A target at an extreme fixes every nonzero jump at its corresponding limit. Check any redundant energy constraint to 16 binary64 epsilons of the summed absolute contributions for multiplication, interpolation and cancellation. The explicit 0 Pa condensed reference is a separate initialization purpose. It cannot certify any occupied state.

[Recovery](../@simulation/src/mixture/fn/RecoverMixture.cpp) uses only occupied domains and the two extensive inputs `V*, U*`. At each pressure the [inner solve](../@simulation/src/mixture/fn/Isobar.cpp) sets `(U − U*) + p (V − V*) = 0`. It visits the shared temperature bounds and the ordered union of transition temperatures. Between transitions it assumes positive heat capacity at constant pressure.

For a single transition between two states, the fraction of latent enthalpy consumed fixes the upper share. A steep volume change can amplify roundoff in this share. When the inner enthalpy tolerance multiplied by `|ΔV/ΔH|` exceeds the volume tolerance and the computed volume misses its target, try the fraction from volume as well. Require a share inside the jump and check both sums after interpolation. With simultaneous jumps, allocating first to the smallest and largest `ΔV/ΔH` gives the limiting volumes at the required enthalpy. Interpolate these allocations to test an interior target. Two independent jumps then have a unique split. With more than two free shares an interior match proves feasibility but leaves an ambiguity. Report the unresolved keys in ascending order. At a limiting volume, check for ties at the allocation boundary.

The outer solve requires `V − V* = 0`. On the inner solution the first law gives `T dS = (V* − V) dp`, so at a root the slope of the volume residual is the constant-entropy volume derivative. Require stable compressible branches and a unique pressure root. Two satisfiable pressure endpoints are ambiguous. A missing law evaluation inside a covered bracket stops the search. If both pressure ends lack an enthalpy solution, probe interior subdivisions through 32 equal intervals.

A temperature limit can interrupt the enthalpy solution even when all laws are defined. When just one pressure endpoint has a solution, search toward it first. If a limited trial's volume points the other way, retain the first such interval for a second search by volume if the first finds no supported state. Repeat the same interior subdivision for this interval if neither endpoint has an enthalpy solution. One endpoint can lack any valid temperature while the other reaches a temperature limit. A limited trial can never supply the answer.

Use [bracketed linear interpolation](credits.md#equilibrium-of-condensed-mixtures) with a forced split every fourth trial or when an interpolant would fail to advance. Each refinement allows 224 temperature or 256 pressure trials. Bisect unless a component supplies a solidus intersection strictly inside the pressure bracket. In that case split at the intersection so a rounded two-state result cannot preempt a solution on its edge. Neither the work limit nor a small bracket suffices for acceptance. Require the volume sum within 32 binary64 epsilons of the input. The usual internal energy budget is 256 epsilons of the largest of the absolute input energy, summed absolute contributions and `pV*`. The inner enthalpy residual uses half that budget.

At a transition, adjacent pressures can give opposite volume residuals outside tolerance. At a moving temperature limit, either endpoint may meet both budgets while the enthalpy root still lies beyond the limit. In these two cases, check pressures on both sides of the stalled bracket in the common occupied domain. Limit the change in target enthalpy `|Δp| V*` to the larger endpoint energy budget. This is a numerical search radius, with no change to the inventory or acceptance tolerances.

Probe powers of two times the local pressure spacing first. These steps alone can skip short valid intervals. Fill the gaps with the same sequence multiplied by successive odd integers through 511. This covers the first 512 spacings on each side within the search radius and samples more sparsely farther away. Each sequence tries at most 53 offsets and stops at the pressure or energy bound or a missing evaluation. Accept only a fully supported state satisfying both balances. Narrow or disconnected regions can still evade this bounded search.

Near an energy reference zero, the spacing between representable temperatures can dominate both energy budgets. Only for adjacent temperatures bracketing the target, allow the nearer residual up to half their measured enthalpy difference. Cap this allowance by the larger of 16 epsilons of the original branch's maximum absolute residual and one temperature step times its original secant slope `ΔH/ΔT`. This accounts for a short branch without accepting an arbitrary jump. Carry that local allowance into the final energy check, adding `p |V − V*|` to convert it to an internal energy bound. Always check volume independently. Return the original inventory values after verification, so repeated queries cannot accumulate roundoff in the point.

### Two solids and a melt

At the [deep Mg₂SiO₄ intersection](forsterite.md#solid-transition-at-melting-onset), the law lists one temperature. `ComponentEquilibrium` supplies the two limits on heating A and C and an `intermediateSolid` B. For each of the five specific properties use the same nonnegative mass weights with sum one. This follows by applying [Benjelloun (2026), equations 39–44](credits.md#equilibrium-of-condensed-mixtures) twice at the same pressure and temperature. C already includes residual periclase. Its mass share times its liquid mass fraction gives the component's liquid fraction.

The [inverse calculation](../@simulation/src/mixture/fn/SolidusIntersection.cpp) includes the other components in each endpoint total. At the intersection the three enthalpies obey `H(A) < H(B) < H(C)`. For `H* = U* + pV*` between the extremes, the possible volumes range between two physical combinations. One combines A and C. The other combines A and B below `H(B)`, or B and C above it. For each pair use the share `(H* − H₁)/(H₂ − H₁)` evaluated with enthalpy residuals. Use the volume share between these combinations to select the state. Outside the interval the limiting state supplies a signed pressure residual. An additional simultaneous component jump is unsupported here.

Test uniqueness with the whole triangle. Write Δ for a difference from A and define `D = Δvᴮ Δuᶜ − Δvᶜ Δuᴮ` in m³ J/kg². Collinear vertices leave an interior split ambiguous. Near a vertex, the two volumes at fixed enthalpy can round to the same value even when D is nonzero. For an interior solution, substitute the remaining volume and energy errors into the same linear equations once. The correction to the mass of C is `[Δvᴮ (U* − U) − Δuᴮ (V* − V)] / D` in kg. This limits cancellation when the two solids have close energies. If their energies coincide, volume still separates them when D is nonzero. A liquid fraction and energy alone then cannot distinguish the two solids.

For Mg₂SiO₄, `uᴮ < uᴬ < uᶜ`. Both limiting energies increase as the liquid fraction rises. For any phase fraction `f` to be published, convert `f` to liquid kilograms and divide by the component mass as the caller will. If the quotient rounds up past `f`, use the preceding liquid mass. Compute solid mass by subtraction. Call the resulting quotient for C `q_C`. For some component masses `q_C` lies just below the exact maximum liquid fraction.

A trial with `U*` outside `[U(B), U(C)]` cannot supply a state at the intersection even when both residuals meet their numerical budgets. Keep its signed volume residual at the target enthalpy to guide the pressure search. Test each neighboring pressure with its own temperature and phase limits. The [regression](../@simulation/test/mixture/IntersectionReplay.cpp) checks both directions and repeats the query with the published liquid mass and conserved energy. It checks which side admits the state because more than one nearby binary64 pressure can meet the budgets.

If rounding excludes `U*` at the recovered fraction, bisect the fraction toward the nearest admissible edge using the two energy sums. Reuse the forward energy calculation at the resulting quotient. When separate phase volumes round high enough to put `H*` above `H(C)`, also test the energy constraint at the intersection if `U*` is at or below `U(C)` and the volume of C meets the original budget. These searches never extrapolate a phase share. Reject an unrepresentable split. Always check both extensive sums before publication.

A volume miss can require another pressure on the adjacent two-state melting curve. For a single melting jump of this law with `ΔU > 0` and `U*` between the endpoint energies, use `(U* − U₁) / ΔU` as the upper share. Its signed volume residual equals the enthalpy-based residual times `ΔH / ΔU > 0`. The two pressure searches have the same root and bracket direction. The energy share avoids converting the remaining volume error into an energy error on a repeated query.

At fixed pressure and temperature reject a requested fraction outside the physical limits. The maximum fraction selects C alone. When only this component has a free split and C has the unique maximum energy, the exact pair `(q_C, U(C))` also selects C **before** testing the ordinary energy interval. Otherwise the requested fraction sets the share of C. Combine C with each solid at that share and use total energy to distinguish the two mixtures. Reject a target even one representable value beyond the interval. If both limits give the same total energy while the solids still have a free share, that energy leaves the split ambiguous.

Total energy alone can select a unique minimum or maximum. An interior energy or entropy alone leaves two free shares under one constraint. The [isentropic solver](../@simulation/src/isentropic/fn/Isentropic.cpp) rejects such an entropy but retains the two extremes. When looking for [hydrostatic transition pressures](hydrostatic-material.md#locating-a-transition) with solid transitions included, test the intersection explicitly because the lists of jumps on its two sides differ.

## Independent checks

The [hand calculation](credits.md#equilibrium-of-condensed-mixtures) uses one point on a coexistence curve. At 100 MPa the specific volume increases from 300 to 350 cm³/kg. For 1 kg, expansion takes 5 kJ from 400 kJ of latent enthalpy, leaving 395 kJ of internal energy. With upper mass share 1/2, the liquid occupies 175 of 325 cm³, or 7/13, and the internal energy increase is 197.5 kJ. Reversing the sequence returns to 0 J and 300 cm³. These numbers specify no behavior away from this boundary.

For the [three-transition control](../@simulation/test/mixture/Transitions.cpp), each of three 1 kg components at 100 MPa and 2000 K starts at 100 cm³ and 0 J. The jumps add 100 kJ of enthalpy each and 10, 20 and 30 cm³ respectively. The target of 330 cm³ and 147 kJ requires 150 kJ of added enthalpy. Both upper-share triples (½, ½, ½) and (¼, 1, ¼) satisfy the balances. At the same enthalpy, the maximum volume is 340 cm³. A request for 350 cm³ and 145 kJ must therefore fail as unsupported.

### Compressible analytic example

Use separate invented laws solely in the [CPU tests](../@simulation/test/mixture/Compressible.cpp), spanning 0.1 MPa to 4 GPa and 1000 to 3000 K. For the algebra below use GPa, cm³/kg, K and kJ/kg, so the numerical product of pressure and specific volume is specific energy. Define `q = p − 0.25`, `θ = T − 2000`. One consistent specific Gibbs potential per branch is

```
g = u₀ + 0.25 v₀ + v₀ q − a q²/2 + b q θ + c [θ − T ln(T/2000)]
  + x [d q − L (T − Tₘ₀)]
```

Here `x` is the liquid mass fraction, `L` is the entropy jump in kJ/(kg K), and `d` is the volume jump. The two branches have equal potential at `T = Tₘ₀ + d q / L`. Differentiation gives `v = v₀ − a q + b θ + d x`, `s = c ln(T/2000) − b q + L x`, `u = g + Ts − pv`. Expanding the last identity gives `u = u₀ + (c − 0.25 b) θ + (0.25 a − 2000 b) q + a q²/2 − b q θ + x (L Tₘ₀ − 0.25 d)`. Compressibility is positive and `cᵥ = c − T b²/a > 0` on both test branches.

| Law | v₀ | a | b | c | u₀ | Tₘ₀ | d | L |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 250 | 5 | 0.01 | 1 | 0 | 2000 | 20 | 0.2 |
| B | 120 | 3 | 0.005 | 0.75 | −100 | 2300 | 4 | 0.16 |

For 1 kg of A initially solid at 250 cm³, 0 J, 0.25 GPa and 2000 K, add 197.5 kJ at fixed volume. On coexistence `θ = 100 q`, giving `x = q/5` from volume and `1.5 q² + 160 q = 197.5` from energy. The admissible root is `q = (√26785 − 160)/3`. It predicts 1.470411827847958 GPa, 2122.041182784796 K and liquid mass fraction 0.244082365569592. These expectations come from eliminating the two unknowns directly.

### Sensitivity to the additive approximation

Mix 0.7 kg of A and 0.3 kg of B with A on its coexistence curve and B solid. The independent reductions are `V = 211 − 3.55 q + 14 x` cm³ and `U = −30 + 76.3875 q + 1.35 q² + 276.5 x` kJ. Starting from 214.825 cm³ and 119.13125 kJ, assign a hypothetical constant excess to the mixture at the same fixed composition. Subtract that excess from the respective target for the additive terms and solve the resulting quadratic.

| Excess volume (cm³) | Excess energy (kJ) | Pressure (GPa) | Temperature (K) | Liquid mass share in A |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0.750000000 | 2050.000000 | 0.400000000 |
| 1 | 0 | 0.883418798 | 2063.341880 | 0.362402624 |
| 0 | 1 | 0.743235970 | 2049.323597 | 0.398284835 |

The offsets are controlled perturbations. They show that a small unmodeled volume can change pressure and phase allocation at fixed inventory. They supply no measured uncertainty for a real mixture. The analytic controls test the numerical balances separately from independent material validation in [S04](https://github.com/marek-hanzal/derivean/issues/468).

## Numerical scope

Run `mise run test-core --only mixture` with the common suite registration. In the 1 kg tests, tolerances of 0.002 Pa, 2 × 10⁻⁸ K and 10⁻¹⁰ in mass fraction allow propagation of the residual budgets through the analytic compliance, heat capacity and latent jumps with margin for binary64 cancellation. For example, 32 epsilons of 250 cm³ divided by 3 cm³/(kg GPa) for 1 kg gives about 0.0006 Pa. The hand calculation allows 10⁻¹² cm³ and 10⁻⁹ J for direct arithmetic. These tolerances concern numerical resolution only.

The [occupied state regressions](../@simulation/test/mixture/MixtureTests.cpp) reuse fixed inventories from the Fe and Mg₂SiO₄ laws. They check numerical recovery and rejection at domain limits separately from the analytic controls. Allow 0.05 Pa and 10⁻⁶ K for propagation through pressure-dependent material bounds and phase endpoints, while requiring the input volume and energy unchanged. Summing the reported component volumes without compensation allows two more epsilons than the solver's volume budget. Each component's two phase masses must add to its input mass within two epsilons.

A separate round-trip sweep uses B mass fractions 0, 10⁻¹², 0.3 and 1, total mass 1 kg, and 41 linearly spaced pressures including both bounds. At each pressure try 41 temperatures from 1000 to 3000 K in steps of 50 K plus the two transition temperatures. Assign liquid mass fraction 0.33333 at any active discontinuity. With the test laws above, 7052 forward and inverse pairs on macOS arm64 reached maximum absolute discrepancies of 0.000397 Pa and 2.10 × 10⁻¹¹ K (rounded up). This checks numerical consistency only. Temperature limits, latent heat and pressure dependence for real materials require separate evidence.
