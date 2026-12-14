# Component energy in the year-zero exchange

## What moves with a kilogram

Each occupied point starts with [S01](matter.md) component kilograms, a tetrahedron,
internal energy in joules and zero momentum. Use the [S04 equilibrium](mixture.md)
recovered for **that point** before any withdrawal. The two dry constituents share
pressure and temperature locally. Each retains its [Fe](iron.md) or
[Mg₂SiO₄](forsterite.md) energy reference.

[Benjelloun, §4 equation 23 and §5 equations 39–44](credits.md#equilibrium-of-condensed-mixtures)
give the mass-weighted internal energy of immiscible constituents and the weighting
at phase coexistence. With specific energies in J/kg and masses in kg,

```text
U = m_Fe u_Fe + m_silicate u_silicate
u_i = (1 − x) u_lower + x u_upper
u_upper − u_lower = T (s_upper − s_lower) − p (v_upper − v_lower)
```

Here x is the mass share of the upper endpoint of a transition within component i.
The volume term uses Pa and m³/kg. The entropy term uses K and J/(kg K). The
latent enthalpy includes expansion work. Adding latent heat separately would
count the transformation twice. An endpoint can contain both solid and melt,
and a solid transition can have zero liquid mass on both sides.

[S04](../@simulation/src/mixture/fn/ComponentStates.cpp) retains its resolved
`specificInternalEnergyJoulesPerKilogram` on each
[component](../@simulation/src/thermodynamics/schema/ComponentPhases.hpp).
This is the same value used in the solver's extensive sum after it selects the
phase shares. It is derived on each recovery. S01 stores only the total energy
of a point. Use that original total, including the [inverse solver's rounding
residual](mixture.md#recovering-pressure-and-temperature), as the starting balance.
Reconstructing it by multiplying and summing the reported specific energies can
change it even with zero transfer.

For a matched mass d in kg from Fe donor A and silicate donor B,

```text
ΔU_A = d (u_silicate,B − u_Fe,A)
ΔU_B = −ΔU_A
```

The game assumption is that each outgoing kilogram samples its component's
local phase mixture proportionally. Every matched withdrawal reads the same
source state. This constructs initial conditions at fixed occupied volumes
without a transport history, external heat, pressure work across the point
boundary, mixing enthalpy, chemical reactions or momentum transfer. These
identities give no experimental calibration for the regional distribution or
for thermal relaxation. All material limits remain those of S04.

## Validation before publication

[Source extraction](../@simulation/src/initial-mixing-material/fn/Material.cpp)
takes the occupied S04 results in point order. It matches volume, density and
signed joules exactly to S01 and matches the positive component keys and their
phase masses. Allow two binary64 epsilons of that component's kilograms for
forming and adding the two phase masses. A zero or absent component has no
S04 entry and no available withdrawal. Its inventory slot carries zero J/kg
only as an unused value. A 0 Pa reference cannot supply occupied material.

After settlement, `verify` reads both sets of S01 columns independently of the
request list. It requires the same four ordered corner positions, the exact S01
mass and density, and zero momentum at **each** point. The point has uniform
mass density, so these checks also preserve the spatial distribution inside it.
A changed final bit in point mass is sufficient for rejection.

Sum Fe, Mg₂SiO₄ and signed joules separately in stable point order using the
[S01 compensated sum](../@world/src/matter/fn/MaterialTotals.hpp)
([Ogita, Rump and Oishi](credits.md#exact-geometry-of-repeated-gravity-pairs),
algorithms 3.1 and 4.1). For each global difference use an acceptance limit
of 16 binary64 epsilons times its scale. Use that component's original mass,
so an initially absent component has zero allowance. Use the larger of the two
sums of absolute point energies to cover cancellation in either state. The
budget allows rounding of the stored contributions, preservation of the
rounded point mass, and both compensated reductions. It is a numerical rejection
criterion for these finite inventories. No residual is distributed to a point.

The [graph](../@engine/src/seeded-planet/schema/InitializationBindings.hpp)
then [inverts S04](../@engine/src/initial-planet/fn/RecoverMaterial.hpp) using
the candidate's actual kilograms, volume and internal energy at each point.
Each worker calls the same inverse as
[serial recovery](../@simulation/src/hydrostatic-material/fn/Material.cpp).
No shell, previous temperature or source phase assignment supplies a result.
The graph checks gravity separately and can reject a balanced exchange if
any occupied state is unsupported.

## Independent checks

Run `mise run test-integration --only mixingMaterial` and
`.out/simulation/simulation-tests --only mixingMaterial --verbose`.
The [two-point check](../@simulation/test/initial-mixing-material/MaterialTests.cpp)
assembles volumes and energies from the S04 endpoint laws, then checks the
recovered specific energy independently through T Δs − p Δv. This tests the
mixture and transfer calculation, with the endpoint laws held fixed.

| Input at coexistence | Expected specific internal energy (J/kg) |
| --- | ---: |
| 10 GPa, 3 kg Fe with upper mass share 1/4 in a 10 kg point | 1,367,909.215534 |
| 10 GPa, 14 kg Mg₂SiO₄ with upper mass share 1/2 in a 20 kg point | 842,995.302020 |
| 23 GPa, 1 kg Mg₂SiO₄ with upper solid share 3/8 and no melt | 57,922.076448 |

The 10 GPa case exchanges 1/8 kg each way. A loses 65,614.239189 J and B gains
the same energy. Their pressures change at identical pre- and post-exchange
densities. Allow 10⁻⁵ J/kg for the endpoint identities and inverse recovery,
above the [Fe](iron.md#reproduction-and-numerical-tolerances) and
[silicate](forsterite.md) direct boundary checks of 10⁻⁶ and 2 × 10⁻⁶ J/kg.
Two such allowances times 1/8 kg give 2.5 × 10⁻⁶ J. The total check uses
3 × 10⁻⁶ J including rounding of the point energy. These tolerances concern
numerical accuracy only.

A second pair starts at 1 GPa and 2000 K, each point containing 1 kg of a
single component. A complete swap passes the extensive checks. S04 rejects
point 0 with Fe in the original silicate volume of 0.0003321445331356257 m³
at approximately 1,563,381.48 J. The input survives. Other
[rejection checks](../@simulation/test/initial-mixing-material/Rejections.cpp)
change geometry at constant volume, apply opposite impulses and inject mass
or energy independently.

## Projection check

On macOS arm64 at `0faef89a`, prepare the default S07 parameters, solve four
radial shells, project with one surface refinement and zero empty margin, then
assemble S01 and recover S04 serially. For each row, use the same source with
`inventories`, `propose` at 3,000,000 m, `exchange`, S01 assembly, `verify`
and a fresh recovery. This checks the material path separately from graph
publication. For each of the 800 occupied points measure

```text
r = |Σ m_i u_i − U| / max(|U|, Σ |m_i u_i|, pV)
```

| Seed | Amplitude | Requests | Points with changed Fe | Maximum r |
| ---: | ---: | ---: | ---: | ---: |
| 42 | 0 | 0 | 0 | 5.659 × 10⁻¹⁵ |
| 0 | 0.01 | 799 | 800 | 6.058 × 10⁻¹⁵ |
| 42 | 0.01 | 799 | 800 | 5.944 × 10⁻¹⁵ |
| 43 | 0.01 | 799 | 800 | 6.072 × 10⁻¹⁵ |

Maxima are rounded upward. All four runs gave the same compensated totals of
1.5229033500000001 × 10²⁴ kg Fe, 3.5534411500000002 × 10²⁴ kg Mg₂SiO₄
and 1.8086372763179061 × 10³¹ J. The residual compares the derived S04
components with stored joules at one point. The conservation check compares
the stored joules before and after the exchange.
