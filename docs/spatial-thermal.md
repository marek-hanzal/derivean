# Spatial thermodynamic readings

[The point reader](../@simulation/src/spatial-thermal/fn/ReadThermalPoint.hpp) and
[the box reader](../@simulation/src/spatial-thermal/fn/ReadThermalVolume.hpp)
borrow the immutable S04 column and its source from the same committed state.
The source is compared by identity because two sessions can have the same
numeric revision. Each state uses its source inventory's point index. The
readers check the source and length before indexing. Occupied homogeneous
readings also check the cached state's purpose, volume, energy, density and
component phase masses at the contributing indices. The caller supplies the
verified column together with its actual source. The query creates no new
authoritative state.

## Point and one-sided traces

Use the S09d [point or one-sided sample](spatial-queries.md#point-and-volume)
for local component densities, total density and internal energy density.
The point reader supplies local temperature in K, pressure in Pa and each
component's liquid mass per occupied m³. A homogeneous thermodynamic element
uses the S04 equilibrium published with its inventory. Divide a phase mass
from that equilibrium by the full element volume to obtain its local phase
density.

An affine local sample uses its actual component and energy densities with one
m³ as a normalization for the S04 inversion. The [S04 balances](mixture.md)
scale with the extensive inputs. The existing inversion therefore gives the
same intensive variables for any common positive scaling that is representable
at the required accuracy. S04 still checks its applicable domain and resolves
any phase coexistence. See the [credited Fe](credits.md#pure-iron-equilibrium)
and [Mg₂SiO₄](credits.md#condensed-magnesium-silicate) material models for the law's
physical evidence and limits. A geometrically occupied trace of exactly zero
density and a geometric vacuum both have an absent thermal result. Failed S09d
sampling or an unsupported S04 inversion returns an error.

## Box integrals

Let \(V_i\) be the actual intersection volume with element \(i\), \(V_i^\ast\)
its full volume and \(f_i=V_i/V_i^\ast\). The [S09d analytic volume
query](spatial-queries.md#point-and-volume) supplies the clipped volumes
and sums the conserved fields in rational arithmetic before rounding.
A shared face with zero intersection volume contributes zero. The
[polyhedral integration reference](credits.md#geometry-and-numerical-methods)
is Powell and Abel, §3.3, equations 3.2 and 3.3 with all monomial
exponents zero for the volume of each simplex.

For thermodynamically homogeneous elements use the already resolved S04
equilibrium separately on every positive intersection. If \(m_i\) denotes the
full element mass, \(m^\ell_{ic}\) the full liquid mass of component \(c\), and
\(T_i,p_i\) the temperature and pressure, the box publishes

- liquid kilograms of component \(c\), \(\sum_i f_i m^\ell_{ic}\)
- mass-weighted temperature in K, \(\sum_i f_i m_i T_i/\sum_i f_i m_i\)
- occupied-volume-weighted pressure in Pa, \(\sum_i V_i p_i/\sum_i V_i\)

The S09d result also carries component kilograms, signed internal joules,
linear momentum and occupied volume in m³. Compute composition with constituent
kilograms divided by total kilograms. Use total kilograms divided by occupied
m³ for material density. A bulk density over the query box instead divides by
the full box volume. For liquid mass fraction of the material, divide the sum
of liquid kilograms by the total material kilograms. For the melt fraction of
one component, use that component's total kilograms. See the [IUPAC mass
fraction definition](credits.md#geometry-and-numerical-methods).

The two means are diagnostic averages with separate denominators. An enclosing
vacuum has no temperature or pressure to weight. A box entirely in vacuum has
zero extensive amounts and absent intensive readings. A boundary between solid,
partially molten or liquid elements keeps the local phase masses as resolved
by S04. A box intersecting one homogeneous element preserves its temperature
and pressure exactly regardless of how much vacuum the box contains. Solving
once on the combined inventory models equilibration of the enclosed material.

Component mass and internal energy must be constant within each contributing
element for the thermal box result. Momentum alone can have a gradient and
is integrated by S09d. The spatial integral returns an error identifying any
positive-volume contributor with an affine mass or energy density. Even valid
S04 samples at selected coordinates cannot certify the interior of a general
affine element. It can contain a phase boundary or a region outside the covered
law and the existing inverse solver has no interval bounds for those regions.
Conserved-field box queries and supported coordinate samples remain available
independently. The production planet uses separate homogeneous elements.

The reader rounds the geometric intersection fractions and multiplies them by
S04 masses in binary64, then uses compensated accumulation. For ordinary
normalized binary64 operands, each rounded fraction and product contributes up
to one unit roundoff. Comparing those products to a separately rounded S09d
total also permits rounding of the accumulation and final total. A liquid
overshoot of at most four binary64 epsilons of its constituent mass is rounded
back to that mass. Greater overshoot fails the read. A positive contribution
or weight that underflows to zero also fails. Temperature and pressure are
accumulated with normalized weights to avoid products of planetary mass or
volume with absolute temperature or pressure.

## Independent phase and geometry controls

The [test-only laws](../@simulation/test/spatial-thermal/Control.hpp) give each
component a constant pressure-independent melting temperature and zero volume
change upon melting. These are synthetic inputs. Let \(q=p/(10^6\ {\rm Pa})-2\).
Use \(v_A=6-q\) and \(v_B=4-q\) m³/kg. Integration of \(du=-p\,dv\) at fixed
entropy gives \(10^6(2q+q^2/2)\) J/kg for compression.
See [Benjelloun, equation 25](credits.md#equilibrium-of-condensed-mixtures).
Add \(c(T-1800\ {\rm K})+x L\) for sensible energy and liquid mass share \(x\).
Use \((c,L,T_m)=(1000,400000,1800)\) for A and
\((2000,500000,2300)\) for B in J/(kg K), J/kg, and K. The entropy is
\(c\ln(T/1800\ {\rm K})+xL/T_m\). The law covers 1–4 MPa and 1000–3000 K.

Two 6 m³ tetrahedra share the face at X = 0 m. The negative X tetrahedron has
1 kg of A and −200,000 J, giving 2 MPa, 1600 K and zero melt. The positive X
one has 0.9 kg of A, 0.5 kg of B and 3,680,000 J, giving 3 MPa, 1800 K and
0.45 kg of A melt. B remains solid. A query covering both has 12 m³,
2.4 kg, 3,480,000 J, 0.45 kg liquid, 1716.666667 K and 2.5 MPa.
A fresh equilibrium of those totals would give \(q=7/12\) from volume
and about 0.679166667 kg of melt from energy. The same incorrect solution
would put the whole box at 1800 K. The negative control checks that difference.

Cut the two tetrahedra at X = −3 m and X = 1.5 m, preserving the other axes.
The excluded caps are similar tetrahedra with linear scales 1/2 and 3/4,
so the remaining fractions are 7/8 and 37/64. This supplies independent
expected volumes and masses for the second query scale. The phase check
uses 10⁻¹¹ kg absolute tolerance. The documented S04 energy and volume
residual budgets propagated through this control's compliance and 400 kJ/kg
jump give less than 10⁻¹¹ kg of uncertainty including mixed phase weights.
Geometry and conserved quantities allow 10⁻¹³ m³ or kg and 10⁻⁸ J for
binary64 rounding of the unit-scale geometry and the largest energy
contributions. The S04 intensive check allows 10⁻⁸ K and 10⁻⁶ Pa.
At the minimum compliance of 1 m³/(kg MPa), a 32-epsilon volume residual
on 6 m³ implies less than 5 × 10⁻⁸ Pa on one kilogram. The pressure
effect on energy is bounded by the specific volume and a 1000 J/(kg K)
minimum heat capacity in this fixture.

A separate affine-energy element has fixed density 1/6 kg/m³ and
\(u_{\rm density}=100000 (X-1.5)\) J/m³ with X in metres. At X = 0.5,
2 and 3 m its local S04 solutions are 1200, 1800 and 2300 K with liquid
shares 0, 3/4 and 1. At X = 5 m it requires 3500 K and fails the S04
domain check. An otherwise equivalent momentum-only gradient leaves
temperature unchanged while moving linear momentum within the box.
The tests also check one-sided traces, a zero-density trace, vacuum,
source identity and ordered states.

Run `mise run test-core --only spatialThermal` and
`mise run test-integration --only spatialThermal`.
