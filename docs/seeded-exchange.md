# Pair settlement at year zero

[exchange](../@simulation/src/initial-mixing-exchange/fn/Exchange.hpp) takes one
[immutable source inventory](../@simulation/src/initial-mixing-exchange/schema/Inventory.hpp)
per [S01 point](matter.md#committed-inventory) in point order and all requests
for the same [year-zero scenario](initial-planet.md). A request identifies the
iron source, the silicate source and a common mass in kg. Both sources must exist
and be distinct. Each point needs finite nonnegative component masses, positive
finite total mass and finite signed energy values. Reject negative or nonfinite
requests. A zero request or an absent donor component contributes nothing to either
demand. Empty requests copy all three extensive quantities bit for bit.

## Shared stocks

The following proportional rule is a game assumption for assembling the initial
composition. It makes no prediction of transport rates, mixing duration or
chemical equilibration between points.

1. Sum the positive, funded requests for each point and each outgoing component.
   Only the original kilograms are available. An incoming parcel cannot fund
   another simultaneous request.
2. Visit requests in increasing order of iron source, silicate source and kg.
   Count repeated requests separately. Equal keys have identical effects.
   For a stock of mass M with total demand D, offer each request q its full mass
   when D ≤ M. Otherwise offer its proportional share q M / D.
3. Accept the smaller of the two offers for both legs. Leave the unused part
   of either offer in place. There is one simultaneous allocation, with no
   priority pass or reassignment of unused offers. For example, a 4 kg request
   with source fractions 1/2 and 1/4 exchanges 1 kg in each direction.

The [implementation](../@simulation/src/initial-mixing-exchange/fn/Exchange.cpp)
uses [Boost.Multiprecision integers](credits.md#geometry-and-numerical-methods).
Every finite binary64 input is an exact integer times 2⁻¹⁰⁷⁴ in its own unit.
For an oversubscribed stock let P denote the preceding demand in these integer
units. The offer is

```text
floor((P + q) M / D) − floor(P M / D)
```

This differs from the proportional share by less than 2⁻¹⁰⁷⁴ kg. The differences
telescope to M. Each offer lies between zero and q and all accepted withdrawals
together are bounded by M. No reserve or balancing point is needed. A positive
request with a funded share too small to receive one unit fails explicitly.
The sums are exact even if D exceeds the binary64 range. Sorting costs
O(R log R) comparisons for R requests. The temporary storage grows with the
number of points and requests.

## Energy and projection

Let A supply Fe and B supply Mg₂SiO₄. For accepted mass m in kg, the point
changes are

```text
ΔFe_A = −m        Δsilicate_A = +m       ΔU_A = m (u_silicate,B − u_Fe,A)
ΔFe_B = +m        Δsilicate_B = −m       ΔU_B = −ΔU_A
```

[Benjelloun, §4, equation 23](credits.md#equilibrium-of-condensed-mixtures)
gives the additive internal energy per unit mass at a common local pressure and
temperature. Apply this [S04 approximation](mixture.md) separately at each
source before any exchange. The signed specific energies in J/kg already
include phase contributions. The equation supplies no evidence for the
spatial pattern or the amount exchanged. The initial state has zero momentum.
No heat, work, kinetic energy or elapsed time is assigned to the exchange.

Accumulate opposite changes in integer units, using 2⁻²¹⁴⁸ J for energy
products. Add the original point energy before rounding once to nearest
binary64 with ties to even. Never reconstruct the initial energy from rounded
specific energies. The returned [allocation](../@simulation/src/initial-mixing-exchange/schema/Allocation.hpp)
contains only the updated kilograms and joules. Recover the new S04 state
from these values and the original occupied volume before publication.

For two components the [S01 mass](../@world/src/matter/fn/MaterialTotals.hpp)
is their correctly rounded sum. Require exact equality with that input sum
at every point. If rounding the two new masses independently misses it, retain
the smaller mass and subtract it from the original point total to obtain the
larger mass. If that difference rounds at a halfway boundary, take one adjacent
value of the smaller mass toward the required sum. Check the sum again.
This preserves the precision of a trace constituent as well as the mass
used by [S05](gravity.md) at the same occupied extent.

Reject the entire candidate on a negative mass, a changed point total, a lost
or reversed net component change before or after this projection, or an
unrepresentable energy result or net energy change. Diagnostics identify the
point and affected quantities. A zero net mass change can still carry a
nonzero energy change. No other point can absorb a rounding residual.
Check the independently summed component masses and signed energy in the
actual output fields before publication.

## Controls

Run `mise run test-core --only mixingExchange` and
`mise run test-integration --only mixingExchange`. For individual measurements
run `.out/simulation/simulation-tests --only mixingExchange --verbose`.

- The [core tests](../@simulation/test/initial-mixing-exchange/ExchangeTests.cpp)
  exchange 10 kg between the 1000 and 2000 kg controls in
  [S08](https://github.com/marek-hanzal/derivean/issues/472). Their invented
  1.2 and 2 MJ/kg yield exactly 1768 and 3512 MJ. All 120 permutations of
  five overlapping requests must give the same four expected allocations.
  Three requests of maximum binary64 magnitude together exhaust 1 kg.
- Test one representable step below, at and above exhaustion and two rounding
  ties, at scales 2⁻⁵⁰⁰, 1, 2⁶⁸ and 2⁵⁰⁰. Require the exact point mass.
  Allow eight binary64 epsilons of each absolute inventory sum for rounding
  the two endpoints, their mass complements, a possible one-spacing adjustment
  and independent summation. The 10¹⁷ and 10²² kg stocks reject an invisible
  32 kg transfer and exchange 2²³ kg exactly.
- The [integration test](../@simulation/test/initial-mixing-exchange/ExchangeIntegration.cpp)
  uses 1000 kg of Fe at 20 GPa and 2600 K and 1000 kg of silicate at 40 GPa
  and 3000 K. For a 10 kg exchange both S04 recoveries must succeed and change
  pressure and temperature. Compare the energy with an independent weighted
  sum of whole-source joules to four epsilons of their absolute sum for
  division, products and addition. The densities, S05 volume mechanics and
  gravitational energy must agree exactly. Exchanging all 1000 kg leaves
  both points outside S04 coverage at their fixed volumes. The source fields
  remain unchanged throughout.
