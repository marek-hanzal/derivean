# Condensed matter at a material point

The [public functions](../@simulation/src/thermodynamics/fn/Mixture.hpp) belong to
`derivean::simulation::thermodynamics`. They borrow their inputs for one call.
The [world inventory](matter.md#committed-inventory) supplies component kilograms,
occupied cubic metres and signed internal joules. Use a single material point even
when other points share its index cell. An empty reading has no thermodynamic state.
Bulk velocity, kinetic energy, neighbouring gaps and the query volume never enter.

## Component contract

Bind each positive mass to exactly one [law](../@simulation/src/thermodynamics/schema/ComponentLaw.hpp)
by its [stable world key](../@simulation/src/thermodynamics/constant/ComponentKeys.hpp).
`ironLaw()` owns Fe and `forsteriteLaw()` owns the bulk Mg₂SiO₄ composition across
all its mineral assemblages. A key survives phase changes. Keep each law and its
reference fixed for the lifetime of the inventory. Both functions in a law must be
present, deterministic and safe for concurrent calls.

Reject duplicate component or law keys, nonfinite quantities, negative masses,
nonpositive total mass, volume or absolute temperature and malformed bounds.
Skip zero masses when intersecting the laws' domains. Use the same key order
and compensated mass sum as the [point query](matter.md#intersections-and-balances).

Use SI binary64 throughout. Each law owns the conversion from its source units
and documents one energy origin and one entropy origin per component, including
the reference state, phase and offsets. Keep these origins fixed across pressure,
temperature, phases, transfers and both evaluation purposes. Align branches before
returning a value. Resetting each branch independently would lose transition
energy and entropy. The [reference convention and units](credits.md#condensed-matter-interface)
allow different origins for separately conserved components. A constant shift
of one component's specific energy by `a` shifts every inventory and parcel
containing its mass `m` by `m a` joules. The corresponding entropy rule uses J/K.
Neither shift changes the recovered pressure, temperature or phase split.

The pressure bounds delimit the occupied-volume search in Pa. At fixed pressure
`temperatureRange` gives finite inclusive bounds in K and strictly increasing,
distinct branch temperatures within them. Include solid transitions, the solidus
and the liquidus where covered. List a coincident boundary once. Evaluate the
returned temperatures themselves to find jumps. The law must return the same
boundary on repeated calls. Bounds alone never certify a state. Both calls must
reject uncovered regimes with a reason, including gaps in validity. Never bracket
through a gap or clamp inputs to the nearest supported state.

At a [three-branch Fe intersection](iron.md#stable-crossings), list the last
supported binary64 temperature below the excluded interval and the first one
above it as separate branch boundaries. Both have unique states. No
coexistence share connects them. The ordered searches for [entropy](isentropic.md)
and [enthalpy](mixture.md#recovering-pressure-and-temperature) can therefore
use either supported interval independently. A target strictly between the
edge values requires an interior evaluation. Every such temperature fails
with `unsupportedState` before a residual can update the search or supply a
state. The endpoints alone never authorize interpolation of material across
the gap. A direct temperature request inside it fails the same way.

At given pressure and temperature, `evaluate` returns the following data.

- `PhaseProperties` describes **one kilogram of the entire component**.
  The liquid mass fraction lies in [0, 1]. Each volume is that phase's contribution
  in m³ per kilogram of the whole component, already weighted. An absent phase
  contributes zero volume and a present phase contributes positive volume.
  Internal energy in J/kg and entropy in J/(kg·K) include both phases and the
  transition contributions exactly once. At fixed pressure use Δu = Δh − p Δv.
- A unique equilibrium fills only `lower`, including a unique partial melt
  anywhere inside a melting interval. The law determines the fraction there.
- At a discontinuity `lower` and `upper` are the two complete limiting states on
  heating at **the same pressure and temperature**. Supply both only when any
  mass split between those endpoints is admissible. For upper mass share `x` in
  [0, 1], combine each of the five quantities as `(1 − x) lower + x upper`.
  This follows by adding contributions from two portions of the same bulk
  composition. It interpolates no temperatures. The liquid fraction can jump
  from zero to a partial value, or remain zero across a solid transition.
  [Forsterite experiments](credits.md#condensed-matter-interface) motivate this
  distinction.
- At the [Mg₂SiO₄ solidus intersection](mixture.md#two-solids-and-a-melt),
  `intermediateSolid` supplies a third state at that same pressure and
  temperature. The two independent mass shares require two independent
  constraints in the interior. Reject equilibria beyond this representation.

## Solving and publication

For unresolved material sharing pressure and temperature, assume separate,
nonreacting inventories with additive volumes, energies and entropies. This game
approximation omits interaction and mixing terms. Multiply each specific
contribution by its component mass once. Divide total entropy by total mass.
Return phase masses and volumes by component key, in ascending order. Their
sums recover each input mass and the occupied volume. Density is total mass
divided by occupied volume. Derive phase fractions with the corresponding mass
or volume denominator. Never discard a positive trace component.

1. `evaluateAtPressureAndTemperature` returns the required volume and internal
   energy. Each constraint specifies liquid mass divided by that component's
   mass, or the **total** internal energy in J for the entire input. Enforce all
   supplied constraints together. Reject duplicate keys, absent components,
   out-of-range fractions and contradictory data. A fraction that is identical
   at both endpoints leaves their relative amounts undetermined.
2. `recoverFromVolumeAndEnergy` solves both balances jointly for an occupied
   point, including any free endpoint shares. It has no access to a previous
   split, pressure, reference profile or proposed geometry. Return a result only
   if the balances and domain checks identify one equilibrium.
3. Use `ambiguousState` for multiple admissible solutions and identify the
   unresolved keys. Distinguish invalid input, an unknown component, an
   unsupported physical state and numerical failure. Include the failing
   conditions and units in the reason. The graph binding adds the point,
   composition and original inputs to the execution failure.

The default purpose is `occupiedVolume`. Only the explicit `condensedReference`
call at 0 Pa may evaluate the [profile reference](https://github.com/marek-hanzal/derivean/issues/468#issuecomment-7682966990)
outside the occupied pressure bounds, within the law's documented condensed
range. Carry the purpose in the result. For the [initial profile](https://github.com/marek-hanzal/derivean/issues/471)
the caller supplies 30% Fe and 70% Mg₂SiO₄ by mass and 2,400 K, and reads the
mixture's specific entropy. This reference neither sets the energy zero nor
establishes surface stability in vacuum. Never publish it as an occupied point.

Use each law's finite lower bound in J/kg in the same energy reference for the
[transfer budget](architecture.md#transfer-ownership-and-balances). Sum the
remaining component masses times their bounds in J. This necessary check cannot
replace evaluation of the resulting stocks at their actual volumes. Recompute
affected points from the joint settlement before any dependent read, and check
the combined candidate before publication. Reject the whole sample on failure,
including significant vaporization outside coverage. Retain all matter, momentum,
energy and time at the last committed revision. Diagnostics and rendering use
the retained material fields and point index from one revision.
