# Thermodynamics across a transfer

The [point laws](thermodynamics.md) supply the only equilibrium calculation.
The [typed bindings](../@simulation/src/thermodynamic-graph/fn/PointThermodynamics.hpp)
use the same occupied-volume inverse for initialization checks, an interval's
starting inventory, each accepted transfer position, the combined private
candidate and a retained diagnostic reading.

## Point identity and publication

- Use one interacting group for the fixed set of volumes. A stock area is
  the S01 point index in this set. Bind the initial stocks and occupied volumes
  in that order. The latter come directly from the tetrahedra in m³. A gap
  contributes neither volume nor temperature to any point.
- The graph declares the component laws, point volumes and immutable arrays of
  thermodynamic states as distinct quantities. S02's existing stocks already
  carry composition, momentum and internal energy. Momentum participates in
  [transfer accounting](architecture.md#transfer-ownership-and-balances) only.
- Read `BeforeTransfer` from `InitialNode`. Send simultaneous requests through
  `BalanceNode` once. `SettledNode` depends on the resulting `PointSettlement`.
  Its `AfterTransfer` output has a different port type. A later calculation
  can read the new equilibrium in that pass before projection. If the balance
  includes several positions, every intermediate inventory must also pass
  recovery before it can finance another request.
- Project the settlement onto the private working points and call
  `validateCandidate` after combining changes. This path keeps each point's
  extent fixed. Emptying a point requires a geometry change and fails here.
  The graph never substitutes a reference state or moves an interface.
  Recovery failures carry the point, all component masses in kg, occupied m³,
  internal J and the solver's reason. S03 discards the attempt on rejection.
- [Read the committed fields](../@simulation/src/thermodynamic-graph/fn/ReadThermodynamics.hpp)
  with the same laws for the lifetime of the inventory. Keep the resulting
  view alive while consuming a pointer from `stateAt`. The point must belong
  to the identical retained field object. This survives an index rebuild.
  A different publication, even with the same revision number, cannot borrow
  the reading. No derived value is stored as law continuation.

## Energy budget

[IUPAC's sign convention and specific quantities](credits.md#energy-in-fixed-material-volumes)
give ΔU = q + w in J for the closed fixed-mass control. With fixed boundaries
and no other work, a prescribed gain of Q J for one point costs the other Q J.
Bulk kinetic energy is separate, following the [S03 decomposition](credits.md#sample-execution-and-transfers).
The inverse handles the entire energy of phase change. There is no additional
latent heat payment or constant-pressure correction.

For each source before simultaneous credits, the minimum allowed debit
remainder is the sum of remaining component kg times each law's lower bound
in J/kg. A change of reference by a J/kg for a component of mass m shifts
both its inventory and its bound by m a J. Either may be negative. This is
a necessary spending check. Validity still depends on the actual volume and
the full state. The signed accounting test uses a chosen reference with a
bound of −100 J/kg for 1 kg, starts at −80 J and checks spending 20 and 21 J.
It exercises the budget alone and makes no material prediction.

## Reproducing the control

Run `mise run test-engine`. The [same test-only cycle](../@engine/test/thermodynamic-graph/ThermalCycle.hpp)
supplies `runThermalCycle()` to the section target. Each frame has a retained
`matter` view. Use `frame.stateAt(section.fields, patch.point)` for a patch or
the corresponding point index from a spatial query.

The unit cube has one index cell. Each layer consists of six equal tetrahedra.
The donor occupies Z from 0 to 0.25 m, the target from 0.5 to 0.75 m and
the unchanged cover from 0.75 to 1 m. All span 0 to 1 m on X and Y. Read
the front at Y = 0, the section at Y = 0.5 m and the covered face at Z = 1 m.

At 10 GPa the control explicitly requests half-liquid Fe by mass at the
law's melting boundary. Its volume per kg fixes each donor and target mass.
The target starts 790 kJ/kg below that energy at that same specific volume.
The cover starts at 1 GPa and 1,000 K. The imposed pulse at the end of one
second and the reverse pulse at the end of the next exchange that energy
in six pairs. These are control inputs. They model neither spontaneous heat
flow across a gap nor mechanical equilibrium of an exposed body in vacuum.

The independent accounting checks use signed point changes and the sum over
the cube. The 32 binary64 epsilon allowance covers products, additions and
[transfer rounding](architecture.md#transfer-ownership-and-balances).
The geometric allowance is [S01's metre-scale integration tolerance](matter.md#precision-and-reproducibility).
Recovering the prescribed hot state within 10⁻⁷ in liquid fraction and relative
pressure checks numerical consistency only. Material validation belongs to
the component laws. A separate rejected trial adds 10¹⁵ J to a cover point
alongside the six ordinary transfers. The published handle, inventory and
clock must remain unchanged, and the next valid attempt must still succeed.
