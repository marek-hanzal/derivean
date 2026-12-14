# Restoring a production planet

[The engine adapter](../@engine/src/planet-restoration/fn/PlanetRestoration.hpp)
captures one retained S09 status. The sample supplies S01 fields and S03 time
together. The snapshot supplies each owner's layer and the mixing algorithm
version. The run supplies its seed, initial refinement and mixing amplitude.
The archive identifies the run that produced the saved revision. Targets,
errors and work in progress are transient. The production graph uses
`std::monostate` continuation with an empty archive representation. A change to
that type requires its own codec and validation.

## Validate the saved boundary

Recovery uses the exact S03 clock. A Deep Time boundary at step k has matter
revision k + 1. Entry to Day Time keeps that revision and instant. Each accepted
positive Day Time interval requires a newer revision and moves the exact clock.
The file records the original configuration. Recovery never performs S06
initialization or generates S08 mixing regions.

The production graph begins with 200, 800 or 3200 supports. It can partition
the two incident supports of a composition interface within its configured
point allowance. The saved actual tetrahedra supply the authoritative geometry
and their order defines S01 point identities. At initial time and with zero mixing
amplitude, the actual count must match the initial count. At a later boundary,
the count must fit the declared resolution and the graph's subdivision budget.
Zero amplitude also requires the uniform Fe and forsterite fractions of
[S07](initial-planet.md) at every point. The check allows
eight binary64 epsilons of absolute roundoff for the two mass products, sum,
quotient and subtraction. A false zero-amplitude claim cannot carry the
composition contrast that would trigger subdivision at the next boundary.

For an expanded inventory, the adapter infers the two parent supports from
the stored children and checks every corner against the exact S09e subdivision
rule. S09e retains the first child in its parent's slot and appends the remaining
groups in ascending parent index, independent of request order. The adapter
checks that the completed partitions share an original face in the same layer. Within each partition it checks the child volume limit, inherited layer
and component keys, and uniform component and internal energy densities. For the
density comparison it cross-multiplies the binary64 integrals by their exact
tetrahedral volumes. If each child can differ from its source by a relative
fraction r, their difference can be at most 2r/(1−r) times the larger absolute
value. Here r is the existing S09e restriction budget.

Production layer references must also match the adjacent radial boundaries
of the verified support. Layer counts follow from one central tetrahedron
and three per outer shell for every S06 face. These checks use the saved
geometry and allow any order of the undivided supports or layers. The inferred
coarse supports exist only while validating the file and deriving the index
layout. Generic v2 graphs and spatial controls can use other geometries and
affine fields. The production decoder reports an unsupported continuation
when it encounters spatial gradients, including gradients of momentum alone.

For every mixing amplitude, production capture and recovery sum each
constituent with compensated arithmetic. The Fe and Mg₂SiO₄ masses must agree
individually with the two mass products specified by [S07](initial-planet.md).
Composition exchange preserves both amounts. The relative allowance per
constituent is 2⁻⁴⁰ + 32 binary64 epsilons. This includes the enforced S07
projection allowance of 2⁻⁴⁰ and the S08 exchange allowance of 16 epsilons.
The last 16 epsilons cover one S09e partition of positive uniform inventories
by exact volume shares, rounding each child integral once, the compensated
reductions, and composition of the relative allowances. A shift from one
constituent to the other fails this check even when the total mass agrees.

Both production capture and recovery check that every tetrahedron has zero
momentum before proceeding. The graph at this version introduces no physical
motion, and opposite local impulses can sum to zero while carrying kinetic
energy and angular momentum. The general archive carries momentum for other
graphs. S01 checks dimensions, physical column values and overlapping interiors.
Recovery rejects missing children, wrong layer references, sibling inventories
that cannot come from a common uniform parent, and occupied states outside S04.
CRC detects a damaged envelope. A new valid CRC cannot make these failures
valid, but CRC provides no authentication of edits that satisfy the physical
and structural checks.

## Rebuild and publish

S09e preserves the original spatial layout during subdivision. The adapter
uses the verified original support extents to derive that same layout. Its
coverage uses the greatest corner radius, its cell width uses the widest
support bounding span, and it reserves 27 references per original support.
The run uses this capacity in its work budget. S01 rebuilds the entries for
the actual stored tetrahedra, keeping their order. Contacts and vacuum follow
from the actual geometry when read.

S04 recovers each occupied point from its component masses, volume and
internal energy with the Fe and forsterite laws selected by S08. S05 integrates
the same ordered tetrahedra and total masses. The S09 surface reference is
measured on the resulting inventory. Each derived column keeps the same
fields handle, so point numbers cannot bind results from a different revision.

The returned status remains private until the run owner accepts it. Its new
identity skips the archived origin when the next local identity would collide.
The status is paused, with both targets at the saved boundary and a separate
origin containing the saved run identity, matter revision and exact clock.
