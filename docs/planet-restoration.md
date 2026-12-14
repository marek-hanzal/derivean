# Restoring a production planet

[The engine adapter](../@engine/src/planet-restoration/fn/PlanetRestoration.hpp)
captures one retained status. Its sample supplies the S01 fields and S03 time
together. The snapshot supplies each owner's layer of origin and the mixing
algorithm version. The run supplies its seed, initial refinement and mixing
amplitude. The [v2 archive](planet-archive.md) records the producing run.
Gameplay requires physics graph 3 and an empty continuation. A change to
the continuation type requires an explicit codec and validation.

## Validate the saved boundary

At Deep Time step k the matter revision is k + 1. Entry to Day Time keeps that
revision and exact instant. A positive Day Time interval requires a newer
revision and later exact time. The saved clock retains N. Recovery never runs
S06 initialization, S08 mixing or a positive physical interval.

The production graph begins with 200, 800 or 3,200 tetrahedra. Both capture and
recovery check the actual count against the initial count and the run's
[refinement allowance](../@engine/src/planet-run/fn/PlanetDerivation.cpp).
At k = 0 the counts must match. The [connectivity check](../@engine/src/planet-restoration/fn/ArchivedLayout.cpp)
uses the ordered [S06 faces](../@simulation/src/hydrostatic-geometry/fn/ShellSurface.cpp)
as vertex identities. All central tetrahedra share the coordinate origin.
Each inner face (a, b, c) joins an outer face (A, B, C) through the three
ordered tetrahedra (a, b, c, A), (b, c, A, B) and (c, A, B, C). Repeated
occurrences of one vertex must have identical coordinates and distinct
vertices must stay distinct. The actual relaxed S07 positions come entirely
from the archive and need no common radius. The initial momentum vanishes
point by point and no local field gradients are present.

After motion, a layer records material origin. The original S06 slots contain
one central tetrahedron per face and three per outer shell per face. S09e
retains the first child in that slot. Each additional child inherits its
parent's layer and component fractions. [Motion archive validation](motion-archive.md)
explains how the adapter checks the ordered edge partitions even after
the inserted vertices leave their original segments. Current volume,
pressure, energy density and radial distance can differ among descendants.

For every mixing amplitude the adapter sums Fe and Mg₂SiO₄ individually with
compensated arithmetic. Each must match its [S07](initial-planet.md) mass.
The same pass also totals the actual masses by layer of origin. S07
prescribes enclosed fractions (i / 4)³ at four radial boundaries. The
[layer projection](../@simulation/src/initial-equilibrium/fn/Project.cpp)
assigns individual densities and energies to the actual tetrahedra while
preserving layer mass shares of 1, 7, 19 and 37 over 64. The subsequent
[spatial relaxation](../@simulation/src/initial-equilibrium/fn/Relax.cpp)
changes the positions and energies while checking each owner's original
component masses exactly. S08 may change the Fe and Mg₂SiO₄ amounts in
each layer through exchange. It preserves
the total mass of each owner. Material motion preserves that total and
subdivision redistributes it within the same origin layer.

The [S07 solution](../@simulation/src/initial-equilibrium/schema/Solution.hpp)
distinguishes the pressure at an individual unmixed tetrahedron from the
pressure at a shell's half-mass location. The former can be checked against
unmixed S04 recovery at initialization. After S08 exchange the actual
composition, volume and energy supply S04. Even at k = 0 the archive stores
only the resulting S01 inventory. The reader never adds the radial profile
or a second copy of the pre-exchange inventory. Its S04 material column
checks every owner's volume, density, energy and phase masses against S01.
S05 uses those same owners and masses. Capture rejects a different source
object even when the fields have identical values. It also checks
[the snapshot binding](../@engine/src/planet-run/schema/Snapshot.hpp) of
the motion report to these fields. Replacing the report by a copy with
identical accelerations breaks that binding and prevents capture.

Let ε denote binary64 epsilon and d the number of owners added. The relative
mass allowance is 2⁻⁴⁰ + (32 + d) ε. It includes the enforced S07 projection
allowance of 2⁻⁴⁰, S08 exchange allowance of 16 ε and 16 ε for compensated
reductions, conversion and composition of the bounds. Each generation rounds a
positive restricted mass once from its exact share. At most d generations
contribute along one lineage. Even at 9,600 added owners the product of those
half-epsilon errors differs from unity by less than d ε for d > 0.
Zero mixing amplitude also requires the S07 fractions at every point within
(8 + d) ε absolute for the two mass products, sum, quotient, comparison and
restriction. A global stock check alone would miss a local exchange.

The moving graph accepts affine momentum, with uniform component and internal
energy densities within each owner. It checks that the motion integrals are
representable. S01 checks the actual volumes, affine extrema and overlapping
interiors. A valid checksum alone cannot authorize an invalid state. A single
boundary cannot establish the history of energy and impulse transfers.

## Rebuild and publish

At every boundary including k = 0, [the motion layout](../@simulation/src/planet-motion-field/fn/MotionLayout.cpp)
uses the actual axis-aligned bounds of all current corners. The
cell width is the largest axis span of a current support, with up to 27
references per current owner. Capture checks the live layout against this
rule. Recovery rebuilds entries in stored owner order and checks overlaps
through S01. It keeps every actual child, including its contacts and gaps.

A zero-duration call to the production motion evaluator recovers S04 material
states, S05 mechanics and the two instantaneous acceleration contributions.
A separate read measures [the surface reference](../@world/src/surface-height/fn/SurfaceHeight.cpp)
from the mass-weighted centroids and total occupied volume. Neither the
coordinate origin nor any reference shell sets that center or radius.
Both reads consume the same validated S01 view. The snapshot retains these fields together. Previous
interval work, balances, retry state and pending commands are transient.
The [restart checks](planet-restart.md) compare the derived columns and
continuation in a separate process.

The candidate remains private until [storage](planet-storage.md) publishes
it. Its new local identity skips the archived origin when the next identity
would collide. It is paused, with both targets at the saved boundary and
a separate origin containing the saved run identity, matter revision and
exact clock. A rejected load leaves the current run active.
