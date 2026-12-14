# Restoring a production planet

[The engine adapter](../@engine/src/planet-restoration/fn/PlanetRestoration.hpp)
captures one retained S09 status. The sample supplies S01 fields and S03 time
together. The snapshot supplies the ordered shell relationships and the mixing
algorithm version. The run supplies the original seed and selected surface
refinement. The archive identifies the run that produced the saved revision.
Targets, errors and the status of work in progress are transient. The
production graph has a `std::monostate` continuation and uses the empty
continuation representation of its archive schema. A change to this type
requires a codec and a continuation check.

The production graph currently retains the four-shell S09 partition.
The refinement determines point count. Central points follow their base face
order. Each subsequent shell has three tetrahedra per face in S06 order.
The adapter verifies the recorded shell relationships and matching interface
corners without regenerating the planet. The production schema constrains
these relationships. The archive's ordinary S01 representation also supports
unrelated geometries for other graph schemas.

Recovery uses the exact S03 clock. A Deep Time boundary at step k has matter
revision k + 1. The entry to Day Time retains that revision at the same instant.
Each accepted positive Day Time interval requires a newer revision and moves
the exact clock. The elapsed duration permits an arbitrary positive partition
into committed intervals. Seed and initialization version have no influence on
recovery. The selected refinement comes from the archive and is independent of
current game settings.

Using the archived point order and revision, S01 reconstructs its zero-margin
index from the greatest corner radius, widest point bounding span and capacity
of 27 references per point. The S01 constructor validates column values, coverage,
and overlaps. S04 recovers each point from its component masses, volume and
internal energy with the same Fe and forsterite laws as the S08 handoff. S05
integrates the same ordered tetrahedra and total masses. S08 reused the original
mechanical results only after verifying these inputs bit for bit. The S09
surface reference is measured on the resulting inventory. These quantities
have the same owners and inputs as in the running simulation.

The returned status remains private until the run owner accepts it. Its new
identity skips the archived origin when the next local identity would collide.
The status is paused, with both targets at the saved boundary and a separate
origin containing the saved run identity, matter revision and exact clock.
