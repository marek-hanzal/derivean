# Spatial interaction execution

A contact law can use [`makeInteractionFluxLaw`](../@engine/src/interaction-execution/fn/MakeInteractionFluxLaw.hpp)
to supply the existing S09e `RefinementInputs::flux` field. The plan returns an expected sequence of
[`InteractionNeighborhoodQuery`](../@simulation/src/interaction-neighborhood/schema/InteractionNeighborhoodQuery.hpp)
values for the current immutable `MatterView` and S02 calculation occurrence. Fix the query count limit and the
law's accuracy controls with its other run parameters. The limit counts submitted queries before sorting or
dispatch. `@simulation` owns the interpretation of a query and the physical exchange rates. Work slots belong to
`@engine`.

The planner orders queries by owner and the binary64 representations of center, radius and all six bounds of the
contact crop. It reads identical queries once per evaluation. Workers receive the same immutable view and write
separate slots. Once the queue joins, the law receives the readings in that stable order and supplies one
`RefinementFluxBatch`. A contact proposal carries the reading's view and contact crop in
`RefinementContactSelection`. The adapter verifies that the law selects a crop read from the current view for
at least one of the endpoints. The [S09e settlement](refinement-flux.md) checks view identity again, reads the
physical patch inside the crop, and shares the same patch and time overlap across both owners. The [neighborhood](../@simulation/src/interaction-neighborhood/fn/ReadInteractionNeighborhood.hpp) search
sphere selects candidates and adds diagnostics. It does not define the applied area. Keep one physical rate for
each contact and exact time slice.

The law adapter borrows a synchronous neighborhood queue for as long as the law is registered. Supply a
different queue from the one executing the S03 node and budget both thread counts together. An accidental
recursive submission to the same `WorkQueue` throws before dispatch. The existing S03 failure handling discards
the attempt. The caller collects every completed slot before constructing a batch. No borrowed slot or callback
survives the queue submission.

The reading vector lasts for one law invocation. S03 may keep the finished proposal in its current pass while
paused. A private remap or temporal cut discards that pass. The next invocation computes new readings even when
an unchanged input keeps the same matter-view identity on a different substep. A replacement or competing
attempt revokes the old sample lease, independently of view, time or public revision equality. S03 validates the
lease after the worker batch and again before publication. A v2 restore reconstructs the view and index through
the [existing archive path](planet-archive.md). The next law invocation derives its neighborhoods from the
reconstructed view. The archive stores physical fields and continuation. Neighborhood queries and work slots
are transient.

The standalone `derivean-spatial-interaction-tests` target exercises one and several workers, reverse query and
slot order, and S03 pauses. It compares binary v2 snapshots and subsequent commits in Deep Time and Day Time.
Each run splits the root, checks that the second half sees the first half's private material change at the same
public revision, and compares the transferred energy to the prescribed time integral. The control replaces a
paused sample with its equal-clock archive restoration, rejects a contact crop read from the old view, and
retries a rejected recursive queue submission. The prescribed rates live in the standalone test sources.
