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

The law adapter borrows a synchronous neighborhood queue. Keep it alive for all calls, including calls through
copied laws. Assign one submitter at a time and use an idle queue distinct from the queue executing the S03 node.
Budget both thread counts together. `WorkQueue` rejects recursive or overlapping submissions before dispatch
at any worker count, including empty batches. The existing S03 failure handling discards the attempt. The caller
collects every completed slot before constructing a batch. All callbacks and slots borrowed by the queue are
released when the submission returns.

A law may declare read footprints in `RefinementFluxBatch::reads`. Include the search region when the law uses
sphere candidates and any other region consulted directly. A law using contact traces can declare their crop.
S09e counts declared readers whose footprints intersect a repair. Every private spatial repair or temporal cut
discards the entire speculative proposal and reevaluates the law with the current view and occurrence. This
covers the read declarations and local energy exchanges even when zero declared readers intersected the repair.
The law may propose a local internal-to-kinetic exchange on a point from the current view without a contact or
neighborhood query. S09e checks the owner, finite amount, uniqueness and kinetic balance for the occurrence.

The reading vector lasts for one law invocation. S03 may keep the finished proposal in its current pass while
paused. The next invocation computes new readings even when an unchanged input keeps the same matter-view
identity on a different substep. A replacement or competing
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
retries a rejected recursive queue submission. The private remap control discards a speculative local energy
exchange and repeats the remote read with and without a declared footprint. A replacement during the callback
revokes the lease before S03 can collect that batch. An energy-only proposal can reach S09e with zero
neighborhood queries. The prescribed rates live in the standalone test sources.
