# Storing a committed planet

The controller accepts one storage operation at a time. Before accepting
a save, it takes a nonblocking, exclusive filesystem reservation for the slot
and then captures the run identity, configuration and immutable snapshot
returned by a single observation of [the run](planet-run.md). The saved boundary
identifies the matter revision, clock mode and exact time. A pending simulation
step, target and retry are command state. The saved physical fields come from
the snapshot.

The game and local MCP use the same storage worker. It encodes and writes
the retained state or reads, verifies and reconstructs a candidate.
Production slots require [archive format v2](planet-archive.md) and gameplay
physics graph 3. Other versions fail before reconstruction. The worker reports
the error and keeps the current run active. The archive and file reader share a 64 MiB ceiling.
The [restart tests](planet-restart.md) exercise the production archive and
file functions with moving matter and exact physical time. [`checkPlanetStorage`](../@engine/test/planet-storage/CheckPlanetStorage.cpp)
exercises the controller and worker with a test codec.

The codec supplies the physical schema and reconstruction for its snapshot
type. For loading, the worker supplies the candidate's new
local run identity. The decoder returns that identity in both the status and the
snapshot. The decoder also returns the file's source identity, revision and
exact clock in `RunStatus::origin`. An accepted save reports the retained revision
while pending and confirms success after file replacement. A successful load
reports its archive revision.

The worker holds the save reservation through encoding and atomic file
replacement. A competing writer to the same slot receives an immediate
error. The worker releases the reservation before reporting completion,
including on failure. The next accepted save uses its own committed boundary
regardless of the revision currently stored in the slot.

Publication checks that the current run still has the identity present at
load acceptance. On success the run swaps the candidate under its command
lock and pauses at the recovered boundary. A fresh start supersedes a pending
load. Advancing the same run while a load is being prepared is allowed.
Once replaced, a late result of the old run can no longer publish.

Each accepted request gets a monotonically increasing number within the
controller. `savePlanet(path)` and `loadPlanet(path)` return that number.
`read()` observes the run and its latest operation together. An operation is
pending until the worker finishes, followed by either success or an error.
A failure during load leaves the current run active. The caller can retry
by submitting another request after the operation settles.

The first available local identity is the superseded run's identity plus one.
When it equals the archive's origin identity, the decoder skips it using
`planetRun::restoredRunIdentity(firstAvailable, originRunIdentity)`. It
constructs the snapshot under the resulting local identity. The separate
`origin` record retains the identity that originally committed the file.

The desktop calls `pump()` between command dispatch and frame preparation
to publish a completed load. The pump exchanges status and cancellation handles
under the run lock. The storage worker retires the superseded state and requests
cooperative cancellation after publication. This keeps reconstruction and
destruction of the previous snapshot outside desktop locks. A prepared load
keeps its operation pending until the pump either installs or rejects it.
The completed operation includes the byte count on success. During orderly
shutdown, the controller waits for an accepted save to succeed or fail and
discards any unpublished load.

The application prepares its storage directories and passes an absolute,
validated slot path to the controller. Standalone tests pass paths under an
isolated test directory.
