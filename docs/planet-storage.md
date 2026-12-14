# Storing a committed planet

The controller accepts one storage operation at a time. A save holds the
run identity, configuration and immutable snapshot returned by a single
observation of [the run](planet-run.md). The saved boundary identifies the
matter revision, clock mode and exact time. A pending simulation step, target
and retry are command state. The saved physical fields come from the snapshot.

The storage worker encodes and writes the retained state or reads, verifies
and reconstructs a candidate. The game and the continuation tests use the same
worker and file path. The codec supplies the physical schema and reconstruction
for its snapshot type. For loading, the worker supplies the candidate's new
local run identity. The decoder returns that identity in both the status and the
snapshot. The decoder also returns the file's source identity, revision and
exact clock in `RunStatus::origin`. An accepted save reports the retained revision
while pending and confirms success after file replacement. A successful load
reports its archive revision.

Publication checks that the current run still has the identity present at
load acceptance. On success the run swaps the candidate under its command
lock and pauses at the recovered boundary. A fresh start supersedes a pending
load. Advancing the same run while a load is being prepared is allowed.
Once replaced, a late result of the old run can no longer publish.
