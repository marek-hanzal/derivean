#pragma once

namespace derivean {

// Threads worth giving to latency-critical parallel work (physics, nearby terrain, meshing):
// performance cores where the processor tells them apart, else all but two of its threads.
unsigned backgroundThreads();

// Threads suited for throughput/periodic background work (far cubes, clouds, weather, water flow):
// efficiency cores on hybrid CPUs (Apple Silicon / Intel hybrid), else a bounded share of CPU threads.
unsigned efficiencyThreads();

// Puts the calling thread ahead of the pools in the scheduler: the interactive class on macOS, the
// highest priority of a normal process on Windows. Whoever advances or renders the game calls it once.
void favourCallingThread();

// Assigns a human-readable OS thread name for profiling & crash diagnostics (macOS pthread_setname_np).
void nameCallingThread(const char* name);

} // namespace derivean
