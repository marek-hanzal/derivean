#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/QuasiStaticBedrockSnapshot.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetEvolution::detail {

// Allocation-reusing overload populating snapshotOut in place while retaining existing vector capacities.
void captureQuasiStaticBedrockSnapshotInto(const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue,
                                           QuasiStaticBedrockSnapshot& snapshotOut);

// Captures the committed unloaded unflexed bedrock elevation, Airy crustal mass contribution, and flexural deflection
// at the start of a sub-asthenospheric substep with exact 1T == NT determinism.
[[nodiscard]] QuasiStaticBedrockSnapshot captureQuasiStaticBedrockSnapshot(const planetColumns::PlanetColumns& columns,
                                                                           core::WorkQueue* workQueue);

// Refreshes basalt/felsic thicknesses and smoothly relaxes unflexed Pratt bedrock elevation from the captured baseline
// toward fresh Airy+Pratt isostatic equilibrium by priorBaselineRetentionFactor = exp(-dt / tau_asthen) while applying
// exact O(dt) Airy/water-load increments, preserving committed flexural deflection, and keeping exact zero mean.
void refreshQuasiStaticBedrockElevation(planetColumns::PlanetColumns& columns,
                                        const QuasiStaticBedrockSnapshot& snapshot, double priorBaselineRetentionFactor,
                                        core::WorkQueue* workQueue);

} // namespace derivean::simulation::planetEvolution::detail
