#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/QuasiStaticBedrockSnapshot.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::simulation::planetEvolution::detail {

// Captures the committed unloaded bedrock elevation (including committed flexure) and Airy crustal mass contribution
// at the start of a sub-asthenospheric substep with exact 1T == NT determinism.
[[nodiscard]] QuasiStaticBedrockSnapshot captureQuasiStaticBedrockSnapshot(const planetColumns::PlanetColumns& columns,
                                                                           core::WorkQueue* workQueue);

// Refreshes basalt/felsic thicknesses and applies strictly incremental O(dt) Airy crustal and water-load elevation
// changes over the captured solid-bedrock baseline while preserving committed flexural deflection and exact zero mean.
void refreshQuasiStaticBedrockElevation(planetColumns::PlanetColumns& columns,
                                        const QuasiStaticBedrockSnapshot& snapshot, core::WorkQueue* workQueue);

} // namespace derivean::simulation::planetEvolution::detail
