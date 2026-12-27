#pragma once

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

struct PlanetColumns;

// Non-owning refresh hook allowing surface-transport solvers (erosion, aeolian) to update crustal thicknesses and
// bedrock elevation using the caller's active isostatic or quasi-static bedrock policy without wiping active flexure.
struct BedrockElevationRefreshHook {
    void (*refreshFunction)(PlanetColumns& columns, core::WorkQueue* workQueue, const void* context) = nullptr;
    const void* context = nullptr;
};

} // namespace derivean::simulation::planetColumns
