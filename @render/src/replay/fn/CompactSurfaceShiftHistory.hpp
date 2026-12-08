#pragma once

#include "replay/type/SurfaceRegionPersistenceState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

bool compactActiveRegionShiftHistoryIfFullyEvicted(
    SurfaceRegionPersistenceState& persistence,
    const GpuSimulationResources* resources = nullptr
) noexcept;

} // namespace derivean::render::simulation
