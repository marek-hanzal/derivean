#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

bool compactActiveRegionShiftHistoryIfFullyEvicted(
    SurfaceRegionPersistenceState& persistence,
    const GpuSimulationResources* resources = nullptr
) noexcept;

} // namespace derivean::render::simulation
