#pragma once

#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetCellTopology.hpp"
#include "gpu/type/GpuPlanetEdgeGeometry.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include <vector>

namespace derivean::engine::gpu {

std::vector<GpuPlanetEdgeGeometry> buildGpuPlanetEdgeGeometry(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
);

std::vector<GpuPlanetCellTopology> buildGpuPlanetCellTopology(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& initialPlanetState
);

std::vector<GpuPlanetCellState> buildGpuPlanetInitialCellStates(
    const simulation::planet::PlanetState& planetState
);

std::vector<GpuPlanetMantleLayerState> buildGpuPlanetInitialMantleLayerStates(
    const simulation::planet::PlanetState& planetState
);

} // namespace derivean::engine::gpu
