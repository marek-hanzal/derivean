#pragma once

#include "camera/type/ViewMode.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

#include <cstdint>

namespace derivean::engine::world {

struct FrameDiagnosticReport {
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;
    bool isSimulationPaused = false;
    bool isWalkModeEnabled = true;

    double frameRateFramesPerSecond = 0.0;
    double simulationStepMilliseconds = 0.0;
    double meshBuildMilliseconds = 0.0;
    std::uint32_t renderedQuadCount = 0U;

    simulation::planet::PlanetDiagnostics planetDiagnostics;
    voxel::SurfaceAnchor landedAnchor;

    double cascadeMaximumVolumeDrift = 0.0;
    double cascadeMaximumCourantNumber = 0.0;

    bool hasInspectedPlanetCell = false;
    simulation::planet::PlanetCellSample inspectedPlanetCell;

    voxel::VoxelColumnSample inspectedVoxelColumn;
};

} // namespace derivean::engine::world
