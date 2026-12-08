#pragma once

#include "astronomy/type/DoubleDoubleValue.hpp"
#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/type/ViewMode.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

#include "world/time/type/OrbitalTimeJump.hpp"

#include <cstdint>
#include <optional>

namespace derivean::engine::world {

struct FrameDiagnosticReport {
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;
    bool isSimulationPaused = false;
    bool isWalkModeEnabled = true;
    bool isLandingTransitionInProgress = false;
    double landingTransitionProgressFraction = 1.0;
    std::optional<OrbitalTimeJump> orbitalTimeJump;
    bool isOrbitalFlatMapEnabled = false;
    camera::OrbitalDiagnosticOverlayMode activeOrbitalDiagnosticOverlayMode =
        camera::OrbitalDiagnosticOverlayMode::NaturalSurface;

    double frameRateFramesPerSecond = 0.0;
    double framePreparationAndSubmissionMilliseconds = 0.0; // Previous iteration on the CPU, including waits.
    std::uint32_t gpuPlanetCellCount = 0U;
    std::uint32_t gpuSurfaceCellCount = 0U;
    std::uint32_t performanceCoreWorkerCount = 0U;
    std::uint32_t efficiencyCoreWorkerCount = 0U;

    simulation::time::SimulationClock worldElapsedSimulationClock{};
    std::uint64_t worldCompletedSimulationSteps = 0ULL;
    simulation::planet::PlanetDiagnostics planetDiagnostics;
    voxel::SurfaceAnchor landedAnchor;
    double playerLongitudeDegrees = 0.0;
    simulation::astronomy::DoubleDoubleValue worldElapsedMeanSolarDays{};

    bool hasInspectedPlanetCell = false;
    simulation::planet::PlanetCellSample inspectedPlanetCell;

    voxel::VoxelColumnSample inspectedVoxelColumn;
};

} // namespace derivean::engine::world
