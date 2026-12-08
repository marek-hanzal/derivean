#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "globe/type/GlobeRaycastHit.hpp"

#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

FrameDiagnosticReport buildFrameDiagnosticReport(
    const SimulationWorldState& worldState,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond,
    double framePreparationAndSubmissionMilliseconds,
    const globe::GlobeRaycastHit& orbitalGlobeHit
) noexcept {
    FrameDiagnosticReport report{};
    report.isSimulationPaused = worldState.isSimulationPaused;
    report.orbitalTimeJump = worldState.orbitalTimeJump;
    report.isOrbitalFlatMapEnabled = worldState.cameraState.orbitalFlatMapEnabled;
    report.activeOrbitalDiagnosticOverlayMode = worldState.cameraState.orbitalDiagnosticOverlayMode;
    report.frameRateFramesPerSecond = frameRateFramesPerSecond;
    report.framePreparationAndSubmissionMilliseconds = framePreparationAndSubmissionMilliseconds;
    report.gpuPlanetCellCount = worldState.planetGrid.totalCellCount;
    report.performanceCoreWorkerCount =
        worldState.performanceThreadPool ? worldState.performanceThreadPool->workerCount() : 0U;
    report.efficiencyCoreWorkerCount =
        worldState.efficiencyThreadPool ? worldState.efficiencyThreadPool->workerCount() : 0U;

    report.worldElapsedSimulationClock = readWorldSimulationClock(worldState);
    report.worldCompletedSimulationSteps = worldState.completedSimulationSteps;
    report.planetDiagnostics = worldState.latestPlanetDiagnostics;

    auto globeHit = orbitalGlobeHit;
    if (worldState.cameraState.orbitalFlatMapEnabled) {
        globeHit = globe::raycastOrbitalFlatMap(
            pointerNormalizedX,
            pointerNormalizedY,
            viewportAspectRatio,
            worldState.cameraState.orbitalFlatCenterLonRadians,
            worldState.cameraState.orbitalFlatCenterLatRadians,
            worldState.cameraState.orbitalFlatZoom
        );
    }
    if (globeHit.hasValidHit) {
        report.hasInspectedPlanetCell = true;
        report.inspectedPlanetCell = simulation::planet::samplePlanetAtDirection(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            globeHit.unitDirection
        );
    }

    return report;
}

} // namespace derivean::engine::world
