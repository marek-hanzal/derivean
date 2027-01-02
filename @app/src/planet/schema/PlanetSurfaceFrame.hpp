#pragma once

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleState.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::application {

struct PlanetSurfaceFrame {
    bool active = false;
    bool mapOverlayOpen = false;
    bool flatMap = false;
    bool liveTimePlaying = true;
    engine::liveSurfaceTime::DayNightTimeScalePreset dayNightTimeScalePreset =
        engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    engine::liveSurfaceTime::DayNightTimeScalePreset resumedDayNightTimeScalePreset =
        engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    bool temporalAntialiasingEnabled = true;
    bool hasActiveSurfaceFlow = false;
    std::size_t dayTimeJumpPresetIndex = defaultSurfaceDayTimeJumpPresetIndex;
    double localElapsedSeconds = 0.0;
    double localSurfacePhysicsElapsedSeconds = 0.0;
    render::world::SurfaceFlashlightMode flashlightMode = render::world::SurfaceFlashlightMode::Off;
    double cruiseMetersPerSecond = engine::surfaceExplorer::flightMetersPerSecond;
    double groundElevationMeters = 0.0;
    double surfaceSkinTemperatureKelvin = 0.0;
    double surfaceIronMassFraction = 0.0;
    bool hasSurfaceIronMassFraction = false;
    double surfaceLiquidMassFraction = 0.0;
    double surfaceWaterDepthMeters = 0.0;
    double surfaceSeaIceFraction = 0.0;
    bool thermalCycleActive = false;
    engine::surfaceThermalCycle::SurfaceThermalCycleState thermalCycle{};
    double localGravityMetersPerSecondSquared = 9.81;
    std::uint64_t surfaceRevision = 0U;
    std::uint64_t surfaceLandingGeneration = 0U;
    std::size_t activeTerrainTileCount = 0U;
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> relief;
    std::optional<render::world::SurfaceLocationMarker> playerMarker{};
    std::shared_ptr<const std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance>> dynamicVoxels;
    std::shared_ptr<const std::vector<engine::seismicMechanics::VolumetricPlumeInstance>> volumetricPlumes;
    glm::dvec3 seismicCameraDisplacementChartMeters{0.0, 0.0, 0.0};
    double seismicPeakGroundAccelerationMetersPerSecondSquared = 0.0;
    double latestSeismicMagnitude = 0.0;
    std::size_t activeSeismicWaveCount = 0U;
    std::size_t activeFissureCount = 0U;
    std::size_t activeRockfallBoulderCount = 0U;
    std::size_t activeVolumetricPlumeCount = 0U;
    std::optional<engine::surfaceBolides::ActiveInboundBolideWarning> activeInboundBolide{};
    std::optional<engine::seismicMechanics::ActiveFaultForecast> nearestActiveFault{};
    bool surfaceInspectorVisible = false;
    std::uint64_t surfaceInspectionReportRevision = 0U;
    std::shared_ptr<const engine::surfaceInspection::SurfacePointInspectionReport> surfaceInspectionReport;
};

} // namespace derivean::application
