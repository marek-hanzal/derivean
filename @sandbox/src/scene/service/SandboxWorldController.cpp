// Cohesive Sandbox world lifecycle, scene placement, solar clock, weather presets, and thermal-cycle sampler (298
// lines).
#include "scene/service/SandboxWorldController.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "scene/fn/ApplySandboxWeatherPreset.hpp"
#include "scene/fn/ResolveSandboxEclipseSky.hpp"
#include "scene/fn/ResolveSandboxScenePose.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/BuildSurfaceThermalCycleContext.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "surface-session/fn/SampleSurfaceExplorerGroundReadings.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"
#include "world/fn/ExtractPlanetAtmosphericRenderingState.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <utility>

namespace derivean::sandbox {

SandboxWorldController::Result SandboxWorldController::initialize(const SandboxRuntimeOptions& options) {
    if (!workQueue_) {
        workQueue_ = std::make_shared<core::WorkQueue>(engine::workerPool::computeInteractiveWorkQueueThreadCount(),
                                                       core::threading::ThreadQualityOfService::PerformanceCore);
    }

    engine::planetRun::Configuration configuration{};
    configuration.seed = options.seed;
    configuration.surfaceRefinements = options.surfaceRefinements;
    configuration.stepCount = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.targetStep = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = engine::sandboxPlanet::defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;

    auto initializedSnapshot = engine::planetRun::PlanetModel::initialize(configuration, 1U, {}, *workQueue_);
    if (!initializedSnapshot) {
        return std::unexpected(std::move(initializedSnapshot.error()));
    }

    auto preparedRelief =
        engine::surfaceExplorer::prepareSurfaceRelief(**initializedSnapshot, nullptr, workQueue_.get());
    if (!preparedRelief) {
        return std::unexpected("Could not prepare Voronoi surface relief for Sandbox planet.");
    }

    configuration_ = configuration;
    snapshot_ = std::move(*initializedSnapshot);
    relief_ = std::move(preparedRelief);
    surfaceCollision_ = std::make_unique<engine::surfaceExplorer::SurfacePlayerCollision>();

    const double radiusMeters = snapshot_->reference.meanSurfaceRadiusMeters;
    const double planetMassKilograms =
        snapshot_->columns() != nullptr ? snapshot_->columns()->parameters.totalMassKilograms : 5.97217e24;
    localGravityMetersPerSecondSquared_ =
        (simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * planetMassKilograms) /
        std::max(radiusMeters * radiusMeters, 1.0);

    const double balanceTemperature = snapshot_->balance.meanSurfaceTemperatureKelvin;
    meanSurfaceTemperatureKelvin_ =
        (std::isfinite(balanceTemperature) && balanceTemperature > 0.0) ? balanceTemperature : 288.0;
    if (snapshot_->columns() != nullptr) {
        baseAtmosphericRendering_ =
            render::world::extractPlanetAtmosphericRenderingState(*snapshot_->columns(), meanSurfaceTemperatureKelvin_);
        atmosphericRendering_ = baseAtmosphericRendering_;
    }

    if (options.initialChecklistIdentifier) {
        const auto resolvedChecklist = findSandboxChecklistItemIndexByIdentifier(*options.initialChecklistIdentifier);
        if (!resolvedChecklist) {
            return std::unexpected("Unknown initial sandbox checklist identifier: " +
                                   *options.initialChecklistIdentifier);
        }
        return selectChecklistItem(*resolvedChecklist, 0U);
    }

    std::size_t startingSceneIndex = 0U;
    if (options.initialSceneIdentifier) {
        const auto resolvedIndex = findSandboxSceneIndexByIdentifier(*options.initialSceneIdentifier);
        if (!resolvedIndex) {
            return std::unexpected("Unknown initial sandbox scene identifier: " + *options.initialSceneIdentifier);
        }
        startingSceneIndex = *resolvedIndex;
    }
    return selectScene(startingSceneIndex);
}

SandboxWorldController::Result SandboxWorldController::selectScene(
    std::size_t sceneIndex, std::optional<SandboxLightingPreset> lightingOverride, std::optional<bool> flyingOverride,
    std::optional<double> altitudeOverrideMeters, std::optional<double> yawOverrideRadians,
    std::optional<double> pitchOverrideRadians) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    if (sceneIndex >= sandboxSceneCount) {
        return std::unexpected("Sandbox scene index out of range.");
    }
    if (altitudeOverrideMeters && (!std::isfinite(*altitudeOverrideMeters) || *altitudeOverrideMeters < 0.0)) {
        return std::unexpected("Altitude must be finite and nonnegative.");
    }

    const SandboxSceneDescriptor& sceneDescriptor = lookupSandboxScene(sceneIndex);
    const auto directionVector = simulation::sphere::computeDirectionFromGeographicDegrees(
        sceneDescriptor.latitudeDegrees, sceneDescriptor.longitudeDegrees);
    const glm::dvec3 unitDirection = glm::normalize(
        glm::dvec3{directionVector.coordinateX, directionVector.coordinateY, directionVector.coordinateZ});

    if (surfaceCollision_ != nullptr) {
        surfaceCollision_->invalidateTerrain();
    }

    const double radiusMeters = planetRadiusMeters();
    explorer_ = engine::surfaceExplorer::placeSurfaceExplorer(unitDirection);
    const double yawRadians = (yawOverrideRadians && std::isfinite(*yawOverrideRadians))
                                  ? *yawOverrideRadians
                                  : sceneDescriptor.defaultYawRadians;
    const double pitchRadians = (pitchOverrideRadians && std::isfinite(*pitchOverrideRadians))
                                    ? *pitchOverrideRadians
                                    : sceneDescriptor.defaultPitchRadians;
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    explorer_.yawRadians = std::remainder(yawRadians, 2.0 * std::numbers::pi);
    explorer_.pitchRadians = std::clamp(pitchRadians, -pitchLimitRadians, pitchLimitRadians);

    const double targetAltitudeMeters = std::min(altitudeOverrideMeters.value_or(sceneDescriptor.defaultAltitudeMeters),
                                                 engine::surfaceExplorer::maximumSurfaceAltitudeMeters);
    const bool targetFlying = flyingOverride.value_or(sceneDescriptor.defaultFlying) || targetAltitudeMeters > 0.0;
    explorer_.flying = targetFlying;
    explorer_.altitudeMeters = targetAltitudeMeters;
    engine::surfaceExplorer::settleSurfaceLanding(explorer_, radiusMeters, *relief_);
    explorer_.flying = targetFlying;
    explorer_.altitudeMeters = targetAltitudeMeters;

    activeSceneIndex_ = sceneIndex;
    activeLightingPreset_ = lightingOverride.value_or(sceneDescriptor.defaultLightingPreset);
    volumetricFogDensityMultiplier_ = 1.0f;
    activeEclipseMode_ = SandboxEclipseMode::None;
    checklistState_.checklistSceneActive = false;
    requestedHighDynamicRangePreference_.reset();
    activeVolumetricPlumes_.clear();
    activeDynamicVoxels_.clear();
    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    localElapsedSeconds_ =
        resolveSandboxSolarElapsedSeconds(snapshot_->sample->time, astronomySeed, unitDirection, activeLightingPreset_);
    pendingInitialVolumetricSettle_ = !targetFlying;
    ++surfaceLandingGeneration_;
    refreshGroundReadings();
    refreshAtmosphericRendering();
    return {};
}

SandboxWorldController::Result SandboxWorldController::resetActiveScenePose() {
    if (checklistState_.checklistSceneActive) {
        return selectChecklistItem(checklistState_.activeItemIndex, checklistState_.activeVariantIndex);
    }
    return selectScene(activeSceneIndex_);
}

SandboxWorldController::Result SandboxWorldController::teleportGeographic(
    double latitudeDegrees, double longitudeDegrees, std::optional<double> altitudeOverrideMeters) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    if (!std::isfinite(latitudeDegrees) || !std::isfinite(longitudeDegrees) || latitudeDegrees < -90.0 ||
        latitudeDegrees > 90.0) {
        return std::unexpected("Latitude must be in [-90, 90] and longitude must be finite.");
    }
    if (altitudeOverrideMeters && (!std::isfinite(*altitudeOverrideMeters) || *altitudeOverrideMeters < 0.0)) {
        return std::unexpected("Altitude must be finite and nonnegative.");
    }

    const auto directionVector =
        simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
    const glm::dvec3 unitDirection = glm::normalize(
        glm::dvec3{directionVector.coordinateX, directionVector.coordinateY, directionVector.coordinateZ});
    const double preservedYaw = explorer_.yawRadians;
    const double preservedPitch = explorer_.pitchRadians;
    const bool preservedFlying = explorer_.flying;
    const double targetAltitude = std::min(altitudeOverrideMeters.value_or(explorer_.altitudeMeters),
                                           engine::surfaceExplorer::maximumSurfaceAltitudeMeters);

    if (surfaceCollision_ != nullptr) {
        surfaceCollision_->invalidateTerrain();
    }
    explorer_ = engine::surfaceExplorer::placeSurfaceExplorer(unitDirection);
    explorer_.yawRadians = preservedYaw;
    explorer_.pitchRadians = preservedPitch;
    explorer_.flying = preservedFlying || targetAltitude > 0.0;
    explorer_.altitudeMeters = targetAltitude;
    engine::surfaceExplorer::settleSurfaceLanding(explorer_, planetRadiusMeters(), *relief_);
    explorer_.flying = preservedFlying || targetAltitude > 0.0;
    explorer_.altitudeMeters = targetAltitude;
    pendingInitialVolumetricSettle_ = !explorer_.flying;
    ++surfaceLandingGeneration_;
    refreshGroundReadings();
    refreshAtmosphericRendering();
    return {};
}

SandboxWorldController::Result SandboxWorldController::setLightingPreset(SandboxLightingPreset preset) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    activeLightingPreset_ = preset;
    const glm::dvec3 unitDirection = engine::surfaceExplorer::surfaceExplorerDirection(explorer_, planetRadiusMeters());
    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    const double currentSeasonalDayOffset = std::floor(std::max(0.0, localElapsedSeconds_) / 86'400.0);
    localElapsedSeconds_ = resolveSandboxSolarElapsedSeconds(snapshot_->sample->time, astronomySeed, unitDirection,
                                                             preset, currentSeasonalDayOffset);
    refreshGroundReadings();
    return {};
}

SandboxWorldController::Result SandboxWorldController::setWeatherPreset(SandboxWeatherPreset preset) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    activeWeatherPreset_ = preset;
    refreshAtmosphericRendering();
    return {};
}

SandboxWorldController::Result SandboxWorldController::advanceSolarTimeSeconds(double deltaSeconds) {
    if (!std::isfinite(deltaSeconds) || deltaSeconds <= 0.0) {
        return std::unexpected("Solar time advance must be finite and positive.");
    }
    localElapsedSeconds_ += deltaSeconds;
    activeLightingPreset_ = SandboxLightingPreset::Custom;
    refreshGroundReadings();
    return {};
}

void SandboxWorldController::stepLiveTime(double deltaSeconds) noexcept {
    if (liveTimePlaying_ && std::isfinite(deltaSeconds) && deltaSeconds > 0.0) {
        localElapsedSeconds_ += deltaSeconds;
        refreshGroundReadings();
    }
}

double SandboxWorldController::solarElevationDegrees() const noexcept {
    if (!isInitialized()) {
        return 35.0;
    }
    const glm::dvec3 unitDirection = engine::surfaceExplorer::surfaceExplorerDirection(explorer_, planetRadiusMeters());
    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    return computeSandboxSolarElevationDegrees(snapshot_->sample->time, astronomySeed, unitDirection,
                                               localElapsedSeconds_);
}

render::world::SpaceSkyLayout SandboxWorldController::buildSpaceSkyLayout() const noexcept {
    if (!isInitialized()) {
        return {};
    }
    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    return resolveSandboxSpaceSky(snapshot_->sample->time, astronomySeed, localElapsedSeconds_, explorer_,
                                  relief_.get(), planetRadiusMeters(), meanSurfaceTemperatureKelvin_,
                                  atmosphericRendering_, activeEclipseMode_)
        .layout;
}

std::optional<engine::surfaceThermalCycle::SurfaceThermalCycleContext> SandboxWorldController::
    buildThermalCycleContext() const noexcept {
    if (!isInitialized()) {
        return std::nullopt;
    }
    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    return engine::surfaceSession::buildSurfaceThermalCycleContext(
        snapshot_->sample->time, localElapsedSeconds_, explorer_, relief_.get(), planetRadiusMeters(), astronomySeed);
}

void SandboxWorldController::refreshGroundReadings() noexcept {
    const auto thermalCycleContext = buildThermalCycleContext();
    const auto readings = engine::surfaceSession::sampleSurfaceExplorerGroundReadings(
        relief_.get(), explorer_, planetRadiusMeters(), snapshot_.get(),
        thermalCycleContext ? &*thermalCycleContext : nullptr);
    groundElevationMeters_ = readings.groundElevationMeters;
    surfaceSkinTemperatureKelvin_ = readings.surfaceSkinTemperatureKelvin;
    surfaceWaterDepthMeters_ = readings.surfaceWaterDepthMeters;
    surfaceSeaIceFraction_ = readings.surfaceSeaIceFraction;
    thermalCycleActive_ = readings.thermalCycleActive;
    thermalCycle_ = readings.thermalCycle;
}

void SandboxWorldController::refreshAtmosphericRendering() noexcept {
    atmosphericRendering_ =
        applySandboxWeatherPreset(baseAtmosphericRendering_, activeWeatherPreset_, groundElevationMeters_);
}

} // namespace derivean::sandbox
