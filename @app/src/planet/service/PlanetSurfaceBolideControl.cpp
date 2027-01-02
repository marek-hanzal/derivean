#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/BolideTargetSampling.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"
#include "surface-session/fn/StepLiveSurfaceHazards.hpp"

#include <algorithm>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

using namespace engine::surfaceBolides;
using namespace engine::surfaceExplorer;
using namespace engine::surfaceSession;

} // namespace

void PlanetControl::synchronizeLiveBolideState(const engine::planetRun::Snapshot& snapshot) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || snapshot.columns() == nullptr) {
        return;
    }
    if (!liveHazards_.liveBolideSystem) {
        liveHazards_.liveBolideSystem = std::make_unique<LiveSurfaceBolideSystem>();
    }
    const auto status = read();
    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : status.configuration.seed;
    const std::uint64_t matterRevision = snapshot.revision();
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);
    const ExactBolideTimestamp currentTimestamp = computeEffectiveBolideTimestamp(snapshot);
    const simulation::time::TimeMode currentTimeMode =
        snapshot.sample ? snapshot.sample->time.mode : simulation::time::TimeMode::DayTime;

    LiveSurfaceBolideStepOutcome settledOutcome{};
    const auto liveCommitGuard = run_.tryAcquireLiveHistoryCommitGuard();
    const bool allowTransientSettlement = static_cast<bool>(liveCommitGuard);
    const auto previousCraterLedger = liveHazards_.liveBolideSystem->craterLedger;
    const auto previousEjecta = liveHazards_.liveBolideSystem->ejectaVoxels;
    const auto previousTimestamp = liveHazards_.liveBolideSystem->currentTimestamp;
    synchronizeLiveSurfaceBolideSystem(
        *liveHazards_.liveBolideSystem, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
        gravityMetersPerSecondSquared, escapeVelocityMetersPerSecond, currentTimestamp,
        ExactBolideTimestamp{snapshot.columns()->impactCraters.elapsedBombardmentWholeSeconds,
                             snapshot.columns()->impactCraters.elapsedBombardmentFractionalSeconds},
        currentTimeMode, allowTransientSettlement ? &settledOutcome : nullptr, allowTransientSettlement);
    if (allowTransientSettlement && !settledOutcome.pendingHistoryEvents.empty()) {
        if (const auto commitResult =
                commitLiveSurfaceBolideHistoryBatch(run_, *liveHazards_.liveBolideSystem, settledOutcome);
            !commitResult) {
            liveHazards_.liveBolideSystem->craterLedger = previousCraterLedger;
            liveHazards_.liveBolideSystem->ejectaVoxels = previousEjecta;
            liveHazards_.liveBolideSystem->currentTimestamp = previousTimestamp;
        }
    }
    if (surface.relief) {
        surface.relief = attachLiveBolideCraterLedger(surface.relief, liveHazards_.liveBolideSystem->craterLedger);
    }
    refreshSurfaceDynamicBolidePresentation(snapshot);
}

PlanetControl::Result PlanetControl::advanceLiveBolideStateForStep(const engine::planetRun::Snapshot& snapshot,
                                                                   double deltaSeconds, bool& craterExcavatedOut) {
    craterExcavatedOut = false;
    auto& surface = surfaceSession_.surface;
    if (!surface.active || !surface.relief || !(deltaSeconds > 0.0)) {
        return {};
    }
    if (!liveHazards_.liveBolideSystem) {
        synchronizeLiveBolideState(snapshot);
    }
    const auto ensureSeismicSystem = [&]() -> engine::seismicMechanics::LiveSeismicSystem& {
        if (!liveHazards_.liveSeismicSystem) {
            synchronizeLiveSeismicState(snapshot);
        }
        return *liveHazards_.liveSeismicSystem;
    };
    const auto couplingTarget = makeSurfaceCouplingTarget(surfaceSession_, surfaceFlow_);
    auto stepped =
        advanceGuardedLiveBolideStep(run_, *liveHazards_.liveBolideSystem, ensureSeismicSystem, snapshot,
                                     computeEffectiveBolideTimestamp(snapshot), couplingTarget, deltaSeconds);
    if (!stepped) {
        return std::unexpected(std::move(stepped.error()));
    }
    craterExcavatedOut = stepped->bolideCraterExcavated;
    refreshSurfaceDynamicBolidePresentation(snapshot);
    return {};
}

void PlanetControl::refreshSurfaceDynamicBolidePresentation(const engine::planetRun::Snapshot& snapshot) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        surface.dynamicVoxels.reset();
        surface.volumetricPlumes.reset();
        surface.activeInboundBolide.reset();
        surface.seismicCameraDisplacementChartMeters = {0.0, 0.0, 0.0};
        surface.seismicPeakGroundAccelerationMetersPerSecondSquared = 0.0;
        surface.activeSeismicWaveCount = 0U;
        surface.activeFissureCount = 0U;
        surface.activeRockfallBoulderCount = 0U;
        surface.activeVolumetricPlumeCount = 0U;
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto surfaceView = readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
    const glm::dvec3 observerWorld =
        surfaceDirectionToWorld(surface.explorer, surfaceView.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    std::vector<DynamicSurfaceVoxelInstance> instances;
    if (liveHazards_.liveBolideSystem) {
        collectDynamicSurfaceVoxelInstances(*liveHazards_.liveBolideSystem, observerWorld, instances);
        const glm::dvec3 observerDirectionUnit = surfaceGroundDirection(surface.explorer, radiusMeters);
        surface.activeInboundBolide =
            findNearbyInboundBolideWarning(*liveHazards_.liveBolideSystem, observerDirectionUnit);
    } else {
        surface.activeInboundBolide.reset();
    }
    if (liveHazards_.liveSeismicSystem) {
        const auto& seismicSystem = *liveHazards_.liveSeismicSystem;
        engine::seismicMechanics::appendRockfallDynamicVoxelInstances(seismicSystem, instances);
        std::vector<engine::seismicMechanics::VolumetricPlumeInstance> plumes;
        engine::seismicMechanics::collectActiveVolumetricPlumeInstances(seismicSystem, plumes);
        surface.activeVolumetricPlumeCount = plumes.size();
        surface.volumetricPlumes =
            plumes.empty() ? nullptr
                           : std::make_shared<const std::vector<engine::seismicMechanics::VolumetricPlumeInstance>>(
                                 std::move(plumes));
        surface.seismicPeakGroundAccelerationMetersPerSecondSquared =
            seismicSystem.latestObserverGroundMotion.peakGroundAccelerationMetersPerSecondSquared;
        surface.latestSeismicMagnitude = seismicSystem.latestStrongestMagnitude;
        surface.activeSeismicWaveCount = seismicSystem.activeWaves.size();
        surface.activeFissureCount = seismicSystem.seismicLedger ? seismicSystem.seismicLedger->fissures.size() : 0U;
        surface.activeRockfallBoulderCount = seismicSystem.rockfallBoulders.size();
    } else {
        surface.volumetricPlumes.reset();
        surface.activeVolumetricPlumeCount = 0U;
        surface.seismicPeakGroundAccelerationMetersPerSecondSquared = 0.0;
        surface.activeSeismicWaveCount = 0U;
        surface.activeFissureCount = 0U;
        surface.activeRockfallBoulderCount = 0U;
    }
    surface.dynamicVoxels =
        instances.empty() ? nullptr
                          : std::make_shared<const std::vector<DynamicSurfaceVoxelInstance>>(std::move(instances));
}

} // namespace derivean::application
