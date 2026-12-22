#include "planet/fn/BolideTargetSampling.hpp"
#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/service/PlanetControl.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InjectBolideImpactHeat.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <algorithm>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

using namespace engine::surfaceBolides;
using namespace engine::surfaceExplorer;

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

    synchronizeLiveSurfaceBolideSystem(
        *liveHazards_.liveBolideSystem, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
        gravityMetersPerSecondSquared, escapeVelocityMetersPerSecond, currentTimestamp,
        ExactBolideTimestamp{snapshot.columns()->impactCraters.elapsedBombardmentWholeSeconds,
                             snapshot.columns()->impactCraters.elapsedBombardmentFractionalSeconds});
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
    const ExactBolideTimestamp targetTimestamp = computeEffectiveBolideTimestamp(snapshot);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
    const glm::dvec3 observerDirectionUnit =
        surfaceGroundDirection(surface.explorer, snapshot.reference.meanSurfaceRadiusMeters);
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);
    const auto sampleTargetAtDirection = [&](const core::Vector3Double& directionUnit) {
        return sampleSnapshotImpactTargetProperties(snapshot, gravityMetersPerSecondSquared,
                                                    escapeVelocityMetersPerSecond, directionUnit);
    };
    const core::Vector3Double observerUnit{observerDirectionUnit.x, observerDirectionUnit.y, observerDirectionUnit.z};
    auto outcome = advanceLiveSurfaceBolideSystem(
        *liveHazards_.liveBolideSystem, targetTimestamp, *surface.relief, sampleTargetAtDirection(observerUnit),
        sharedBolideSpeciesCatalog(), observerDirectionUnit, atmosphericPressureScale,
        liveHazards_.liveBolideSystem->forcedWatchEventIdentifier, nullptr, sampleTargetAtDirection);
    if (auto committed = commitLiveSurfaceBolideHistoryBatch(run_, *liveHazards_.liveBolideSystem, outcome);
        !committed) {
        return std::unexpected(std::move(committed.error()));
    }

    if (outcome.craterLedgerChanged || outcome.thermalCoolingBucketChanged) {
        const auto previousRelief = surface.relief;
        surface.relief = attachLiveBolideCraterLedger(surface.relief, liveHazards_.liveBolideSystem->craterLedger);
        if (outcome.craterLedgerChanged) {
            craterExcavatedOut = true;
            if (!surface.explorer.flying && previousRelief && surface.relief) {
                reconcileSurfaceSupport(surface.explorer, snapshot.reference.meanSurfaceRadiusMeters, *previousRelief,
                                        *surface.relief);
            }
            if (surfaceFlow_.store) {
                if (auto* activePatch = engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(*surfaceFlow_.store);
                    activePatch != nullptr && activePatch->hasActiveMobileFlow) {
                    bool heatedAnyCell = false;
                    for (const auto& newCrater : outcome.newlyImpactedCraters) {
                        heatedAnyCell |= engine::surfaceFlowPatch::injectBolideImpactHeatIntoSurfaceFlowPatch(
                            *activePatch, newCrater);
                    }
                    if (heatedAnyCell) {
                        activePatch->snapshot = engine::surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(*activePatch);
                        surface.relief = attachLocalSurfaceFlowSnapshot(surface.relief, activePatch->snapshot);
                    }
                }
            }
        }
    }
    if (!outcome.newlyImpactedEvents.empty() || !outcome.landedIntoLiquidEjecta.empty()) {
        if (auto coupled = coupleBolideImpactsToSeismicsAndFlow(snapshot, outcome); !coupled) {
            return coupled;
        }
    }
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
    auto instances = std::make_shared<std::vector<DynamicSurfaceVoxelInstance>>();
    if (liveHazards_.liveBolideSystem) {
        collectDynamicSurfaceVoxelInstances(*liveHazards_.liveBolideSystem, observerWorld, *instances);
        const glm::dvec3 observerDirectionUnit = surfaceGroundDirection(surface.explorer, radiusMeters);
        surface.activeInboundBolide =
            findNearbyInboundBolideWarning(*liveHazards_.liveBolideSystem, observerDirectionUnit);
    } else {
        surface.activeInboundBolide.reset();
    }
    if (liveHazards_.liveSeismicSystem) {
        const auto& seismicSystem = *liveHazards_.liveSeismicSystem;
        engine::seismicMechanics::appendRockfallDynamicVoxelInstances(seismicSystem, *instances);
        auto plumes = std::make_shared<std::vector<engine::seismicMechanics::VolumetricPlumeInstance>>();
        engine::seismicMechanics::collectActiveVolumetricPlumeInstances(seismicSystem, *plumes);
        surface.activeVolumetricPlumeCount = plumes->size();
        surface.volumetricPlumes = plumes->empty() ? nullptr : std::move(plumes);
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
    surface.dynamicVoxels = instances->empty() ? nullptr : std::move(instances);
}

} // namespace derivean::application
