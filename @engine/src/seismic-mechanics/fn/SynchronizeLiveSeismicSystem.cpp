#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::seismicMechanics {
namespace {

void settleAirborneRockfallBouldersIntoLedger(LiveSeismicSystem& system,
                                              const surfaceBolides::ExactBolideTimestamp& safeTimestamp) {
    if (!system.seismicLedger && system.rockfallBoulders.empty()) {
        return;
    }
    auto updated = system.seismicLedger ? std::make_shared<LiveSeismicLedger>(*system.seismicLedger)
                                        : std::make_shared<LiveSeismicLedger>();
    bool settledAnyBoulder = false;
    for (const auto& boulder : system.rockfallBoulders) {
        if (!boulder.settled) {
            commitLandedRockfallBoulderIntoLedger(*updated, boulder, system.planetRadiusMeters, system.historyLedger,
                                                  system.sourceRunIdentity);
            settledAnyBoulder = true;
        }
    }
    if (settledAnyBoulder) {
        ++updated->ledgerRevision;
    }
    updated->currentTimestamp = safeTimestamp;
    system.seismicLedger = std::move(updated);
}

} // namespace

void synchronizeLiveSeismicSystem(LiveSeismicSystem& system, std::uint64_t runIdentity, std::uint64_t matterRevision,
                                  std::uint64_t planetSeed, double planetRadiusMeters,
                                  double surfaceGravityMetersPerSecondSquared,
                                  const surfaceBolides::ExactBolideTimestamp& currentTimestamp) {
    const bool runOrRevisionChanged =
        !system.initialized || system.sourceRunIdentity != runIdentity || system.sourceMatterRevision != matterRevision;
    const double deltaSeconds =
        system.initialized ? surfaceBolides::bolideTimestampDifferenceSeconds(currentTimestamp, system.currentTimestamp)
                           : 0.0;
    const bool clockJumped = !runOrRevisionChanged && (deltaSeconds < -1.0e-3 || deltaSeconds > 120.0);
    const surfaceBolides::ExactBolideTimestamp safeTimestamp =
        currentTimestamp.wholeSeconds < 0 ? surfaceBolides::ExactBolideTimestamp{0, 0.0} : currentTimestamp;

    if (runOrRevisionChanged) {
        const bool sameRun = system.initialized && system.sourceRunIdentity == runIdentity;
        system.sourceRunIdentity = runIdentity;
        system.sourceMatterRevision = matterRevision;
        system.planetSeed = planetSeed;
        system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
        system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
        system.currentTimestamp = safeTimestamp;
        system.activeWaves.clear();
        system.activePlumes.clear();
        system.latestObserverGroundMotion = {};
        if (!sameRun) {
            system.subsurfaceMeltDonors.clear();
            system.rockfallBoulders.clear();
            system.processedTectonicEventIdentifiers.clear();
            system.processedTectonicEventIdentifierIndex.clear();
            system.caughtUpRegionRecords.clear();
            system.seismicLedger.reset();
            system.latestStrongestMagnitude = 0.0;
            system.hasCaughtUpRegion = false;
        } else {
            // Preserve unconditional rockfall volume conservation and subsurface melt donor depletion across
            // same-run matter revisions so finite donor reservoirs never reset for free.
            settleAirborneRockfallBouldersIntoLedger(system, safeTimestamp);
            system.rockfallBoulders.clear();
        }
        system.initialized = true;
        ++system.visualRevision;
        return;
    }

    system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    if (clockJumped) {
        system.currentTimestamp = safeTimestamp;
        system.activeWaves.clear();
        settleAirborneRockfallBouldersIntoLedger(system, safeTimestamp);
        system.rockfallBoulders.clear();
        system.activePlumes.clear();
        system.latestObserverGroundMotion = {};
        ++system.visualRevision;
    }
}

void registerSeismicWaveEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent) {
    if (system.activeWaves.size() >= maximumActiveSeismicWaves) {
        system.activeWaves.erase(system.activeWaves.begin());
    }
    system.activeWaves.push_back(waveEvent);
    system.latestStrongestMagnitude = std::max(system.latestStrongestMagnitude, waveEvent.momentMagnitude);
    ++system.visualRevision;
}

void registerVolumetricPlumeTrack(LiveSeismicSystem& system, std::uint64_t eventIdentifier,
                                  const surfaceBolides::ExactBolideTimestamp& spawnTimestamp,
                                  const VolumetricPlumeInstance& instance) {
    if (system.activePlumes.size() >= maximumActiveVolumetricPlumes) {
        system.activePlumes.erase(system.activePlumes.begin());
    }
    ActiveVolumetricPlumeTrack track{
        .eventIdentifier = eventIdentifier,
        .spawnTimestamp = spawnTimestamp,
        .instance = instance,
    };
    track.instance.elapsedAgeSeconds = static_cast<float>(
        std::max(0.0, surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, spawnTimestamp)));
    system.activePlumes.push_back(std::move(track));
    ++system.visualRevision;
}

void appendRockfallDynamicVoxelInstances(const LiveSeismicSystem& system,
                                         std::vector<surfaceBolides::DynamicSurfaceVoxelInstance>& instancesOut) {
    instancesOut.reserve(instancesOut.size() + system.rockfallBoulders.size());
    for (const auto& boulder : system.rockfallBoulders) {
        if (boulder.settled) {
            continue;
        }
        instancesOut.push_back(surfaceBolides::DynamicSurfaceVoxelInstance{
            .worldPositionMeters = boulder.worldPositionMeters,
            .worldOrientation = boulder.voxelGridOrientation,
            .voxelEdgeMeters = boulder.voxelEdgeMeters,
            .matteAlbedoRgb = boulder.matteAlbedoRgb,
            .temperatureKelvin = boulder.temperatureKelvin,
            .materialSeed = boulder.materialSeed,
        });
    }
}

void collectActiveVolumetricPlumeInstances(const LiveSeismicSystem& system,
                                           std::vector<VolumetricPlumeInstance>& plumesOut) {
    plumesOut.clear();
    plumesOut.reserve(system.activePlumes.size());
    for (const auto& track : system.activePlumes) {
        if (track.instance.elapsedAgeSeconds < track.instance.totalLifetimeSeconds) {
            plumesOut.push_back(track.instance);
        }
    }
}

} // namespace derivean::engine::seismicMechanics
