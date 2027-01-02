#pragma once

#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "seismic-mechanics/schema/SubsurfaceMeltDonorReservoir.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"

#include <cstdint>
#include <flat_map>
#include <flat_set>
#include <memory>
#include <vector>

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::engine::seismicMechanics {

// Active timed 3D volumetric plume tracked in world space until elapsedAgeSeconds >= totalLifetimeSeconds.
struct ActiveVolumetricPlumeTrack {
    std::uint64_t eventIdentifier = 0U;
    liveSurfaceTime::ExactLiveSurfaceTimestamp spawnTimestamp{};
    VolumetricPlumeInstance instance{};
};

// Tracks the latest timestamp already replayed for permanent seismic scars near one caught-up surface region.
struct SeismicRegionCatchUpRecord {
    glm::dvec3 regionDirectionUnit{0.0, 1.0, 0.0};
    liveSurfaceTime::ExactLiveSurfaceTimestamp lastProcessedTimestamp{};
};

} // namespace derivean::engine::seismicMechanics

namespace derivean::simulation::history {
namespace detail {
extern template class PagedHistoryPageDirectory<std::uint64_t,
                                                engine::seismicMechanics::seismicProcessedEventHistoryRecordsPerPage>;
extern template class PagedHistoryPageDirectory<engine::seismicMechanics::SeismicRegionCatchUpRecord,
                                                engine::seismicMechanics::seismicCatchUpRegionHistoryRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<std::uint64_t,
                                          engine::seismicMechanics::seismicProcessedEventHistoryRecordsPerPage>;
extern template class PagedHistoryChannel<engine::seismicMechanics::SeismicRegionCatchUpRecord,
                                          engine::seismicMechanics::seismicCatchUpRegionHistoryRecordsPerPage>;
} // namespace derivean::simulation::history

namespace derivean::engine::seismicMechanics {

using ProcessedSeismicEventHistoryChannel =
    simulation::history::PagedHistoryChannel<std::uint64_t, seismicProcessedEventHistoryRecordsPerPage>;
using SeismicRegionCatchUpHistoryChannel =
    simulation::history::PagedHistoryChannel<SeismicRegionCatchUpRecord, seismicCatchUpRegionHistoryRecordsPerPage>;

using SubsurfaceMeltDonorLedger = std::flat_map<std::uint32_t, SubsurfaceMeltDonorReservoir>;

// Runtime Day-Time physical seismics, permanent brittle ground fissuring, Newmark rockfall boulders, and 3D plumes.
struct LiveSeismicSystem {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t planetSeed = 0U;
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    liveSurfaceTime::ExactLiveSurfaceTimestamp currentTimestamp{};
    simulation::time::TimeMode lastTimeMode = simulation::time::TimeMode::DeepTime;
    std::vector<SeismicWaveEvent> activeWaves;
    std::vector<ballisticVoxels::ActiveBallisticVoxel> rockfallBoulders;
    std::vector<ActiveVolumetricPlumeTrack> activePlumes;
    ProcessedSeismicEventHistoryChannel processedTectonicEventIdentifiers{};
    std::flat_set<std::uint64_t> processedTectonicEventIdentifierIndex{};
    SubsurfaceMeltDonorLedger subsurfaceMeltDonors;
    std::shared_ptr<const LiveSeismicLedger> seismicLedger;
    simulation::history::CausalHistoryLedger* historyLedger = nullptr;
    SeismicGroundMotionSample latestObserverGroundMotion{};
    double latestStrongestMagnitude = 0.0;
    std::uint64_t visualRevision = 0U;
    glm::dvec3 lastCatchUpRegionDirectionUnit{0.0, 1.0, 0.0};
    SeismicRegionCatchUpHistoryChannel caughtUpRegionRecords{};
    std::uint64_t caughtUpRegionsRunIdentity = 0U;
    bool hasCaughtUpRegion = false;
    bool initialized = false;
};

} // namespace derivean::engine::seismicMechanics
