#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"

static_assert(derivean::engine::seismicMechanics::seismicProcessedEventHistoryRecordsPerPage ==
              derivean::engine::surfaceBolides::bolideProcessedEventHistoryRecordsPerPage);

namespace derivean::simulation::history {
namespace detail {
template class PagedHistoryPageDirectory<engine::planetInterval::CommittedInterval,
                                         defaultPagedHistoryChannelRecordsPerPage>;
template class PagedHistoryPageDirectory<engine::depositedVoxelGrid::DepositedVoxelChartPatch,
                                         engine::depositedVoxelGrid::depositedVoxelPatchHistoryRecordsPerPage>;
template class PagedHistoryPageDirectory<engine::seismicMechanics::PersistentSeismicFissureEdit,
                                         engine::seismicMechanics::seismicFissureHistoryRecordsPerPage>;
template class PagedHistoryPageDirectory<engine::seismicMechanics::PersistentRockfallCarveEdit,
                                         engine::seismicMechanics::seismicRockfallCarveHistoryRecordsPerPage>;
template class PagedHistoryPageDirectory<std::uint64_t,
                                         engine::seismicMechanics::seismicProcessedEventHistoryRecordsPerPage>;
template class PagedHistoryPageDirectory<engine::seismicMechanics::SeismicRegionCatchUpRecord,
                                         engine::seismicMechanics::seismicCatchUpRegionHistoryRecordsPerPage>;
template class PagedHistoryPageDirectory<engine::surfaceBolides::PersistentBolideCraterEdit,
                                         engine::surfaceBolides::bolideCraterHistoryRecordsPerPage>;
} // namespace detail

template class PagedHistoryChannel<engine::planetInterval::CommittedInterval, defaultPagedHistoryChannelRecordsPerPage>;
template class PagedHistoryChannel<engine::depositedVoxelGrid::DepositedVoxelChartPatch,
                                   engine::depositedVoxelGrid::depositedVoxelPatchHistoryRecordsPerPage>;
template class PagedHistoryChannel<engine::seismicMechanics::PersistentSeismicFissureEdit,
                                   engine::seismicMechanics::seismicFissureHistoryRecordsPerPage>;
template class PagedHistoryChannel<engine::seismicMechanics::PersistentRockfallCarveEdit,
                                   engine::seismicMechanics::seismicRockfallCarveHistoryRecordsPerPage>;
template class PagedHistoryChannel<std::uint64_t, engine::seismicMechanics::seismicProcessedEventHistoryRecordsPerPage>;
template class PagedHistoryChannel<engine::seismicMechanics::SeismicRegionCatchUpRecord,
                                   engine::seismicMechanics::seismicCatchUpRegionHistoryRecordsPerPage>;
template class PagedHistoryChannel<engine::surfaceBolides::PersistentBolideCraterEdit,
                                   engine::surfaceBolides::bolideCraterHistoryRecordsPerPage>;
} // namespace derivean::simulation::history
