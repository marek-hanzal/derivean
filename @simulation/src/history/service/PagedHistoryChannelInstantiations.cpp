#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "history/service/CausalHistoryLedger.hpp"

namespace derivean::simulation::history {
namespace detail {
template class PagedHistoryPageDirectory<HistoryEventRecord, defaultPagedHistoryChannelRecordsPerPage>;
template class PagedHistoryPageDirectory<crustalImpacts::ImpactCraterRecord, defaultPagedHistoryChannelRecordsPerPage>;
} // namespace detail

template class PagedHistoryChannel<HistoryEventRecord, defaultPagedHistoryChannelRecordsPerPage>;
template class PagedHistoryChannel<crustalImpacts::ImpactCraterRecord, defaultPagedHistoryChannelRecordsPerPage>;
} // namespace derivean::simulation::history
