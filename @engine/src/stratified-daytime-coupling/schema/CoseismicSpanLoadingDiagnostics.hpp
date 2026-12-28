#pragma once

#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Collapse, fracturing, and debris-record telemetry emitted by one coseismic loading stage.
struct CoseismicSpanLoadingDiagnostics {
    std::uint64_t collapsedSpanCount = 0U;
    std::uint64_t fracturedSpanCount = 0U;
    std::vector<CollapsedDebrisRecord> collapsedDebrisRecords{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
