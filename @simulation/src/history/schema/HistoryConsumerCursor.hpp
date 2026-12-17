#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::history {

struct HistoryConsumerCursor {
    std::uint64_t consumerIdentifier = 0U;
    std::size_t nextRecordIndex = 0U;
    std::uint64_t lastConsumedSubstep = 0U;

    bool operator==(const HistoryConsumerCursor&) const = default;
};

} // namespace derivean::simulation::history
