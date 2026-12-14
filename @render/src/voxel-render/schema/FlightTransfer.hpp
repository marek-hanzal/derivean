#pragma once
#include <cstddef>

namespace derivean::render {
// Logical device payload. SDL may retain an already released allocation for unfinished submissions.
struct FlightTransfer {
    std::size_t uploadedBytes = 0;
    std::size_t residentBytes = 0;
    std::size_t uploadedPages = 0;
    std::size_t reusedPages = 0;
    std::size_t uploadedRegions = 0;
    std::size_t reusedRegions = 0;
    std::size_t releasedRegions = 0;
};
} // namespace derivean::render
