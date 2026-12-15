#pragma once
#include <cstddef>

namespace derivean::render {
// Logical terrain payload. Charged bytes include retirements until submitted work finishes.
struct FlightTransfer {
    std::size_t uploadedBytes = 0;
    std::size_t residentBytes = 0;
    std::size_t chargedBytes = 0;
    std::size_t retainedBytes = 0;
    bool waitedForRetirement = false;
    std::size_t uploadedPages = 0;
    std::size_t reusedPages = 0;
    std::size_t uploadedRegions = 0;
    std::size_t reusedRegions = 0;
    std::size_t releasedRegions = 0;
};
} // namespace derivean::render
