#pragma once
#include <optional>

namespace derivean::world {

// Signed distance towards the other wall, absent if the normal misses the finite face interior.
// Distances within projection roundoff count as zero. Only two positive distances certify a gap.
struct FaultClearance {
    std::optional<double> firstMeters;
    std::optional<double> secondMeters;
    bool insideOpening{};
};

} // namespace derivean::world
