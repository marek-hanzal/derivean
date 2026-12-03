#pragma once

#include <array>

namespace derivean::hydrology {

struct RiverExchange {
    // Source-equivalent m³ of felsic and basaltic bedrock (including basalt-equivalent
    // alteredCrust residue), then felsic and basaltic cover.
    std::array<double, 4> removedM3{};
    std::array<double, 2> depositedM3{}; // felsic, then basaltic cover

    bool operator==(const RiverExchange&) const = default;
};

} // namespace derivean::hydrology
