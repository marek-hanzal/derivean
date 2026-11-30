#pragma once

#include <array>

namespace derivean::sim {

struct SphereRiverExchange {
    // Source-equivalent m³ of felsic and basaltic bedrock, then felsic and basaltic cover.
    // Dense residue remains in the coarse erosion budget.
    std::array<double, 4> removedM3{};
    std::array<double, 2> depositedM3{}; // felsic, then basaltic cover

    bool operator==(const SphereRiverExchange&) const = default;
};

} // namespace derivean::sim
