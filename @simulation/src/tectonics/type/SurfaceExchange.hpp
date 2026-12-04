#pragma once

#include <array>

namespace derivean::tectonics {

struct SurfaceExchange {
    // Source-equivalent m³ of felsic and basaltic bedrock (including basalt-equivalent
    // alteredCrust residue), then felsic and basaltic cover.
    std::array<double, 4> removedM3{};
    std::array<double, 2> depositedM3{}; // felsic, then basaltic cover

    bool operator==(const SurfaceExchange&) const = default;
};

} // namespace derivean::tectonics
