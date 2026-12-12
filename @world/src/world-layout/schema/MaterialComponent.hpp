#pragma once

#include <array>
#include <cstddef>

namespace derivean::world {

// Distinct components of one fill may meet different sides of the probe.
struct MaterialComponent {
    std::size_t share{};
    std::array<double, 6> boundarySquareMeters{};
};

} // namespace derivean::world
