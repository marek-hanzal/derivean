#pragma once

namespace derivean::world {

// Radii increase outward. As for the host stock, the outer neighbour owns a tie.
struct UnderthrustSpan {
    double topRadiusMeters{};
    double bottomRadiusMeters{};
};

} // namespace derivean::world
