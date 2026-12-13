#pragma once

namespace derivean::world {

// Panel tangents ordered across and along the entry edge. Cuts have constant across coordinate.
struct InterfaceTriangle {
    double edgeAcross{};
    double apexAcross{};
    double lowerAlong{};
    double upperAlong{};
};

} // namespace derivean::world
