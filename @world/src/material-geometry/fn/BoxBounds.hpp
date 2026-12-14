#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::world {
inline constexpr std::array coordinateAxes{&Vector3Double::coordinateX, &Vector3Double::coordinateY,
                                           &Vector3Double::coordinateZ};

inline bool containsBox(SpaceBox outer, SpaceBox inner) {
    for (auto coordinate : coordinateAxes) {
        if (inner.lowerMeters.*coordinate < outer.lowerMeters.*coordinate ||
            inner.upperMeters.*coordinate > outer.upperMeters.*coordinate) {
            return false;
        }
    }
    return true;
}

inline bool boxesOverlap(SpaceBox first, SpaceBox second, bool includeBoundary) {
    for (auto coordinate : coordinateAxes) {
        const double lower = std::max(first.lowerMeters.*coordinate, second.lowerMeters.*coordinate);
        const double upper = std::min(first.upperMeters.*coordinate, second.upperMeters.*coordinate);
        if (lower > upper || (!includeBoundary && lower == upper)) {
            return false;
        }
    }
    return true;
}

inline SpaceBox closedIndexSearch(SpaceBox box) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (auto coordinate : coordinateAxes) {
        box.lowerMeters.*coordinate = std::nextafter(box.lowerMeters.*coordinate, -infinity);
        box.upperMeters.*coordinate = std::nextafter(box.upperMeters.*coordinate, infinity);
    }
    return box;
}

inline SpaceBox relativeBox(SpaceBox box, Vector3Double originMeters) {
    for (auto coordinate : coordinateAxes) {
        box.lowerMeters.*coordinate -= originMeters.*coordinate;
        box.upperMeters.*coordinate -= originMeters.*coordinate;
    }
    return box;
}
} // namespace derivean::world
