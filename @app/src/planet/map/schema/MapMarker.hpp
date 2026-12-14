#pragma once
#include "matter-section/schema/SectionCoordinate.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::application {
enum class MapVisibility { visible, occluded, outside, section, noSurface, unavailable };

struct MapMarker {
    MapVisibility visibility = MapVisibility::unavailable;
    std::optional<world::Vector3Double> surfaceMeters{};
    world::SectionCoordinate location{};
    std::optional<double> headingRadians{};
    bool insideMatter = false;
};
} // namespace derivean::application
