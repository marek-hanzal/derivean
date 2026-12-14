#pragma once
#include "matter-section/schema/SectionReading.hpp"
#include "planet-view/schema/Camera.hpp"
#include "planet-view/schema/Scale.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Projection {
    std::shared_ptr<const world::MaterialFields> fields;
    Camera camera;
    std::optional<world::SectionReading> section;
    Scale scale;
    // Section only. Iron and liquid in mass percent, vector layers show magnitudes of volume means.
    std::vector<double> valuesByPoint;
    // Normalized from top left. Absent for hidden or off-screen selections.
    std::optional<world::SectionCoordinate> marker;
};
} // namespace derivean::engine::planetView
