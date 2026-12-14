#pragma once
#include "section/schema/ThermalProjection.hpp"

namespace derivean::render {
// One inventory's thermal data, shared across lighting, camera and viewport changes.
struct GlobeCache {
    ThermalProjection projection;
    std::vector<double> temperaturesKelvin;
};
} // namespace derivean::render
