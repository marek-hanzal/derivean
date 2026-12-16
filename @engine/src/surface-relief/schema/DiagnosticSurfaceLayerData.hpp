#pragma once

#include <array>
#include <cstddef>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <string>
#include <vector>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::size_t diagnosticLegendSwatchCount = 16U;

struct DiagnosticSurfaceLayerData {
    std::string label;
    std::string unit;
    double minimumValue = 0.0;
    double maximumValue = 1.0;
    std::array<glm::vec3, diagnosticLegendSwatchCount> legendSwatchColors{};
    // xyz = sRGB diagnostic palette color, w = raw scalar value.
    std::vector<glm::vec4> colorsAndScalars;
};

} // namespace derivean::engine::surfaceExplorer
