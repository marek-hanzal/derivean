#pragma once

#include "geometry/type/Vec3.hpp"

#include <vector>

namespace derivean::isostasy {

// Derived isostatic and flexural surface topography per Voronoi cell.
struct TopographyState {
    std::vector<float> elevation;          // m above PlanetRadius
    std::vector<float> curvature;          // m/m² local Laplacian of the published elevation
    std::vector<geometry::Vec3> macroGrad; // m/m smooth per-vertex tangent-plane elevation gradient (zero triangle seams)
    bool operator==(const TopographyState&) const = default;
};

} // namespace derivean::isostasy
