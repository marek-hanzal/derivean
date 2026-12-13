#pragma once

#include "mantle-circulation/schema/FaceNormalStencil.hpp"

namespace derivean::simulation::planet {

// The same plane through the origin cuts every layer. Each stencil
// samples along its normal, including on skew cells and rotated joins.
struct CirculationEdge {
    FaceNormalStencil first;
    FaceNormalStencil second;
    double firstProjection{};
    double secondProjection{};
    double edgeAngle{};
    double widthRatio{};
    double separation{};
};

} // namespace derivean::simulation::planet
