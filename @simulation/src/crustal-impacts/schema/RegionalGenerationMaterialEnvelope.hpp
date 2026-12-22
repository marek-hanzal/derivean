#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Material-space bounding envelope of a single active surface generation over a hoisted chunk or clipmap region.
struct RegionalGenerationMaterialEnvelope {
    std::array<core::Vector3Double, 9U> materialPoints{};
    std::array<CubeSphereFaceCoordinate, 9U> faceCoordinates{};
    std::size_t activePointCount = 0U;
    double materialRadiusMeters = 0.0;
    double minimumFaceCoordinateU = 1.0;
    double maximumFaceCoordinateU = -1.0;
    double minimumFaceCoordinateV = 1.0;
    double maximumFaceCoordinateV = -1.0;
    std::uint8_t commonFaceIndex = 0U;
    bool sameCubeFace = false;
    bool singleHomogeneousTriangle = false;
};

} // namespace derivean::simulation::crustalImpacts
