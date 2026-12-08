#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <array>
#include <cmath>
#include <optional>

namespace derivean::engine::gpu {

// Both surface reconstruction and the horizon seam use the same local barycentric geometry.
inline std::optional<std::array<std::array<float, 3>, 3>> computeDelaunayDualBasis(
    const simulation::math::Vector3Double& firstDirection,
    const simulation::math::Vector3Double& secondDirection,
    const simulation::math::Vector3Double& thirdDirection,
    const voxel::SurfaceAnchor& anchor
) noexcept {
    const auto firstCross = simulation::math::computeCrossProduct(secondDirection, thirdDirection);
    const auto secondCross = simulation::math::computeCrossProduct(thirdDirection, firstDirection);
    const auto thirdCross = simulation::math::computeCrossProduct(firstDirection, secondDirection);
    const double determinant = simulation::math::computeDotProduct(firstDirection, firstCross);
    if (std::abs(determinant) < 1.0e-18) {
        return std::nullopt;
    }
    const double inverseDeterminant = 1.0 / determinant;
    const auto projectToAnchor = [&](const simulation::math::Vector3Double& crossProduct) {
        const auto scaled = simulation::math::scaleVector(crossProduct, inverseDeterminant);
        return std::array<float, 3>{
            static_cast<float>(simulation::math::computeDotProduct(scaled, anchor.eastAxis)),
            static_cast<float>(simulation::math::computeDotProduct(scaled, anchor.northAxis)),
            static_cast<float>(simulation::math::computeDotProduct(scaled, anchor.upAxis)),
        };
    };
    return std::array{projectToAnchor(firstCross), projectToAnchor(secondCross), projectToAnchor(thirdCross)};
}

} // namespace derivean::engine::gpu
