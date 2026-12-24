#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteEdgeCrossing.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::dualContouring {

// Regular 3D grid of signed corner distances (< 0.0 inside solid, >= 0.0 outside air) and Hermite edge crossings
// (Ju et al. 2002).
struct HermiteSampledGrid {
    DualContouringGridSpecification specification{};
    std::vector<double> cornerSignedDistancesMeters;
    std::vector<HermiteEdgeCrossing> edgeCrossingsAlongX;
    std::vector<HermiteEdgeCrossing> edgeCrossingsAlongY;
    std::vector<HermiteEdgeCrossing> edgeCrossingsAlongZ;
};

[[nodiscard]] inline bool isSignedDistanceSolid(double signedDistanceMeters) noexcept {
    return signedDistanceMeters < 0.0;
}

[[nodiscard]] inline std::size_t computeCornerCount(const DualContouringGridSpecification& specification) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    const std::size_t cornerCountZ = static_cast<std::size_t>(specification.cellCountZ) + 1U;
    return cornerCountX * cornerCountY * cornerCountZ;
}

[[nodiscard]] inline std::size_t computeCellCount(const DualContouringGridSpecification& specification) noexcept {
    return static_cast<std::size_t>(specification.cellCountX) * static_cast<std::size_t>(specification.cellCountY) *
           static_cast<std::size_t>(specification.cellCountZ);
}

[[nodiscard]] inline std::size_t computeEdgeAlongXCount(const DualContouringGridSpecification& specification) noexcept {
    const std::size_t edgeCountX = static_cast<std::size_t>(specification.cellCountX);
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    const std::size_t cornerCountZ = static_cast<std::size_t>(specification.cellCountZ) + 1U;
    return edgeCountX * cornerCountY * cornerCountZ;
}

[[nodiscard]] inline std::size_t computeEdgeAlongYCount(const DualContouringGridSpecification& specification) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t edgeCountY = static_cast<std::size_t>(specification.cellCountY);
    const std::size_t cornerCountZ = static_cast<std::size_t>(specification.cellCountZ) + 1U;
    return cornerCountX * edgeCountY * cornerCountZ;
}

[[nodiscard]] inline std::size_t computeEdgeAlongZCount(const DualContouringGridSpecification& specification) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    const std::size_t edgeCountZ = static_cast<std::size_t>(specification.cellCountZ);
    return cornerCountX * cornerCountY * edgeCountZ;
}

[[nodiscard]] inline std::size_t computeCornerLinearIndex(const DualContouringGridSpecification& specification,
                                                          std::uint32_t cornerIndexX, std::uint32_t cornerIndexY,
                                                          std::uint32_t cornerIndexZ) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    return (static_cast<std::size_t>(cornerIndexZ) * cornerCountY + static_cast<std::size_t>(cornerIndexY)) *
               cornerCountX +
           static_cast<std::size_t>(cornerIndexX);
}

[[nodiscard]] inline std::size_t computeCellLinearIndex(const DualContouringGridSpecification& specification,
                                                        std::uint32_t cellIndexX, std::uint32_t cellIndexY,
                                                        std::uint32_t cellIndexZ) noexcept {
    const std::size_t cellCountX = static_cast<std::size_t>(specification.cellCountX);
    const std::size_t cellCountY = static_cast<std::size_t>(specification.cellCountY);
    return (static_cast<std::size_t>(cellIndexZ) * cellCountY + static_cast<std::size_t>(cellIndexY)) * cellCountX +
           static_cast<std::size_t>(cellIndexX);
}

[[nodiscard]] inline std::size_t computeEdgeAlongXLinearIndex(const DualContouringGridSpecification& specification,
                                                              std::uint32_t edgeIndexX, std::uint32_t cornerIndexY,
                                                              std::uint32_t cornerIndexZ) noexcept {
    const std::size_t edgeCountX = static_cast<std::size_t>(specification.cellCountX);
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    return (static_cast<std::size_t>(cornerIndexZ) * cornerCountY + static_cast<std::size_t>(cornerIndexY)) *
               edgeCountX +
           static_cast<std::size_t>(edgeIndexX);
}

[[nodiscard]] inline std::size_t computeEdgeAlongYLinearIndex(const DualContouringGridSpecification& specification,
                                                              std::uint32_t cornerIndexX, std::uint32_t edgeIndexY,
                                                              std::uint32_t cornerIndexZ) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t edgeCountY = static_cast<std::size_t>(specification.cellCountY);
    return (static_cast<std::size_t>(cornerIndexZ) * edgeCountY + static_cast<std::size_t>(edgeIndexY)) * cornerCountX +
           static_cast<std::size_t>(cornerIndexX);
}

[[nodiscard]] inline std::size_t computeEdgeAlongZLinearIndex(const DualContouringGridSpecification& specification,
                                                              std::uint32_t cornerIndexX, std::uint32_t cornerIndexY,
                                                              std::uint32_t edgeIndexZ) noexcept {
    const std::size_t cornerCountX = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t cornerCountY = static_cast<std::size_t>(specification.cellCountY) + 1U;
    return (static_cast<std::size_t>(edgeIndexZ) * cornerCountY + static_cast<std::size_t>(cornerIndexY)) *
               cornerCountX +
           static_cast<std::size_t>(cornerIndexX);
}

[[nodiscard]] inline glm::dvec3 computeCornerPositionMeters(const DualContouringGridSpecification& specification,
                                                            std::uint32_t cornerIndexX, std::uint32_t cornerIndexY,
                                                            std::uint32_t cornerIndexZ) noexcept {
    return specification.originMeters + glm::dvec3{static_cast<double>(cornerIndexX), static_cast<double>(cornerIndexY),
                                                   static_cast<double>(cornerIndexZ)} *
                                            specification.cellSpacingMeters;
}

} // namespace derivean::engine::dualContouring
