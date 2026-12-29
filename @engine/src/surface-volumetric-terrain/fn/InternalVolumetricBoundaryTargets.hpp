#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct VolumetricBedPlaneTarget {
    double signedDistanceMeters = 0.0;
    glm::dvec3 unitNormal{0.0, 1.0, 0.0};
};

// Samples the 2h-strided coarse odd-corner subgrid (corners 1, 3, 5, ..., 17 matching a 2x-coarser neighbor brick).
[[nodiscard]] inline double sampleCoarseSubgridSignedDistanceMeters(
    const dualContouring::HermiteSampledGrid& sampledGrid, glm::dvec3 pointChartMeters) noexcept {
    const auto& specification = sampledGrid.specification;
    const double coarseSpacing = 2.0 * specification.cellSpacingMeters;
    const double inverseCoarse = 1.0 / coarseSpacing;
    const glm::dvec3 coarseOrigin = specification.originMeters + glm::dvec3{specification.cellSpacingMeters};
    constexpr std::uint32_t coarseCells = volumetricBrickCellsPerSide / 2U;
    const glm::dvec3 coordinate = glm::clamp((pointChartMeters - coarseOrigin) * inverseCoarse, glm::dvec3{0.0},
                                             glm::dvec3{static_cast<double>(coarseCells)});
    const auto cellX = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinate.x)), coarseCells - 1U);
    const auto cellY = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinate.y)), coarseCells - 1U);
    const auto cellZ = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinate.z)), coarseCells - 1U);
    const glm::dvec3 fraction =
        coordinate - glm::dvec3{static_cast<double>(cellX), static_cast<double>(cellY), static_cast<double>(cellZ)};
    const auto readCoarseCorner = [&](std::uint32_t offsetX, std::uint32_t offsetY, std::uint32_t offsetZ) noexcept {
        return sampledGrid.cornerSignedDistancesMeters[dualContouring::computeCornerLinearIndex(
            specification, 1U + 2U * (cellX + offsetX), 1U + 2U * (cellY + offsetY), 1U + 2U * (cellZ + offsetZ))];
    };
    const auto mixScalar = [](double lowerValue, double upperValue, double weight) noexcept {
        return lowerValue + weight * (upperValue - lowerValue);
    };
    const double lowerFace =
        mixScalar(mixScalar(readCoarseCorner(0U, 0U, 0U), readCoarseCorner(1U, 0U, 0U), fraction.x),
                  mixScalar(readCoarseCorner(0U, 1U, 0U), readCoarseCorner(1U, 1U, 0U), fraction.x), fraction.y);
    const double upperFace =
        mixScalar(mixScalar(readCoarseCorner(0U, 0U, 1U), readCoarseCorner(1U, 0U, 1U), fraction.x),
                  mixScalar(readCoarseCorner(0U, 1U, 1U), readCoarseCorner(1U, 1U, 1U), fraction.x), fraction.y);
    return mixScalar(lowerFace, upperFace, fraction.z);
}

// Bilinearly evaluates the exact solid bed plane signed distance and upward bed normal across the 4 enclosing column
// grid corners so 64 m perimeter boundaries project smoothly without nearest-corner staircase artifacts.
[[nodiscard]] inline VolumetricBedPlaneTarget sampleColumnGridBedPlaneDistanceAndNormal(
    const VolumetricTerrainColumnGrid& columnGrid, const dualContouring::DualContouringGridSpecification& specification,
    glm::dvec3 pointChartMeters) noexcept {
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    constexpr std::size_t requiredCorners =
        static_cast<std::size_t>(cornerCount) * static_cast<std::size_t>(cornerCount);
    if (columnGrid.cornerColumns.size() < requiredCorners || !(specification.cellSpacingMeters > 0.0)) {
        return VolumetricBedPlaneTarget{};
    }
    const double maximumIndex = static_cast<double>(cornerCount - 1U);
    const double continuousEast = std::clamp(
        (pointChartMeters.x - specification.originMeters.x) / specification.cellSpacingMeters, 0.0, maximumIndex);
    const double continuousSouth = std::clamp(
        (pointChartMeters.z - specification.originMeters.z) / specification.cellSpacingMeters, 0.0, maximumIndex);
    const auto cellEast =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(continuousEast)), cornerCount - 2U);
    const auto cellSouth =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(continuousSouth)), cornerCount - 2U);
    const double fractionEast = continuousEast - static_cast<double>(cellEast);
    const double fractionSouth = continuousSouth - static_cast<double>(cellSouth);
    const std::size_t rowOffset = static_cast<std::size_t>(cellSouth) * cornerCount + cellEast;
    const VolumetricTerrainColumnContext& northWest = columnGrid.cornerColumns[rowOffset];
    const VolumetricTerrainColumnContext& northEast = columnGrid.cornerColumns[rowOffset + 1U];
    const VolumetricTerrainColumnContext& southWest = columnGrid.cornerColumns[rowOffset + cornerCount];
    const VolumetricTerrainColumnContext& southEast = columnGrid.cornerColumns[rowOffset + cornerCount + 1U];
    const double northBlend = northWest.solidBedElevationMeters +
                              fractionEast * (northEast.solidBedElevationMeters - northWest.solidBedElevationMeters);
    const double southBlend = southWest.solidBedElevationMeters +
                              fractionEast * (southEast.solidBedElevationMeters - southWest.solidBedElevationMeters);
    const double interpolatedBedMeters = northBlend + fractionSouth * (southBlend - northBlend);
    const double inverseSpacing = 1.0 / specification.cellSpacingMeters;
    const double gradientEast =
        ((1.0 - fractionSouth) * (northEast.solidBedElevationMeters - northWest.solidBedElevationMeters) +
         fractionSouth * (southEast.solidBedElevationMeters - southWest.solidBedElevationMeters)) *
        inverseSpacing;
    const double gradientSouth =
        ((1.0 - fractionEast) * (southWest.solidBedElevationMeters - northWest.solidBedElevationMeters) +
         fractionEast * (southEast.solidBedElevationMeters - northEast.solidBedElevationMeters)) *
        inverseSpacing;
    const double cosineSlope = 1.0 / std::sqrt(1.0 + gradientEast * gradientEast + gradientSouth * gradientSouth);
    const glm::dvec3 bedNormal = glm::dvec3{-gradientEast, 1.0, -gradientSouth} * cosineSlope;
    const double signedBedDistanceMeters = (pointChartMeters.y - interpolatedBedMeters) * cosineSlope;
    return VolumetricBedPlaneTarget{
        .signedDistanceMeters = signedBedDistanceMeters,
        .unitNormal = bedNormal,
    };
}

// Evaluates the bounded coarse-neighbor boundary projection displacement (plus subtle outward tangent overlap) for one
// welded boundary vertex on a coarse-neighbor brick face.
[[nodiscard]] inline glm::vec3 computeCoarseBoundaryProjectionDisplacement(
    std::uint32_t brickEdgeMeters, const dualContouring::HermiteSampledGrid& sampledGrid,
    const VolumetricTerrainColumnGrid& columnGrid, const glm::dvec3& weldedPosition, const glm::dvec3& weldedUnitNormal,
    glm::vec2 outwardDirection) noexcept {
    const double spacingMeters = sampledGrid.specification.cellSpacingMeters;
    const double outwardStepMeters = 0.02 * spacingMeters;
    const glm::dvec3 horizontalOutward{static_cast<double>(outwardDirection.x) * outwardStepMeters, 0.0,
                                       static_cast<double>(outwardDirection.y) * outwardStepMeters};
    if (brickEdgeMeters >= volumetricMaximumBrickEdgeMeters && !columnGrid.cornerColumns.empty()) {
        const VolumetricBedPlaneTarget bedTarget = sampleColumnGridBedPlaneDistanceAndNormal(
            columnGrid, sampledGrid.specification, weldedPosition + horizontalOutward);
        const double boundedOffset =
            std::clamp(bedTarget.signedDistanceMeters, -0.55 * spacingMeters, 0.55 * spacingMeters);
        return glm::vec3(horizontalOutward - boundedOffset * bedTarget.unitNormal);
    }
    const double targetDistance = sampleCoarseSubgridSignedDistanceMeters(sampledGrid, weldedPosition);
    const double boundedOffset = std::clamp(targetDistance, -0.55 * spacingMeters, 0.55 * spacingMeters);
    glm::dvec3 displacement = -boundedOffset * weldedUnitNormal;
    if (std::abs(weldedUnitNormal.y) > 0.25) {
        const double tangentElevationStep = std::clamp(
            -(weldedUnitNormal.x * horizontalOutward.x + weldedUnitNormal.z * horizontalOutward.z) / weldedUnitNormal.y,
            -2.0 * outwardStepMeters, 2.0 * outwardStepMeters);
        displacement += glm::dvec3{horizontalOutward.x, tangentElevationStep, horizontalOutward.z};
    } else {
        displacement += horizontalOutward;
    }
    return glm::vec3(displacement);
}

struct QuantizedWeldedPositionKey {
    std::int64_t quantizedEast = 0;
    std::int64_t quantizedElevation = 0;
    std::int64_t quantizedSouth = 0;

    [[nodiscard]] friend bool operator==(const QuantizedWeldedPositionKey&,
                                         const QuantizedWeldedPositionKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const QuantizedWeldedPositionKey&,
                                          const QuantizedWeldedPositionKey&) noexcept = default;
};

struct PerimeterVertexSortEntry {
    QuantizedWeldedPositionKey quantizedKey{};
    std::uint32_t sourceVertexIndex = 0U;

    [[nodiscard]] friend auto operator<=>(const PerimeterVertexSortEntry&,
                                          const PerimeterVertexSortEntry&) noexcept = default;
};

struct PerimeterDirectedEdgeEntry {
    std::uint32_t minimumWeldedIdentifier = 0U;
    std::uint32_t maximumWeldedIdentifier = 0U;
    std::uint32_t firstWeldedIdentifier = 0U;
    std::uint32_t secondWeldedIdentifier = 0U;
    std::uint32_t firstSourceVertexIndex = 0U;
    std::uint32_t secondSourceVertexIndex = 0U;

    [[nodiscard]] friend auto operator<=>(const PerimeterDirectedEdgeEntry&,
                                          const PerimeterDirectedEdgeEntry&) noexcept = default;
};

[[nodiscard]] inline glm::vec2 computeOutwardDirectionFromPerimeterMask(std::uint8_t faceMask) noexcept {
    return {((faceMask & surfaceExplorer::eastCoarseEdge) != 0U ? 1.0f : 0.0f) -
                ((faceMask & surfaceExplorer::westCoarseEdge) != 0U ? 1.0f : 0.0f),
            ((faceMask & surfaceExplorer::southCoarseEdge) != 0U ? 1.0f : 0.0f) -
                ((faceMask & surfaceExplorer::northCoarseEdge) != 0U ? 1.0f : 0.0f)};
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
