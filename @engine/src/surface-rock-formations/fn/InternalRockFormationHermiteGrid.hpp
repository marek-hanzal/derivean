#pragma once

#include "dual-contouring/fn/SampleHermiteScalarField.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationTileGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceRockFormations::detail {

// Column-hoisted Hermite grid sampler reusing PreparedRockFormationColumn across all vertical Y corners and every
// sign-changing X/Y/Z edge originating at each corner, keeping shared tile-seam crossings bit-identical.
[[nodiscard]] inline dualContouring::HermiteSampledGrid sampleRockFormationHermiteGrid(
    const dualContouring::DualContouringGridSpecification& specification, const RockFormationBasalColumnGrid& basalGrid,
    std::uint64_t planetSeed) {
    using namespace dualContouring;
    HermiteSampledGrid grid{.specification = specification};
    const std::uint32_t cornerCountX = specification.cellCountX + 1U;
    const std::uint32_t cornerCountY = specification.cellCountY + 1U;
    const std::uint32_t cornerCountZ = specification.cellCountZ + 1U;
    grid.cornerSignedDistancesMeters.resize(computeCornerCount(specification));
    grid.edgeCrossingsAlongX.resize(computeEdgeAlongXCount(specification));
    grid.edgeCrossingsAlongY.resize(computeEdgeAlongYCount(specification));
    grid.edgeCrossingsAlongZ.resize(computeEdgeAlongZCount(specification));

    std::vector<PreparedRockFormationColumn> columns(static_cast<std::size_t>(cornerCountX) * cornerCountZ);
    std::vector<glm::dvec2> columnFloorSlopes(static_cast<std::size_t>(cornerCountX) * cornerCountZ);
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCountZ; ++cornerZ) {
        const double chartZ =
            specification.originMeters.z + static_cast<double>(cornerZ) * specification.cellSpacingMeters;
        for (std::uint32_t cornerX = 0U; cornerX < cornerCountX; ++cornerX) {
            const double chartX =
                specification.originMeters.x + static_cast<double>(cornerX) * specification.cellSpacingMeters;
            const auto geometry = interpolateRockFormationBasalGeometry(basalGrid, {chartX, chartZ});
            const std::size_t columnSlot = static_cast<std::size_t>(cornerZ) * cornerCountX + cornerX;
            PreparedRockFormationColumn& column = columns[columnSlot];
            column = prepareRockFormationColumn({chartX, chartZ}, geometry.floorElevationMeters,
                                                geometry.provinceWeights, geometry.strikeAxisChart, planetSeed);
            columnFloorSlopes[columnSlot] = {geometry.floorSlopeEast, geometry.floorSlopeSouth};
            for (std::uint32_t cornerY = 0U; cornerY < cornerCountY; ++cornerY) {
                const double elevationY =
                    specification.originMeters.y + static_cast<double>(cornerY) * specification.cellSpacingMeters;
                grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                    evaluatePreparedRockFormationColumnSignedDistanceMeters(column, elevationY);
            }
        }
    }

    const auto sampleEdgeFromStartColumn = [&](std::uint32_t startX, std::uint32_t startY, std::uint32_t startZ,
                                               std::uint32_t endX, std::uint32_t endY, std::uint32_t endZ) {
        const double startDistance =
            grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, startX, startY, startZ)];
        const double endDistance =
            grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, endX, endY, endZ)];
        if (isSignedDistanceSolid(startDistance) == isSignedDistanceSolid(endDistance)) {
            return HermiteEdgeCrossing{};
        }
        const std::size_t columnSlot = static_cast<std::size_t>(startZ) * cornerCountX + startX;
        const PreparedRockFormationColumn& startColumn = columns[columnSlot];
        const glm::dvec2 floorSlope = columnFloorSlopes[columnSlot];
        const auto evaluateOffsetPoint = [&](glm::dvec3 pointMeters) noexcept {
            const double offsetX = pointMeters.x - startColumn.chartPositionMeters.x;
            const double offsetZ = pointMeters.z - startColumn.chartPositionMeters.y;
            const double floorOffset = offsetX * floorSlope.x + offsetZ * floorSlope.y;
            return evaluatePreparedRockFormationColumnOffsetDistanceMeters(startColumn, {offsetX, 0.0, offsetZ},
                                                                           floorOffset, pointMeters.y);
        };
        const auto evaluateOffsetNormal = [&](glm::dvec3 pointMeters) noexcept {
            const double offsetX = pointMeters.x - startColumn.chartPositionMeters.x;
            const double offsetZ = pointMeters.z - startColumn.chartPositionMeters.y;
            constexpr double step = rockFormationNormalFiniteDifferenceStepMeters;
            const auto sampleStencil = [&](double deltaX, double deltaY, double deltaZ) noexcept {
                const double totalX = offsetX + deltaX;
                const double totalZ = offsetZ + deltaZ;
                return evaluatePreparedRockFormationColumnOffsetDistanceMeters(
                    startColumn, {totalX, deltaY, totalZ}, totalX * floorSlope.x + totalZ * floorSlope.y,
                    pointMeters.y);
            };
            const glm::dvec3 gradient{
                sampleStencil(step, 0.0, 0.0) - sampleStencil(-step, 0.0, 0.0),
                sampleStencil(0.0, step, 0.0) - sampleStencil(0.0, -step, 0.0),
                sampleStencil(0.0, 0.0, step) - sampleStencil(0.0, 0.0, -step),
            };
            const double length = glm::length(gradient);
            return (std::isfinite(length) && length > 1.0e-10) ? (gradient / length) : glm::dvec3{0.0, 1.0, 0.0};
        };
        return dualContouring::detail::sampleSingleHermiteEdgeCrossing(
            computeCornerPositionMeters(specification, startX, startY, startZ),
            computeCornerPositionMeters(specification, endX, endY, endZ), startDistance, endDistance,
            specification.cellSpacingMeters, evaluateOffsetPoint, evaluateOffsetNormal,
            rockFormationHermiteBisectionIterations);
    };

    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCountZ; ++cornerZ) {
        for (std::uint32_t cornerY = 0U; cornerY < cornerCountY; ++cornerY) {
            for (std::uint32_t cornerX = 0U; cornerX < cornerCountX; ++cornerX) {
                if (cornerX < specification.cellCountX) {
                    grid.edgeCrossingsAlongX[computeEdgeAlongXLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeFromStartColumn(cornerX, cornerY, cornerZ, cornerX + 1U, cornerY, cornerZ);
                }
                if (cornerY < specification.cellCountY) {
                    grid.edgeCrossingsAlongY[computeEdgeAlongYLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeFromStartColumn(cornerX, cornerY, cornerZ, cornerX, cornerY + 1U, cornerZ);
                }
                if (cornerZ < specification.cellCountZ) {
                    grid.edgeCrossingsAlongZ[computeEdgeAlongZLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeFromStartColumn(cornerX, cornerY, cornerZ, cornerX, cornerY, cornerZ + 1U);
                }
            }
        }
    }
    return grid;
}

} // namespace derivean::engine::surfaceRockFormations::detail
