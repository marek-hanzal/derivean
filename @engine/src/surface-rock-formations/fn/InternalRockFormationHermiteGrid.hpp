#pragma once

#include "dual-contouring/fn/SampleHermiteScalarField.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationTileGrid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceRockFormations::detail {

// Column-hoisted Hermite grid sampler reusing PreparedRockFormationColumn across all vertical Y corners and every
// sign-changing X/Y/Z edge originating at each corner, falling back to exact interpolated basal evaluation on
// active-state transitions so province boundaries never produce constant fallback normals.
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

    const auto evaluateExactInterpolatedPoint = [&](glm::dvec3 pointMeters) noexcept {
        const auto geometry = interpolateRockFormationBasalGeometry(basalGrid, {pointMeters.x, pointMeters.z});
        return evaluateRockFormationSignedDistanceMeters(
            pointMeters, geometry.floorElevationMeters, geometry.provinceWeights, geometry.strikeAxisChart, planetSeed);
    };
    const auto computeGradientNormal = [](const auto& evaluator, glm::dvec3 pointMeters) noexcept {
        constexpr double step = rockFormationNormalFiniteDifferenceStepMeters;
        const glm::dvec3 gradient{
            evaluator(pointMeters + glm::dvec3{step, 0.0, 0.0}) - evaluator(pointMeters - glm::dvec3{step, 0.0, 0.0}),
            evaluator(pointMeters + glm::dvec3{0.0, step, 0.0}) - evaluator(pointMeters - glm::dvec3{0.0, step, 0.0}),
            evaluator(pointMeters + glm::dvec3{0.0, 0.0, step}) - evaluator(pointMeters - glm::dvec3{0.0, 0.0, step}),
        };
        const double length = glm::length(gradient);
        return (std::isfinite(length) && length > 1.0e-10) ? (gradient / length) : glm::dvec3{0.0, 1.0, 0.0};
    };

    const auto sampleEdgeCrossing = [&](std::uint32_t startX, std::uint32_t startY, std::uint32_t startZ,
                                        std::uint32_t endX, std::uint32_t endY, std::uint32_t endZ) {
        const double startDistance =
            grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, startX, startY, startZ)];
        const double endDistance =
            grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, endX, endY, endZ)];
        if (isSignedDistanceSolid(startDistance) == isSignedDistanceSolid(endDistance)) {
            return HermiteEdgeCrossing{};
        }
        const std::size_t startSlot = static_cast<std::size_t>(startZ) * cornerCountX + startX;
        const std::size_t endSlot = static_cast<std::size_t>(endZ) * cornerCountX + endX;
        const PreparedRockFormationColumn& startColumn = columns[startSlot];
        const PreparedRockFormationColumn& endColumn = columns[endSlot];
        const bool activeStateDisagrees = startColumn.sandstoneActive != endColumn.sandstoneActive ||
                                          startColumn.karstActive != endColumn.karstActive ||
                                          startColumn.seaCliffActive != endColumn.seaCliffActive ||
                                          startColumn.alpineCragActive != endColumn.alpineCragActive ||
                                          startColumn.escarpmentLedgeActive != endColumn.escarpmentLedgeActive ||
                                          startColumn.bedrockOutcropTorActive != endColumn.bedrockOutcropTorActive ||
                                          !startColumn.hasAnyActiveRegime();
        if (activeStateDisagrees) {
            return dualContouring::detail::sampleSingleHermiteEdgeCrossing(
                computeCornerPositionMeters(specification, startX, startY, startZ),
                computeCornerPositionMeters(specification, endX, endY, endZ), startDistance, endDistance,
                specification.cellSpacingMeters, evaluateExactInterpolatedPoint,
                [&](glm::dvec3 pointMeters) noexcept {
                    return computeGradientNormal(evaluateExactInterpolatedPoint, pointMeters);
                },
                rockFormationHermiteBisectionIterations);
        }

        const glm::dvec2 floorSlope = columnFloorSlopes[startSlot];
        const auto evaluateOffsetPoint = [&](glm::dvec3 pointMeters) noexcept {
            const double offsetX = pointMeters.x - startColumn.chartPositionMeters.x;
            const double offsetZ = pointMeters.z - startColumn.chartPositionMeters.y;
            return evaluatePreparedRockFormationColumnOffsetDistanceMeters(
                startColumn, {offsetX, 0.0, offsetZ}, offsetX * floorSlope.x + offsetZ * floorSlope.y, pointMeters.y);
        };
        return dualContouring::detail::sampleSingleHermiteEdgeCrossing(
            computeCornerPositionMeters(specification, startX, startY, startZ),
            computeCornerPositionMeters(specification, endX, endY, endZ), startDistance, endDistance,
            specification.cellSpacingMeters, evaluateOffsetPoint,
            [&](glm::dvec3 pointMeters) noexcept {
                return computeGradientNormal(evaluateOffsetPoint, pointMeters);
            },
            rockFormationHermiteBisectionIterations);
    };

    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCountZ; ++cornerZ) {
        for (std::uint32_t cornerY = 0U; cornerY < cornerCountY; ++cornerY) {
            for (std::uint32_t cornerX = 0U; cornerX < cornerCountX; ++cornerX) {
                if (cornerX < specification.cellCountX) {
                    grid.edgeCrossingsAlongX[computeEdgeAlongXLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeCrossing(cornerX, cornerY, cornerZ, cornerX + 1U, cornerY, cornerZ);
                }
                if (cornerY < specification.cellCountY) {
                    grid.edgeCrossingsAlongY[computeEdgeAlongYLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeCrossing(cornerX, cornerY, cornerZ, cornerX, cornerY + 1U, cornerZ);
                }
                if (cornerZ < specification.cellCountZ) {
                    grid.edgeCrossingsAlongZ[computeEdgeAlongZLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleEdgeCrossing(cornerX, cornerY, cornerZ, cornerX, cornerY, cornerZ + 1U);
                }
            }
        }
    }
    return grid;
}

} // namespace derivean::engine::surfaceRockFormations::detail
