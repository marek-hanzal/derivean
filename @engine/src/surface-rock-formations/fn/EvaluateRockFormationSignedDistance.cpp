#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"

#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityDistance.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceRockFormations {

PreparedRockFormationColumn prepareRockFormationColumn(glm::dvec2 chartPositionMeters, double basalFloorElevationMeters,
                                                       const RockFormationProvinceWeights& provinceWeights,
                                                       glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    PreparedRockFormationColumn column{
        .chartPositionMeters = chartPositionMeters,
        .basalFloorElevationMeters = basalFloorElevationMeters,
        .provinceWeights = provinceWeights,
        .strikeAxisChart = detail::canonicalizeStrikeAxisChart(strikeAxisChart),
        .planetSeed = planetSeed,
    };
    if (!provinceWeights.hasActiveFormation() || !std::isfinite(chartPositionMeters.x) ||
        !std::isfinite(chartPositionMeters.y) || !std::isfinite(basalFloorElevationMeters)) {
        return column;
    }

    column.karstActive = provinceWeights.karstTowerWeight >= rockFormationMinimumActiveProvinceWeight;
    column.seaCliffActive = provinceWeights.seaCliffArchWeight >= rockFormationMinimumActiveProvinceWeight;
    detail::populatePreparedSandstoneRockCityColumn(column, provinceWeights);
    return column;
}

double evaluatePreparedRockFormationColumnOffsetDistanceMeters(const PreparedRockFormationColumn& column,
                                                               glm::dvec3 chartOffsetMeters,
                                                               double floorElevationOffsetMeters,
                                                               double baseElevationMeters) noexcept {
    if ((!column.sandstoneActive && !column.karstActive && !column.seaCliffActive) ||
        !std::isfinite(baseElevationMeters)) {
        return detail::inactiveRockFormationDistanceMeters;
    }
    const double heightAboveFloorMeters =
        (baseElevationMeters + chartOffsetMeters.y) - (column.basalFloorElevationMeters + floorElevationOffsetMeters);
    if (heightAboveFloorMeters >
        column.provinceWeights.maximumFormationHeightMeters + rockFormationVerticalGridMarginMeters) {
        return heightAboveFloorMeters - column.provinceWeights.maximumFormationHeightMeters;
    }

    const glm::dvec2 horizontalOffset{chartOffsetMeters.x, chartOffsetMeters.z};
    const double deltaStrike = glm::dot(horizontalOffset, column.strikeAxisChart);
    const double deltaCross =
        glm::dot(horizontalOffset, glm::dvec2{-column.strikeAxisChart.y, column.strikeAxisChart.x});
    const glm::dvec2 offsetChart = column.chartPositionMeters + horizontalOffset;

    double combinedDistance = detail::inactiveRockFormationDistanceMeters;
    if (column.sandstoneActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluatePreparedSandstoneDistanceMeters(column, heightAboveFloorMeters, deltaStrike, deltaCross),
            0.35);
    }
    if (column.karstActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateKarstTowerDistanceMeters(offsetChart, heightAboveFloorMeters, column.provinceWeights,
                                                     column.strikeAxisChart, column.planetSeed),
            0.35);
    }
    if (column.seaCliffActive) {
        const double waterAboveFloorMeters = column.provinceWeights.waterSurfaceElevationMeters -
                                             (column.basalFloorElevationMeters + floorElevationOffsetMeters);
        combinedDistance =
            detail::smoothMinimumMeters(combinedDistance,
                                        detail::evaluateSeaCliffArchDistanceMeters(
                                            offsetChart, heightAboveFloorMeters, waterAboveFloorMeters,
                                            column.provinceWeights, column.strikeAxisChart, column.planetSeed),
                                        0.35);
    }
    return detail::smoothMaximumMeters(combinedDistance, -(heightAboveFloorMeters + rockFormationBaseBurialMeters),
                                       0.16);
}

double evaluatePreparedRockFormationColumnSignedDistanceMeters(const PreparedRockFormationColumn& column,
                                                               double elevationMeters) noexcept {
    return evaluatePreparedRockFormationColumnOffsetDistanceMeters(column, {0.0, 0.0, 0.0}, 0.0, elevationMeters);
}

glm::dvec3 evaluatePreparedRockFormationColumnUnitNormal(const PreparedRockFormationColumn& column,
                                                         double baseElevationMeters, double floorSlopeEast,
                                                         double floorSlopeSouth) noexcept {
    constexpr double step = rockFormationNormalFiniteDifferenceStepMeters;
    const auto sampleOffset = [&](glm::dvec3 offsetMeters) noexcept {
        const double floorOffset = offsetMeters.x * floorSlopeEast + offsetMeters.z * floorSlopeSouth;
        return evaluatePreparedRockFormationColumnOffsetDistanceMeters(column, offsetMeters, floorOffset,
                                                                       baseElevationMeters);
    };
    const glm::dvec3 gradient{
        sampleOffset({step, 0.0, 0.0}) - sampleOffset({-step, 0.0, 0.0}),
        sampleOffset({0.0, step, 0.0}) - sampleOffset({0.0, -step, 0.0}),
        sampleOffset({0.0, 0.0, step}) - sampleOffset({0.0, 0.0, -step}),
    };
    const double length = glm::length(gradient);
    return (std::isfinite(length) && length > 1.0e-10) ? (gradient / length) : glm::dvec3{0.0, 1.0, 0.0};
}

double evaluateRockFormationSignedDistanceMeters(glm::dvec3 chartPositionMeters, double basalFloorElevationMeters,
                                                 const RockFormationProvinceWeights& provinceWeights,
                                                 glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    const PreparedRockFormationColumn column =
        prepareRockFormationColumn({chartPositionMeters.x, chartPositionMeters.z}, basalFloorElevationMeters,
                                   provinceWeights, strikeAxisChart, planetSeed);
    return evaluatePreparedRockFormationColumnSignedDistanceMeters(column, chartPositionMeters.y);
}

glm::dvec3 evaluateRockFormationSignedDistanceNormal(glm::dvec3 chartPositionMeters, double basalFloorElevationMeters,
                                                     const RockFormationProvinceWeights& provinceWeights,
                                                     glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    const PreparedRockFormationColumn column =
        prepareRockFormationColumn({chartPositionMeters.x, chartPositionMeters.z}, basalFloorElevationMeters,
                                   provinceWeights, strikeAxisChart, planetSeed);
    return evaluatePreparedRockFormationColumnUnitNormal(column, chartPositionMeters.y);
}

double evaluateRockFormationTopEnvelopeMeters(glm::dvec2 chartPositionMeters, double basalFloorElevationMeters,
                                              const RockFormationProvinceWeights& provinceWeights,
                                              glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    if (!provinceWeights.hasActiveFormation() || !std::isfinite(basalFloorElevationMeters)) {
        return basalFloorElevationMeters;
    }
    const PreparedRockFormationColumn column = prepareRockFormationColumn(
        chartPositionMeters, basalFloorElevationMeters, provinceWeights, strikeAxisChart, planetSeed);
    constexpr double probeStepMeters = 1.5;
    const double upperLimit = std::min(provinceWeights.maximumFormationHeightMeters, rockFormationMaximumHeightMeters);
    for (double heightMeters = upperLimit; heightMeters > 0.25; heightMeters -= probeStepMeters) {
        if (evaluatePreparedRockFormationColumnSignedDistanceMeters(column, basalFloorElevationMeters + heightMeters) <
            0.0) {
            double lowHeight = heightMeters;
            double highHeight = std::min(upperLimit + probeStepMeters, heightMeters + probeStepMeters);
            for (int iteration = 0; iteration < 3; ++iteration) {
                const double midHeight = 0.5 * (lowHeight + highHeight);
                if (evaluatePreparedRockFormationColumnSignedDistanceMeters(column, basalFloorElevationMeters +
                                                                                        midHeight) < 0.0) {
                    lowHeight = midHeight;
                } else {
                    highHeight = midHeight;
                }
            }
            return basalFloorElevationMeters + 0.5 * (lowHeight + highHeight);
        }
    }
    return basalFloorElevationMeters;
}

} // namespace derivean::engine::surfaceRockFormations
