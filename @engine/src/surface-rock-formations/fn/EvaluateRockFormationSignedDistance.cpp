#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"

#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityDistance.hpp"

#include <algorithm>
#include <cmath>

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
    const double elevationMeters = baseElevationMeters + chartOffsetMeters.y;
    const double localFloorElevationMeters = column.basalFloorElevationMeters + floorElevationOffsetMeters;
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;
    if (heightAboveFloorMeters >
        column.provinceWeights.maximumFormationHeightMeters + rockFormationVerticalGridMarginMeters) {
        return heightAboveFloorMeters - column.provinceWeights.maximumFormationHeightMeters;
    }

    const glm::dvec2 horizontalOffset{chartOffsetMeters.x, chartOffsetMeters.z};
    const glm::dvec2 offsetChart = column.chartPositionMeters + horizontalOffset;

    double combinedDistance = detail::inactiveRockFormationDistanceMeters;
    if (column.sandstoneActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluatePreparedSandstoneDistanceMeters(column, elevationMeters, localFloorElevationMeters,
                                                            horizontalOffset.x, horizontalOffset.y),
            0.35);
    }
    if (column.karstActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateKarstTowerDistanceMeters(offsetChart, elevationMeters, localFloorElevationMeters,
                                                     column.provinceWeights, column.strikeAxisChart, column.planetSeed),
            0.35);
    }
    if (column.seaCliffActive) {
        combinedDistance =
            detail::smoothMinimumMeters(combinedDistance,
                                        detail::evaluateSeaCliffArchDistanceMeters(
                                            offsetChart, elevationMeters, localFloorElevationMeters,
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

double evaluateRockFormationSignedDistanceMeters(glm::dvec3 chartPositionMeters, double basalFloorElevationMeters,
                                                 const RockFormationProvinceWeights& provinceWeights,
                                                 glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    const PreparedRockFormationColumn column =
        prepareRockFormationColumn({chartPositionMeters.x, chartPositionMeters.z}, basalFloorElevationMeters,
                                   provinceWeights, strikeAxisChart, planetSeed);
    return evaluatePreparedRockFormationColumnSignedDistanceMeters(column, chartPositionMeters.y);
}

double evaluateRockFormationTopEnvelopeMeters(glm::dvec2 chartPositionMeters, double basalFloorElevationMeters,
                                              const RockFormationProvinceWeights& provinceWeights,
                                              glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept {
    if (!provinceWeights.hasActiveFormation() || !std::isfinite(basalFloorElevationMeters)) {
        return basalFloorElevationMeters;
    }
    const PreparedRockFormationColumn column = prepareRockFormationColumn(
        chartPositionMeters, basalFloorElevationMeters, provinceWeights, strikeAxisChart, planetSeed);
    if (!column.sandstoneActive && !column.karstActive && !column.seaCliffActive) {
        return basalFloorElevationMeters;
    }
    if (!column.karstActive && !column.seaCliffActive && column.minimumSandstoneHorizontalBoundMeters > 0.50) {
        return basalFloorElevationMeters;
    }

    const double upperLimitMeters =
        std::min(provinceWeights.maximumFormationHeightMeters, rockFormationMaximumHeightMeters) + 0.50;
    double heightMeters = upperLimitMeters;
    double previousAirHeightMeters = upperLimitMeters;
    while (heightMeters >= 0.0) {
        const double signedDistance =
            evaluatePreparedRockFormationColumnSignedDistanceMeters(column, basalFloorElevationMeters + heightMeters);
        if (signedDistance < 0.0) {
            double lowHeightMeters = heightMeters;
            double highHeightMeters = previousAirHeightMeters;
            for (int iteration = 0; iteration < 5; ++iteration) {
                const double middleHeightMeters = 0.5 * (lowHeightMeters + highHeightMeters);
                if (evaluatePreparedRockFormationColumnSignedDistanceMeters(column, basalFloorElevationMeters +
                                                                                        middleHeightMeters) < 0.0) {
                    lowHeightMeters = middleHeightMeters;
                } else {
                    highHeightMeters = middleHeightMeters;
                }
            }
            return basalFloorElevationMeters + highHeightMeters;
        }
        previousAirHeightMeters = heightMeters;
        if (heightMeters <= 0.0) {
            break;
        }
        const double maximumSafeStepMeters = heightMeters <= 8.5 ? 0.45 : 1.10;
        const double stepMeters = std::clamp(signedDistance * 0.50, 0.08, maximumSafeStepMeters);
        heightMeters = std::max(0.0, heightMeters - stepMeters);
    }
    return basalFloorElevationMeters;
}

} // namespace derivean::engine::surfaceRockFormations
