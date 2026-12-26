#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"

#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalAlpineCragDistance.hpp"
#include "surface-rock-formations/fn/InternalBedrockOutcropTorDistance.hpp"
#include "surface-rock-formations/fn/InternalEscarpmentLedgeDistance.hpp"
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

    column.seaCliffActive = provinceWeights.seaCliffArchWeight >= rockFormationMinimumActiveProvinceWeight;
    if (provinceWeights.karstTowerWeight >= rockFormationMinimumActiveProvinceWeight) {
        column.karstCells = detail::prepareRockFormationLatticeCells(
            chartPositionMeters, column.strikeAxisChart, detail::makeKarstTowerLatticeConfiguration(planetSeed), 13.5,
            13.5);
        column.karstActive = column.karstCells.count > 0U;
    }
    if (provinceWeights.alpineCragWeight >= rockFormationMinimumActiveProvinceWeight) {
        column.alpineCragCells =
            detail::prepareRockFormationLatticeCells(chartPositionMeters, column.strikeAxisChart,
                                                     detail::makeAlpineCragLatticeConfiguration(planetSeed), 13.0, 7.0);
        column.alpineCragActive = column.alpineCragCells.count > 0U;
    }
    if (provinceWeights.escarpmentLedgeWeight >= rockFormationMinimumActiveProvinceWeight) {
        column.escarpmentLedgeCells = detail::prepareRockFormationLatticeCells(
            chartPositionMeters, column.strikeAxisChart, detail::makeEscarpmentLedgeLatticeConfiguration(planetSeed),
            14.0, 6.5);
        column.escarpmentLedgeActive = column.escarpmentLedgeCells.count > 0U;
    }
    if (provinceWeights.bedrockOutcropTorWeight >= rockFormationMinimumActiveProvinceWeight) {
        column.bedrockOutcropTorCells = detail::prepareRockFormationLatticeCells(
            chartPositionMeters, column.strikeAxisChart, detail::makeBedrockOutcropTorLatticeConfiguration(planetSeed),
            10.5, 7.5);
        column.bedrockOutcropTorActive = column.bedrockOutcropTorCells.count > 0U;
    }
    detail::populatePreparedSandstoneRockCityColumn(column, provinceWeights);
    return column;
}

double evaluatePreparedRockFormationColumnOffsetDistanceMeters(const PreparedRockFormationColumn& column,
                                                               glm::dvec3 chartOffsetMeters,
                                                               double floorElevationOffsetMeters,
                                                               double baseElevationMeters) noexcept {
    if (!column.hasAnyActiveRegime() || !std::isfinite(baseElevationMeters)) {
        return detail::inactiveRockFormationDistanceMeters;
    }
    const double elevationMeters = baseElevationMeters + chartOffsetMeters.y;
    const double localFloorElevationMeters = column.basalFloorElevationMeters + floorElevationOffsetMeters;
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;
    if (heightAboveFloorMeters >
        column.provinceWeights.maximumFormationHeightMeters + rockFormationVerticalGridMarginMeters) {
        return heightAboveFloorMeters - column.provinceWeights.maximumFormationHeightMeters;
    }
    if (heightAboveFloorMeters < -(rockFormationBaseBurialMeters + 0.50)) {
        return -(heightAboveFloorMeters + rockFormationBaseBurialMeters);
    }

    const glm::dvec2 horizontalOffset{chartOffsetMeters.x, chartOffsetMeters.z};
    const bool zeroHorizontalOffset = horizontalOffset.x == 0.0 && horizontalOffset.y == 0.0;
    const glm::dvec2 offsetChart = column.chartPositionMeters + horizontalOffset;
    constexpr double regimeUnionBevelMeters = 0.12;

    double combinedDistance = detail::inactiveRockFormationDistanceMeters;
    if (column.sandstoneActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluatePreparedSandstoneDistanceMeters(column, elevationMeters, localFloorElevationMeters,
                                                            horizontalOffset.x, horizontalOffset.y),
            regimeUnionBevelMeters);
    }
    if (column.karstActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateKarstTowerDistanceMeters(offsetChart, elevationMeters, localFloorElevationMeters,
                                                     column.provinceWeights, column.strikeAxisChart, column.planetSeed,
                                                     zeroHorizontalOffset ? &column.karstCells : nullptr),
            regimeUnionBevelMeters);
    }
    if (column.seaCliffActive) {
        combinedDistance =
            detail::smoothMinimumMeters(combinedDistance,
                                        detail::evaluateSeaCliffArchDistanceMeters(
                                            offsetChart, elevationMeters, localFloorElevationMeters,
                                            column.provinceWeights, column.strikeAxisChart, column.planetSeed),
                                        regimeUnionBevelMeters);
    }
    if (column.alpineCragActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateAlpineCragDistanceMeters(offsetChart, elevationMeters, localFloorElevationMeters,
                                                     column.provinceWeights, column.strikeAxisChart, column.planetSeed,
                                                     zeroHorizontalOffset ? &column.alpineCragCells : nullptr),
            regimeUnionBevelMeters);
    }
    if (column.escarpmentLedgeActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateEscarpmentLedgeDistanceMeters(
                offsetChart, elevationMeters, localFloorElevationMeters, column.provinceWeights, column.strikeAxisChart,
                column.planetSeed, zeroHorizontalOffset ? &column.escarpmentLedgeCells : nullptr),
            regimeUnionBevelMeters);
    }
    if (column.bedrockOutcropTorActive) {
        combinedDistance = detail::smoothMinimumMeters(
            combinedDistance,
            detail::evaluateBedrockOutcropTorDistanceMeters(
                offsetChart, elevationMeters, localFloorElevationMeters, column.provinceWeights, column.strikeAxisChart,
                column.planetSeed, zeroHorizontalOffset ? &column.bedrockOutcropTorCells : nullptr),
            regimeUnionBevelMeters);
    }
    return detail::smoothMaximumMeters(combinedDistance, -(heightAboveFloorMeters + rockFormationBaseBurialMeters),
                                       0.08);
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
    if (!column.hasAnyActiveRegime()) {
        return basalFloorElevationMeters;
    }
    const bool onlySandstoneActive = column.sandstoneActive && !column.karstActive && !column.seaCliffActive &&
                                     !column.alpineCragActive && !column.escarpmentLedgeActive &&
                                     !column.bedrockOutcropTorActive;
    if (onlySandstoneActive && column.minimumSandstoneHorizontalBoundMeters > 0.50) {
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
        const double stepMeters = std::clamp(signedDistance * 0.40, 0.08, maximumSafeStepMeters);
        heightMeters = std::max(0.0, heightMeters - stepMeters);
    }
    return basalFloorElevationMeters;
}

} // namespace derivean::engine::surfaceRockFormations
