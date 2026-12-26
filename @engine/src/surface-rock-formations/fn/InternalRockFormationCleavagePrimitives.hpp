#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

// Discrete irregular stratigraphic bedding ledges with flat vertical cliff faces and crisp angular bedding-plane
// steps (eliminating periodic sinusoidal waffle-cone rings) while bounding vertical derivative cleanly for Lipschitz-
// safe sphere tracing and Dual Contouring.
[[nodiscard]] inline double evaluateSteppedStrataOffsetMeters(double elevationMeters, double bedThicknessMeters,
                                                              double phaseOffsetMeters, double amplitudeMeters,
                                                              std::uint64_t seedSalt) noexcept {
    const double safeThicknessMeters = std::max(bedThicknessMeters, 1.2);
    const double scaledElevation = (elevationMeters + phaseOffsetMeters) / safeThicknessMeters;
    const auto stratumIndex = static_cast<std::int64_t>(std::floor(scaledElevation));
    const double stratumFraction = scaledElevation - static_cast<double>(stratumIndex);
    const auto stratumResistance = [seedSalt](std::int64_t index) noexcept {
        const double unitValue =
            hashBitsToUnitDouble(hashRockFormationLattice(index, index * 3 + 7, seedSalt ^ 0xA24BAED4963EE407ULL));
        // Bias toward competent projecting ledges alternating with recessed shale/parting beds.
        return unitValue < 0.36 ? (-1.0 + 0.55 * (unitValue / 0.36)) : (0.12 + 0.88 * ((unitValue - 0.36) / 0.64));
    };
    const double lowerBedValue = stratumResistance(stratumIndex);
    const double upperBedValue = stratumResistance(stratumIndex + 1);
    const double stepTransition = simulation::math::evaluateSmoothStep(0.70, 0.98, stratumFraction);
    return amplitudeMeters * (lowerBedValue + stepTransition * (upperBedValue - lowerBedValue));
}

// Broad, ground-hugging talus/bedrock root flare spanning [-rockFormationBaseBurialMeters, +topFadeHeightMeters] so
// every rock formation anchors deeply into sloped terrain without pinched stems or hovering shadows.
[[nodiscard]] inline double evaluateFlaredBedrockRootMeters(double heightAboveFloorMeters, double maximumFlareMeters,
                                                            double topFadeHeightMeters = 1.55) noexcept {
    const double flareFraction =
        1.0 - simulation::math::evaluateSmoothStep(-0.55, std::max(topFadeHeightMeters, 0.35), heightAboveFloorMeters);
    return maximumFlareMeters * flareFraction;
}

// Eight-plane strike-aligned cleavage half-space prism with crisp bevels (0.04-0.12 m). Every plane pair is strictly
// even under (localStrikeMeters, localCrossMeters) -> (-localStrikeMeters, -localCrossMeters), ensuring bit-exact
// invariance across antipodal strike canonicalization flips and unit signed-distance gradients.
[[nodiscard]] inline double evaluateFacetedCleavagePrismDistanceMeters(
    double localStrikeMeters, double localCrossMeters, double halfStrikeMeters, double halfCrossMeters,
    double firstDiagonalCosine, double firstDiagonalSine, double firstDiagonalFraction, double secondDiagonalCosine,
    double secondDiagonalSine, double secondDiagonalFraction, double bevelRadiusMeters) noexcept {
    const double safeHalfStrikeMeters = std::max(halfStrikeMeters, 0.45);
    const double safeHalfCrossMeters = std::max(halfCrossMeters, 0.45);
    const double strikePlaneDistance = std::abs(localStrikeMeters) - safeHalfStrikeMeters;
    const double crossPlaneDistance = std::abs(localCrossMeters) - safeHalfCrossMeters;

    const double firstSupportMeters =
        safeHalfStrikeMeters * std::abs(firstDiagonalCosine) + safeHalfCrossMeters * std::abs(firstDiagonalSine);
    const double firstDiagonalDistance =
        std::abs(firstDiagonalCosine * localStrikeMeters + firstDiagonalSine * localCrossMeters) -
        firstDiagonalFraction * firstSupportMeters;

    const double secondSupportMeters =
        safeHalfStrikeMeters * std::abs(secondDiagonalCosine) + safeHalfCrossMeters * std::abs(secondDiagonalSine);
    const double secondDiagonalDistance =
        std::abs(secondDiagonalCosine * localStrikeMeters + secondDiagonalSine * localCrossMeters) -
        secondDiagonalFraction * secondSupportMeters;

    const double primaryDistance = smoothMaximumMeters(strikePlaneDistance, crossPlaneDistance, bevelRadiusMeters);
    const double obliqueDistance =
        smoothMaximumMeters(firstDiagonalDistance, secondDiagonalDistance, bevelRadiusMeters);
    return smoothMaximumMeters(primaryDistance, obliqueDistance, bevelRadiusMeters);
}

// Symmetric pitched cleavage roof half-space (unit gradient = 1.0) sculpting faceted alpine ridges, dihedral peaks,
// and beveled tor tops while remaining 180-degree-symmetric under strike canonicalization flips.
[[nodiscard]] inline double evaluatePitchedRidgeCleavageDistanceMeters(
    double localStrikeMeters, double localCrossMeters, double heightAboveFloorMeters, double ridgeHeightMeters,
    double axisCosine, double axisSine, double tiltSine, double tiltCosine) noexcept {
    const double acrossRidgeMeters = std::abs(axisCosine * localStrikeMeters + axisSine * localCrossMeters);
    return tiltSine * acrossRidgeMeters + tiltCosine * (heightAboveFloorMeters - ridgeHeightMeters);
}

struct RockFormationLatticeCellConfiguration {
    double spacingEastMeters = 15.0;
    double spacingSouthMeters = 15.0;
    std::uint64_t warpSeed = 0U;
    double warpAmplitudeMeters = 1.85;
    double warpSecondaryScale = 0.55;
    std::uint64_t latticeSeed = 0U;
    double clusterWavelengthMeters = 60.0;
    std::uint64_t clusterSeed = 0U;
    double baseOccupancyProbability = 0.30;
    double clusterOccupancyBoost = 0.44;
    double centerJitterFraction = 0.50;
};

struct RockFormationLatticeCellSample {
    std::uint64_t cellHash = 0U;
    double localStrikeMeters = 0.0;
    double localCrossMeters = 0.0;
    double heightAboveFloorMeters = 0.0;
    double burialFloorElevationMeters = 0.0;
    double currentMinimumDistanceMeters = 100.0;
};

[[nodiscard]] inline double rockFormationCellUnit(const RockFormationLatticeCellSample& cell,
                                                  std::uint64_t multiplier) noexcept {
    return hashBitsToUnitDouble(cell.cellHash * multiplier);
}

// Column-hoisted 2D lattice probe: runs warp + 3x3 cluster occupancy once per (chartX, chartZ) column and stores only
// occupied cells within [maximumHalfStrike + pad, maximumHalfCross + pad] for O(1) reuse across all vertical Y slices.
[[nodiscard]] inline PreparedRockFormationLatticeCells prepareRockFormationLatticeCells(
    glm::dvec2 chartPositionMeters, glm::dvec2 strikeAxisChart,
    const RockFormationLatticeCellConfiguration& configuration, double maximumHalfStrikeMeters,
    double maximumHalfCrossMeters, double horizontalPaddingMeters = 4.0) noexcept {
    PreparedRockFormationLatticeCells result{};
    const glm::dvec2 warpedChart =
        warpRockFormationChartPositionMeters(chartPositionMeters, configuration.warpSeed,
                                             configuration.warpAmplitudeMeters, configuration.warpSecondaryScale);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChart.x / configuration.spacingEastMeters));
    const auto centerCellSouth =
        static_cast<std::int64_t>(std::floor(warpedChart.y / configuration.spacingSouthMeters));
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double strikeLimit = maximumHalfStrikeMeters + horizontalPaddingMeters;
    const double crossLimit = maximumHalfCrossMeters + horizontalPaddingMeters;

    for (std::int64_t offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (std::int64_t offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const std::int64_t cellEast = centerCellEast + offsetEast;
            const std::int64_t cellSouth = centerCellSouth + offsetSouth;
            const std::uint64_t cellHash = hashRockFormationLattice(cellEast, cellSouth, configuration.latticeSeed);
            const double nominalEast = (static_cast<double>(cellEast) + 0.5) * configuration.spacingEastMeters;
            const double nominalSouth = (static_cast<double>(cellSouth) + 0.5) * configuration.spacingSouthMeters;
            const double clusterSignal =
                0.5 + 0.5 * evaluateSmoothValueNoise(nominalEast, nominalSouth, configuration.clusterWavelengthMeters,
                                                     configuration.clusterSeed);
            const double occupancyThreshold =
                configuration.baseOccupancyProbability + configuration.clusterOccupancyBoost * clusterSignal;
            if (hashBitsToUnitDouble(cellHash * 0xD1B54A32D192ED03ULL) >= occupancyThreshold) {
                continue;
            }
            const glm::dvec2 cellCenter{
                nominalEast + (hashBitsToUnitDouble(cellHash * 0x369DEA0F31A53F85ULL) - 0.5) *
                                  configuration.centerJitterFraction * configuration.spacingEastMeters,
                nominalSouth + (hashBitsToUnitDouble(cellHash * 0x2545F4914F6CDD1DULL) - 0.5) *
                                   configuration.centerJitterFraction * configuration.spacingSouthMeters,
            };
            const glm::dvec2 deltaChart = warpedChart - cellCenter;
            const double localStrike = glm::dot(deltaChart, strikeUnit);
            const double localCross = glm::dot(deltaChart, crossUnit);
            if (std::abs(localStrike) > strikeLimit || std::abs(localCross) > crossLimit) {
                continue;
            }
            result.cells[result.count++] = PreparedRockFormationLatticeCell{cellHash, localStrike, localCross};
        }
    }
    return result;
}

template <typename CellDistanceEvaluator>
[[nodiscard]] inline double evaluateRockFormationLatticeMinimumDistanceMeters(
    glm::dvec2 chartPositionMeters, double elevationMeters, double localFloorElevationMeters,
    glm::dvec2 strikeAxisChart, const RockFormationLatticeCellConfiguration& configuration,
    double inactiveDistanceMeters, double smoothUnionRadiusMeters, CellDistanceEvaluator&& evaluateCellDistanceMeters,
    const PreparedRockFormationLatticeCells* hoistedCells = nullptr) noexcept {
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;
    const PreparedRockFormationLatticeCells localCells =
        hoistedCells != nullptr
            ? *hoistedCells
            : prepareRockFormationLatticeCells(chartPositionMeters, strikeAxisChart, configuration, 1.0e6, 1.0e6, 0.0);
    double minimumDistanceMeters = inactiveDistanceMeters;
    for (std::uint8_t index = 0U; index < localCells.count; ++index) {
        const PreparedRockFormationLatticeCell& cell = localCells.cells[index];
        const double cellDistanceMeters = evaluateCellDistanceMeters(
            RockFormationLatticeCellSample{cell.cellHash, cell.localStrikeMeters, cell.localCrossMeters,
                                           heightAboveFloorMeters, burialFloorElevationMeters, minimumDistanceMeters});
        if (cellDistanceMeters < inactiveDistanceMeters) {
            minimumDistanceMeters =
                smoothMinimumMeters(minimumDistanceMeters, cellDistanceMeters, smoothUnionRadiusMeters);
        }
    }
    return minimumDistanceMeters;
}

// Sharp dihedral rock joint cleft active strictly above startHeightMeters so buried bedrock roots stay solid.
[[nodiscard]] inline double evaluateDihedralJointCrackDistanceMeters(double localStrikeMeters, double localCrossMeters,
                                                                     double heightAboveFloorMeters, double axisCosine,
                                                                     double axisSine, double offsetFromCenterMeters,
                                                                     double crackHalfWidthMeters,
                                                                     double startHeightMeters) noexcept {
    const double distanceFromCrackPlane =
        std::abs(std::abs(axisCosine * localStrikeMeters + axisSine * localCrossMeters) - offsetFromCenterMeters) -
        crackHalfWidthMeters;
    return std::max(distanceFromCrackPlane, startHeightMeters - heightAboveFloorMeters);
}

} // namespace derivean::engine::surfaceRockFormations::detail
