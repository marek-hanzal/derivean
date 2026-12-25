#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

struct SandstoneLatticeCellCandidate {
    bool occupied = false;
    glm::dvec2 centerChartMeters{};
    double rawPillarHeightMeters = 0.0;
    double roofElevationMeters = 0.0;
    double capHalfStrikeMeters = 0.0;
    double capHalfCrossMeters = 0.0;
    double waistHalfStrikeMeters = 0.0;
    double cornerRadiusMeters = 0.55;
    double overhangStrength = 0.0;
    std::uint64_t cellHash = 0U;
};

[[nodiscard]] inline SandstoneLatticeCellCandidate evaluateSandstoneLatticeCell(std::int64_t cellEast,
                                                                                std::int64_t cellSouth,
                                                                                double basalFloorElevationMeters,
                                                                                double targetMaximumHeightMeters,
                                                                                std::uint64_t planetSeed) noexcept {
    constexpr double spacingEastMeters = 13.0;
    constexpr double spacingSouthMeters = 13.5;
    const std::uint64_t cellHash = hashRockFormationLattice(cellEast, cellSouth, planetSeed ^ 0x13579BDFULL);
    const double nominalEastMeters = (static_cast<double>(cellEast) + 0.5) * spacingEastMeters;
    const double nominalSouthMeters = (static_cast<double>(cellSouth) + 0.5) * spacingSouthMeters;
    const double clusterSignal =
        0.5 + 0.5 * evaluateSmoothValueNoise(nominalEastMeters, nominalSouthMeters, 64.0, planetSeed ^ 0xA5A5F00DULL);
    if (hashBitsToUnitDouble(cellHash * 0xD1B54A32D192ED03ULL) >= 0.30 + 0.46 * clusterSignal) {
        return {};
    }

    const auto hashUnit = [cellHash](std::uint64_t multiplier) noexcept {
        return hashBitsToUnitDouble(cellHash * multiplier);
    };
    const double hashHeight = hashBitsToUnitDouble(cellHash);
    const double hashRecess = hashUnit(0x94D049BB133111EBULL);
    const double rawPillarHeightMeters =
        targetMaximumHeightMeters * (0.44 + 0.56 * (hashHeight * (1.24 - 0.24 * hashHeight)));
    const double emergenceScale = 0.35 + 0.65 * simulation::math::evaluateSmoothStep(0.0, 2.5, rawPillarHeightMeters);
    const double overhangStrength = simulation::math::evaluateSmoothStep(4.5, 8.5, rawPillarHeightMeters);
    const double capHalfStrikeMeters = (2.75 + 1.95 * hashUnit(0x9E3779B97F4A7C15ULL)) * emergenceScale;
    const double capHalfCrossMeters = (2.55 + 1.85 * hashUnit(0xBF58476D1CE4E5B9ULL)) * emergenceScale;
    const double undercutDepthMeters = (1.65 + 0.55 * hashRecess) * overhangStrength * emergenceScale;
    return SandstoneLatticeCellCandidate{
        .occupied = true,
        .centerChartMeters = {nominalEastMeters + (hashUnit(0x369DEA0F31A53F85ULL) - 0.5) * 0.52 * spacingEastMeters,
                              nominalSouthMeters + (hashUnit(0x2545F4914F6CDD1DULL) - 0.5) * 0.52 * spacingSouthMeters},
        .rawPillarHeightMeters = rawPillarHeightMeters,
        .roofElevationMeters = evaluateHorizontalBeddingRoofElevationMeters(
            basalFloorElevationMeters, rawPillarHeightMeters, hashUnit(0x632BE59BD9B4E019ULL) * 6.0, 8.0),
        .capHalfStrikeMeters = capHalfStrikeMeters,
        .capHalfCrossMeters = capHalfCrossMeters,
        .waistHalfStrikeMeters = std::max(1.20, capHalfStrikeMeters - undercutDepthMeters),
        .cornerRadiusMeters = 0.55 + 0.30 * hashRecess,
        .overhangStrength = overhangStrength,
        .cellHash = cellHash,
    };
}

inline void insertClosestSandstonePillar(PreparedRockFormationColumn& column,
                                         const PreparedSandstonePillarColumn& candidate) noexcept {
    if (column.sandstonePillarCount < column.sandstonePillars.size()) {
        column.sandstonePillars[column.sandstonePillarCount++] = candidate;
        return;
    }
    std::size_t farthestIndex = 0U;
    for (std::size_t index = 1U; index < column.sandstonePillars.size(); ++index) {
        if (column.sandstonePillars[index].horizontalLowerBoundMeters >
            column.sandstonePillars[farthestIndex].horizontalLowerBoundMeters) {
            farthestIndex = index;
        }
    }
    if (candidate.horizontalLowerBoundMeters < column.sandstonePillars[farthestIndex].horizontalLowerBoundMeters) {
        column.sandstonePillars[farthestIndex] = candidate;
    }
}

inline void tryInsertSandstoneBridge(PreparedRockFormationColumn& column, glm::dvec2 warpedChartMeters,
                                     const SandstoneLatticeCellCandidate& firstCell,
                                     const SandstoneLatticeCellCandidate& secondCell, double sandstoneWeight,
                                     std::uint64_t pairHash) noexcept {
    if (!firstCell.occupied || !secondCell.occupied || hashBitsToUnitDouble(pairHash) >= 0.28) {
        return;
    }
    const double minimumRawHeight = std::min(firstCell.rawPillarHeightMeters, secondCell.rawPillarHeightMeters);
    const double bridgeStrength = simulation::math::evaluateSmoothStep(0.25, 0.55, sandstoneWeight) *
                                  simulation::math::evaluateSmoothStep(8.5, 11.5, minimumRawHeight);
    if (bridgeStrength <= 1.0e-4) {
        return;
    }
    const glm::dvec2 spanVector = secondCell.centerChartMeters - firstCell.centerChartMeters;
    const double spanLengthMeters = glm::length(spanVector);
    if (spanLengthMeters < 6.5 || spanLengthMeters > 19.5) {
        return;
    }
    const glm::dvec2 spanAxis = spanVector / spanLengthMeters;
    const glm::dvec2 perpendicularAxis{-spanAxis.y, spanAxis.x};
    const glm::dvec2 deltaFromMidpoint =
        warpedChartMeters - 0.5 * (firstCell.centerChartMeters + secondCell.centerChartMeters);
    const double localAlongMeters = glm::dot(deltaFromMidpoint, spanAxis);
    const double localAcrossMeters = glm::dot(deltaFromMidpoint, perpendicularAxis);
    const double halfLengthMeters = 0.5 * spanLengthMeters;
    const double halfWidthMeters = 1.75 * bridgeStrength;
    const PreparedSandstoneBridgeColumn bridge{
        .localAlongMeters = localAlongMeters,
        .localAcrossMeters = localAcrossMeters,
        .spanAxisChart = spanAxis,
        .halfLengthMeters = halfLengthMeters,
        .halfWidthMeters = halfWidthMeters,
        .deckElevationMeters = std::min(std::min(firstCell.roofElevationMeters, secondCell.roofElevationMeters) - 0.45,
                                        column.basalFloorElevationMeters + 4.35 + 2.45 * bridgeStrength),
        .archBaseElevationMeters = column.basalFloorElevationMeters,
        .horizontalLowerBoundMeters = std::max(std::abs(localAlongMeters) - (halfLengthMeters + 0.40),
                                               std::abs(localAcrossMeters) - (halfWidthMeters + 0.40)),
    };
    if (column.sandstoneBridgeCount < column.sandstoneBridges.size()) {
        column.sandstoneBridges[column.sandstoneBridgeCount++] = bridge;
    } else if (bridge.horizontalLowerBoundMeters < column.sandstoneBridges[1U].horizontalLowerBoundMeters) {
        column.sandstoneBridges[1U] = bridge;
    }
}

// Prepares the closest organic strike-oriented Adrspach / Teplicke skaly sandstone towers and connecting pillar-to-
// pillar natural bridges once per (chartEast, chartSouth) column (Bruthans et al. 2014; Young, Wray and Young 2009).
inline void populatePreparedSandstoneRockCityColumn(PreparedRockFormationColumn& column,
                                                    const RockFormationProvinceWeights& provinceWeights) noexcept {
    const double sandstoneWeight = provinceWeights.sandstoneRockCityWeight;
    if (sandstoneWeight < rockFormationMinimumActiveProvinceWeight) {
        return;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, sandstoneWeight, sandstoneMaximumPillarHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return;
    }

    column.sandstoneActive = true;
    constexpr double spacingEastMeters = 13.0;
    constexpr double spacingSouthMeters = 13.5;
    const glm::dvec2 warpedChartMeters =
        warpRockFormationChartPositionMeters(column.chartPositionMeters, column.planetSeed, 2.35, 0.72);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChartMeters.x / spacingEastMeters));
    const auto centerCellSouth = static_cast<std::int64_t>(std::floor(warpedChartMeters.y / spacingSouthMeters));
    const glm::dvec2 strikeUnit = column.strikeAxisChart;
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};

    std::array<SandstoneLatticeCellCandidate, 9U> cellGrid{};
    for (int offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (int offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const std::size_t gridSlot = static_cast<std::size_t>((offsetSouth + 1) * 3 + (offsetEast + 1));
            const auto cell = evaluateSandstoneLatticeCell(centerCellEast + offsetEast, centerCellSouth + offsetSouth,
                                                           column.basalFloorElevationMeters, targetMaximumHeightMeters,
                                                           column.planetSeed);
            cellGrid[gridSlot] = cell;
            if (!cell.occupied) {
                continue;
            }
            const glm::dvec2 deltaChart = warpedChartMeters - cell.centerChartMeters;
            const double localStrikeMeters = glm::dot(deltaChart, strikeUnit);
            const double localCrossMeters = glm::dot(deltaChart, crossUnit);
            const double horizontalLowerBound =
                std::max(std::abs(localStrikeMeters) - (cell.capHalfStrikeMeters + 1.35),
                         std::abs(localCrossMeters) - (cell.capHalfCrossMeters + 1.35));
            if (column.sandstonePillarCount >= column.sandstonePillars.size() && horizontalLowerBound >= 8.0) {
                continue;
            }
            const auto phaseAngle = [cellHash = cell.cellHash](std::uint64_t multiplier) noexcept {
                return 2.0 * std::numbers::pi * hashBitsToUnitDouble(cellHash * multiplier);
            };
            const double phaseOne = phaseAngle(0x517CC1B727220A95ULL);
            const double phaseTwo = phaseAngle(0x9E3779B97F4A7C15ULL);
            const double lobePhaseTwo = phaseAngle(0xBF58476D1CE4E5B9ULL);
            const double lobePhaseFour = phaseAngle(0x94D049BB133111EBULL);
            PreparedSandstonePillarColumn pillar{
                .localStrikeMeters = localStrikeMeters,
                .localCrossMeters = localCrossMeters,
                .roofElevationMeters = cell.roofElevationMeters,
                .pillarHeightMeters = cell.rawPillarHeightMeters,
                .capHalfStrikeMeters = cell.capHalfStrikeMeters,
                .capHalfCrossMeters = cell.capHalfCrossMeters,
                .waistHalfStrikeMeters = cell.waistHalfStrikeMeters,
                .cornerRadiusMeters = cell.cornerRadiusMeters,
                .horizontalLowerBoundMeters = horizontalLowerBound,
                .sineBeddingPhaseOne = std::sin(phaseOne),
                .cosineBeddingPhaseOne = std::cos(phaseOne),
                .sineBeddingPhaseTwo = std::sin(phaseTwo),
                .cosineBeddingPhaseTwo = std::cos(phaseTwo),
                .lobeAmplitudeTwoMeters = 0.24 + 0.16 * hashBitsToUnitDouble(cell.cellHash * 0x100000001B3ULL),
                .cosineLobePhaseTwo = std::cos(lobePhaseTwo),
                .sineLobePhaseTwo = std::sin(lobePhaseTwo),
                .lobeAmplitudeFourMeters = 0.12 + 0.10 * hashBitsToUnitDouble(cell.cellHash * 0xC6A4A7935BD1E995ULL),
                .cosineLobePhaseFour = std::cos(lobePhaseFour),
                .sineLobePhaseFour = std::sin(lobePhaseFour),
                .overhangStrength = cell.overhangStrength,
            };
            insertClosestSandstonePillar(column, pillar);
        }
    }

    for (int offsetSouth = 0; offsetSouth < 3; ++offsetSouth) {
        for (int offsetEast = 0; offsetEast < 3; ++offsetEast) {
            const std::size_t slot = static_cast<std::size_t>(offsetSouth * 3 + offsetEast);
            const std::int64_t cellEast = centerCellEast + offsetEast - 1;
            const std::int64_t cellSouth = centerCellSouth + offsetSouth - 1;
            if (offsetEast < 2) {
                tryInsertSandstoneBridge(
                    column, warpedChartMeters, cellGrid[slot], cellGrid[slot + 1U], sandstoneWeight,
                    hashRockFormationLattice(cellEast, cellSouth, column.planetSeed ^ 0xCAFEBABEULL));
            }
            if (offsetSouth < 2) {
                tryInsertSandstoneBridge(
                    column, warpedChartMeters, cellGrid[slot], cellGrid[slot + 3U], sandstoneWeight,
                    hashRockFormationLattice(cellEast, cellSouth, column.planetSeed ^ 0xDEADBEEFULL));
            }
        }
    }

    std::sort(column.sandstonePillars.begin(), column.sandstonePillars.begin() + column.sandstonePillarCount,
              [](const PreparedSandstonePillarColumn& first, const PreparedSandstonePillarColumn& second) noexcept {
                  return first.horizontalLowerBoundMeters < second.horizontalLowerBoundMeters;
              });
    double minimumBound = column.sandstonePillarCount > 0U ? column.sandstonePillars[0U].horizontalLowerBoundMeters
                                                           : inactiveRockFormationDistanceMeters;
    for (std::uint32_t bridgeIndex = 0U; bridgeIndex < column.sandstoneBridgeCount; ++bridgeIndex) {
        minimumBound = std::min(minimumBound, column.sandstoneBridges[bridgeIndex].horizontalLowerBoundMeters);
    }
    column.minimumSandstoneHorizontalBoundMeters = minimumBound;
}

} // namespace derivean::engine::surfaceRockFormations::detail
