#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/MicroClutterTileBounds.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes::detail {

struct SphereFaceLatticeWindow {
    std::int64_t faceIndex = 0;
    std::int64_t minimumHorizontal = 0;
    std::int64_t maximumHorizontal = -1;
    std::int64_t minimumVertical = 0;
    std::int64_t maximumVertical = -1;
};

struct PlanetFixedLatticeCandidate {
    std::uint64_t cellSeed = 0U;
    std::int64_t horizontalCell = 0;
    std::int64_t verticalCell = 0;
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    double dominantAxisCosine = 1.0;
};

// Canonical 6-face planet-fixed cube projection (0=+X..5=-Z) with strict tie breaking for zero tile or rebase seams.
[[nodiscard]] inline std::int64_t selectDominantSphereFaceIndex(const core::Vector3Double& unitDirection) noexcept {
    const double absoluteX = std::abs(unitDirection.coordinateX);
    const double absoluteY = std::abs(unitDirection.coordinateY);
    const double absoluteZ = std::abs(unitDirection.coordinateZ);
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        return unitDirection.coordinateX >= 0.0 ? 0 : 1;
    }
    if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        return unitDirection.coordinateY >= 0.0 ? 2 : 3;
    }
    return unitDirection.coordinateZ >= 0.0 ? 4 : 5;
}

inline void extractSphereFacePlaneCoordinates(const core::Vector3Double& surfacePositionMeters, std::int64_t faceIndex,
                                              double& horizontalMetersOut, double& verticalMetersOut) noexcept {
    horizontalMetersOut = faceIndex < 2 ? surfacePositionMeters.coordinateY : surfacePositionMeters.coordinateX;
    verticalMetersOut = faceIndex < 4 ? surfacePositionMeters.coordinateZ : surfacePositionMeters.coordinateY;
}

[[nodiscard]] inline bool reconstructSphereDirectionFromFacePlane(std::int64_t faceIndex, double horizontalMeters,
                                                                  double verticalMeters, double planetRadiusMeters,
                                                                  core::Vector3Double& unitDirectionOut,
                                                                  double& dominantAxisCosineOut) noexcept {
    const double remainingSquared =
        planetRadiusMeters * planetRadiusMeters - horizontalMeters * horizontalMeters - verticalMeters * verticalMeters;
    if (!(remainingSquared > 0.0)) {
        return false;
    }
    const double dominantMagnitude = std::sqrt(remainingSquared);
    const double signedDominant = (faceIndex % 2 == 0) ? dominantMagnitude : -dominantMagnitude;
    const core::Vector3Double pointMeters =
        faceIndex < 2 ? core::Vector3Double{signedDominant, horizontalMeters, verticalMeters}
                      : (faceIndex < 4 ? core::Vector3Double{horizontalMeters, signedDominant, verticalMeters}
                                       : core::Vector3Double{horizontalMeters, verticalMeters, signedDominant});
    const core::Vector3Double candidateDirection = sanitizeUnitDirectionVector(pointMeters);
    if (selectDominantSphereFaceIndex(candidateDirection) != faceIndex) {
        return false;
    }
    unitDirectionOut = candidateDirection;
    dominantAxisCosineOut = std::clamp(dominantMagnitude / planetRadiusMeters, 0.577, 1.0);
    return true;
}

// 2x2 Bayer low-discrepancy stratified survival roll (Bayer 1973; Steele, Lea & Flood 2014; docs/credits.md).
[[nodiscard]] inline double evaluateStratifiedCellSurvivalRoll(std::int64_t latticeHorizontal,
                                                               std::int64_t latticeVertical,
                                                               std::uint64_t randomBits) noexcept {
    const std::uint64_t bitHorizontal = static_cast<std::uint64_t>(latticeHorizontal) & 1ULL;
    const std::uint64_t bitVertical = static_cast<std::uint64_t>(latticeVertical) & 1ULL;
    const std::uint64_t bayerIndex = ((bitHorizontal ^ bitVertical) << 1ULL) | bitVertical;
    return 0.25 * (static_cast<double>(bayerIndex) + convertBitsToUnitDouble(randomBits));
}

[[nodiscard]] inline double evaluateMatterClassAffinity(const ArchetypeVolumeSample& volumeSample,
                                                        std::uint8_t targetMatterClass) noexcept {
    if (volumeSample.primaryMatterClass == targetMatterClass) {
        return 1.0;
    }
    return volumeSample.secondaryMatterClass == targetMatterClass
               ? std::clamp(static_cast<double>(volumeSample.secondaryMatterBlend), 0.0, 1.0)
               : 0.0;
}

[[nodiscard]] inline double computeTerrainSlopeGradient(const core::Vector3Double& terrainNormalUnit,
                                                        const core::Vector3Double& radialUpUnit,
                                                        double columnFallbackSlopeGradient) noexcept {
    const double upwardCosine = std::clamp(core::computeDotProduct(terrainNormalUnit, radialUpUnit), -1.0, 1.0);
    const double normalSlopeGradient =
        upwardCosine > 1.0e-3 ? std::sqrt(std::max(0.0, 1.0 - upwardCosine * upwardCosine)) / upwardCosine : 10.0;
    return std::max(normalSlopeGradient, sanitizeNonNegativeDouble(columnFallbackSlopeGradient));
}

[[nodiscard]] inline double resolveTilePlanetRadiusMeters(const MicroClutterTileBounds& tileBounds) noexcept {
    return (std::isfinite(tileBounds.planetRadiusMeters) && tileBounds.planetRadiusMeters > 0.0)
               ? tileBounds.planetRadiusMeters
               : defaultPlanetRadiusMeters;
}

[[nodiscard]] inline core::Vector3Double projectTileChartToUnitDirection(const MicroClutterTileBounds& tileBounds,
                                                                         double eastMeters,
                                                                         double southMeters) noexcept {
    const double inverseRadius = 1.0 / resolveTilePlanetRadiusMeters(tileBounds);
    return sanitizeUnitDirectionVector(
        core::addVectors(tileBounds.chartOriginUnitDirection,
                         core::addVectors(core::scaleVector(tileBounds.chartEastUnit, eastMeters * inverseRadius),
                                          core::scaleVector(tileBounds.chartSouthUnit, southMeters * inverseRadius))));
}

[[nodiscard]] inline bool projectUnitDirectionToTileChart(const MicroClutterTileBounds& tileBounds,
                                                          const core::Vector3Double& unitDirection,
                                                          double& eastMetersOut, double& southMetersOut) noexcept {
    const double upwardProjection = core::computeDotProduct(unitDirection, tileBounds.chartOriginUnitDirection);
    if (!(upwardProjection > 1.0e-6)) {
        return false;
    }
    const double scaleMeters = resolveTilePlanetRadiusMeters(tileBounds) / upwardProjection;
    eastMetersOut = scaleMeters * core::computeDotProduct(unitDirection, tileBounds.chartEastUnit);
    southMetersOut = scaleMeters * core::computeDotProduct(unitDirection, tileBounds.chartSouthUnit);
    return std::isfinite(eastMetersOut) && std::isfinite(southMetersOut);
}

[[nodiscard]] inline std::size_t collectActiveFaceWindows(
    const std::array<core::Vector3Double, 4U>& cornerDirections, double planetRadiusMeters, double latticeSpacingMeters,
    std::array<SphereFaceLatticeWindow, 4U>& windowsOut) noexcept {
    std::array<std::int64_t, 4U> uniqueFaces{};
    std::size_t uniqueFaceCount = 0U;
    for (const core::Vector3Double& cornerDirection : cornerDirections) {
        const std::int64_t faceIndex = selectDominantSphereFaceIndex(cornerDirection);
        if (std::find(uniqueFaces.begin(), uniqueFaces.begin() + static_cast<std::ptrdiff_t>(uniqueFaceCount),
                      faceIndex) == uniqueFaces.begin() + static_cast<std::ptrdiff_t>(uniqueFaceCount)) {
            uniqueFaces[uniqueFaceCount++] = faceIndex;
        }
    }
    const double inverseSpacing = 1.0 / latticeSpacingMeters;
    for (std::size_t slot = 0U; slot < uniqueFaceCount; ++slot) {
        const std::int64_t faceIndex = uniqueFaces[slot];
        double minimumHorizontal = std::numeric_limits<double>::infinity(), maximumHorizontal = -minimumHorizontal;
        double minimumVertical = minimumHorizontal, maximumVertical = maximumHorizontal;
        for (const core::Vector3Double& cornerDirection : cornerDirections) {
            double horizontalMeters = 0.0, verticalMeters = 0.0;
            extractSphereFacePlaneCoordinates(core::scaleVector(cornerDirection, planetRadiusMeters), faceIndex,
                                              horizontalMeters, verticalMeters);
            minimumHorizontal = std::min(minimumHorizontal, horizontalMeters);
            maximumHorizontal = std::max(maximumHorizontal, horizontalMeters);
            minimumVertical = std::min(minimumVertical, verticalMeters);
            maximumVertical = std::max(maximumVertical, verticalMeters);
        }
        windowsOut[slot] = SphereFaceLatticeWindow{
            .faceIndex = faceIndex,
            .minimumHorizontal = static_cast<std::int64_t>(std::floor(minimumHorizontal * inverseSpacing)) - 1,
            .maximumHorizontal = static_cast<std::int64_t>(std::floor(maximumHorizontal * inverseSpacing)) + 1,
            .minimumVertical = static_cast<std::int64_t>(std::floor(minimumVertical * inverseSpacing)) - 1,
            .maximumVertical = static_cast<std::int64_t>(std::floor(maximumVertical * inverseSpacing)) + 1,
        };
    }
    return uniqueFaceCount;
}

template <typename AnchorConsumer>
void forEachPlanetFixedClusterAnchorCandidate(const MicroClutterTileBounds& tileBounds, std::uint64_t planetSeed,
                                              std::uint64_t streamSalt, double anchorSpacingMeters,
                                              double haloPaddingMeters, AnchorConsumer&& consumeAnchor) {
    if (!(tileBounds.edgeMeters > 0.0) || !(anchorSpacingMeters > 0.0)) {
        return;
    }
    const double safeRadiusMeters = resolveTilePlanetRadiusMeters(tileBounds);
    const double safeHaloMeters = sanitizeNonNegativeDouble(haloPaddingMeters);
    const double westPadded = tileBounds.westMeters - safeHaloMeters;
    const double eastPadded = tileBounds.westMeters + tileBounds.edgeMeters + safeHaloMeters;
    const double northPadded = tileBounds.northMeters - safeHaloMeters;
    const double southPadded = tileBounds.northMeters + tileBounds.edgeMeters + safeHaloMeters;
    const std::array<core::Vector3Double, 4U> cornerDirections{{
        projectTileChartToUnitDirection(tileBounds, westPadded, northPadded),
        projectTileChartToUnitDirection(tileBounds, eastPadded, northPadded),
        projectTileChartToUnitDirection(tileBounds, westPadded, southPadded),
        projectTileChartToUnitDirection(tileBounds, eastPadded, southPadded),
    }};
    std::array<SphereFaceLatticeWindow, 4U> faceWindows{};
    const std::size_t faceWindowCount =
        collectActiveFaceWindows(cornerDirections, safeRadiusMeters, anchorSpacingMeters, faceWindows);

    for (std::size_t windowIndex = 0U; windowIndex < faceWindowCount; ++windowIndex) {
        const SphereFaceLatticeWindow& window = faceWindows[windowIndex];
        for (std::int64_t verticalCell = window.minimumVertical; verticalCell <= window.maximumVertical;
             ++verticalCell) {
            for (std::int64_t horizontalCell = window.minimumHorizontal; horizontalCell <= window.maximumHorizontal;
                 ++horizontalCell) {
                const std::uint64_t cellSeed =
                    hashLatticeCoordinates(horizontalCell, verticalCell, window.faceIndex, planetSeed ^ streamSalt);
                const double horizontalMeters =
                    (static_cast<double>(horizontalCell) +
                     convertBitsToUnitDouble(mixSplitMix64Bits(cellSeed ^ 0x1111111111111111ULL))) *
                    anchorSpacingMeters;
                const double verticalMeters =
                    (static_cast<double>(verticalCell) +
                     convertBitsToUnitDouble(mixSplitMix64Bits(cellSeed ^ 0x2222222222222222ULL))) *
                    anchorSpacingMeters;
                core::Vector3Double candidateDirection{};
                double dominantAxisCosine = 1.0, chartEastMeters = 0.0, chartSouthMeters = 0.0;
                if (!reconstructSphereDirectionFromFacePlane(window.faceIndex, horizontalMeters, verticalMeters,
                                                             safeRadiusMeters, candidateDirection,
                                                             dominantAxisCosine) ||
                    !projectUnitDirectionToTileChart(tileBounds, candidateDirection, chartEastMeters,
                                                     chartSouthMeters) ||
                    chartEastMeters < westPadded || chartEastMeters >= eastPadded || chartSouthMeters < northPadded ||
                    chartSouthMeters >= southPadded) {
                    continue;
                }
                if (!consumeAnchor(PlanetFixedLatticeCandidate{cellSeed, horizontalCell, verticalCell,
                                                               candidateDirection, dominantAxisCosine})) {
                    return;
                }
            }
        }
    }
}

[[nodiscard]] inline bool isDirectionInsideMicroClutterTile(const MicroClutterTileBounds& tileBounds,
                                                            const core::Vector3Double& unitDirection) noexcept {
    double chartEastMeters = 0.0, chartSouthMeters = 0.0;
    return projectUnitDirectionToTileChart(tileBounds, unitDirection, chartEastMeters, chartSouthMeters) &&
           chartEastMeters >= tileBounds.westMeters &&
           chartEastMeters < (tileBounds.westMeters + tileBounds.edgeMeters) &&
           chartSouthMeters >= tileBounds.northMeters &&
           chartSouthMeters < (tileBounds.northMeters + tileBounds.edgeMeters);
}

} // namespace derivean::engine::terrainArchetypes::detail
