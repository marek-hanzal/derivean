#pragma once

#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "analytical-contouring/schema/AnalyticalHalfSpacePlane.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Couples Band A analytical bedding/overhang/cavity plane crossings from authoritative 3D StratifiedMatterVolumeTile
// spans into Dual Contouring Hermite edges so stepped benches, overhang ceilings, and arch ribs retain crisp dihedral
// edges across coarse 16..256 m bricks while smooth single-span hillsides stay unmodified and smooth.
[[nodiscard]] inline bool tryResolveAnalyticalStratifiedEdgeCrossing(const VolumetricTerrainColumnGrid& columnGrid,
                                                                     const PreparedVolumetricColumn& baseColumn,
                                                                     glm::dvec3 startMeters, glm::dvec3 endMeters,
                                                                     double startDistanceMeters,
                                                                     glm::dvec3& crossingMetersInOut,
                                                                     glm::dvec3& unitNormalOut) noexcept {
    if (baseColumn.stratifiedContinuumTileCount != 1U || baseColumn.stratifiedContinuumTiles[0U] == nullptr ||
        baseColumn.clayCrackCarveDepthMeters > 0.0 || baseColumn.glacierCrevasseFraction > 0.0) {
        return false;
    }
    const auto* tile = baseColumn.stratifiedContinuumTiles[0U];
    if (!tile->active) {
        return false;
    }

    const glm::dvec3 edgeVector = endMeters - startMeters;
    const bool isVerticalEdge = std::abs(edgeVector.x) < 1.0e-9 && std::abs(edgeVector.z) < 1.0e-9;
    if (!isVerticalEdge) {
        return false;
    }

    glm::dvec2 localMeters{0.0, 0.0};
    double blendWeight = 0.0;
    if (!stratifiedContinuum::projectDirectionToStratifiedTileMeters(*tile, baseColumn.surfaceDirectionUnit,
                                                                     localMeters, blendWeight) ||
        blendWeight < 0.99) {
        return false;
    }

    const auto& volume = tile->volume;
    const auto cell = stratifiedContinuum::resolveStratifiedVolumeBilinearCell(volume, localMeters);
    const double minimumEdgeY = std::min(startMeters.y, endMeters.y);
    const double maximumEdgeY = std::max(startMeters.y, endMeters.y);
    const bool outwardUp =
        dualContouring::isSignedDistanceSolid(startDistanceMeters) ? (edgeVector.y > 0.0) : (edgeVector.y < 0.0);

    // Inspect the four bilinear columns for a matching sharp detached overhang ceiling or bench top crossing this
    // vertical edge; smooth continuous single-span slopes fall back to the standard smooth gradient evaluator.
    const auto matchSpanInterfaceInColumn = [&](std::uint32_t eastIndex, std::uint32_t northIndex,
                                                double& matchedElevationOut, bool& isDetachedInterfaceOut) noexcept {
        const auto spans = stratifiedContinuum::getColumnSpans(volume, eastIndex, northIndex);
        if (spans.size() <= 1U) {
            return false;
        }
        double bestDistance = std::numeric_limits<double>::infinity();
        bool found = false;
        for (std::size_t spanIndex = 0U; spanIndex < spans.size(); ++spanIndex) {
            const double candidateElevation =
                outwardUp ? spans[spanIndex].topElevationMeters : spans[spanIndex].bottomElevationMeters;
            if (outwardUp && spanIndex + 1U < spans.size() &&
                spans[spanIndex + 1U].bottomElevationMeters <=
                    candidateElevation + stratifiedContinuum::verticalContactToleranceMeters) {
                continue;
            }
            if (!outwardUp && spanIndex == 0U &&
                candidateElevation <=
                    volume.basalElevationMeters + stratifiedContinuum::verticalContactToleranceMeters) {
                continue;
            }
            if (!outwardUp && spanIndex > 0U &&
                candidateElevation <=
                    spans[spanIndex - 1U].topElevationMeters + stratifiedContinuum::verticalContactToleranceMeters) {
                continue;
            }
            const double distanceToEdge = std::abs(candidateElevation - crossingMetersInOut.y);
            if (candidateElevation >= minimumEdgeY - 1.0e-4 && candidateElevation <= maximumEdgeY + 1.0e-4 &&
                distanceToEdge < bestDistance) {
                bestDistance = distanceToEdge;
                matchedElevationOut = candidateElevation;
                isDetachedInterfaceOut = true;
                found = true;
            }
        }
        return found;
    };

    double elevationZeroZero = 0.0;
    double elevationOneZero = 0.0;
    double elevationZeroOne = 0.0;
    double elevationOneOne = 0.0;
    bool detachedZeroZero = false;
    bool detachedOneZero = false;
    bool detachedZeroOne = false;
    bool detachedOneOne = false;
    if (!matchSpanInterfaceInColumn(cell.eastZero, cell.northZero, elevationZeroZero, detachedZeroZero) ||
        !matchSpanInterfaceInColumn(cell.eastOne, cell.northZero, elevationOneZero, detachedOneZero) ||
        !matchSpanInterfaceInColumn(cell.eastZero, cell.northOne, elevationZeroOne, detachedZeroOne) ||
        !matchSpanInterfaceInColumn(cell.eastOne, cell.northOne, elevationOneOne, detachedOneOne)) {
        return false;
    }

    const double exactPlaneElevationMeters =
        cell.weightZeroZero * elevationZeroZero + cell.weightOneZero * elevationOneZero +
        cell.weightZeroOne * elevationZeroOne + cell.weightOneOne * elevationOneOne;
    const double fractionEast = cell.weightOneZero + cell.weightOneOne;
    const double fractionNorth = cell.weightZeroOne + cell.weightOneOne;
    const double inverseCellSpacing = 1.0 / std::max(volume.columnSpacingMeters, 1.0e-3);
    const double tileSlopeEast = ((1.0 - fractionNorth) * (elevationOneZero - elevationZeroZero) +
                                  fractionNorth * (elevationOneOne - elevationZeroOne)) *
                                 inverseCellSpacing;
    const double tileSlopeNorth = ((1.0 - fractionEast) * (elevationZeroOne - elevationZeroZero) +
                                   fractionEast * (elevationOneOne - elevationOneZero)) *
                                  inverseCellSpacing;

    const glm::dvec3 worldUpwardPlaneNormal = glm::normalize(
        tile->centerDirectionUnit - tileSlopeEast * tile->eastAxisUnit - tileSlopeNorth * tile->northAxisUnit);
    const glm::dvec3 chartUpwardPlaneNormal{
        glm::dot(worldUpwardPlaneNormal, columnGrid.chartEastUnit),
        glm::dot(worldUpwardPlaneNormal, baseColumn.surfaceDirectionUnit),
        glm::dot(worldUpwardPlaneNormal, columnGrid.chartSouthUnit),
    };
    const analyticalContouring::AnalyticalHalfSpacePlane analyticalBeddingPlane{
        .anchorPointMeters = {crossingMetersInOut.x, exactPlaneElevationMeters, crossingMetersInOut.z},
        .outwardUnitNormal = outwardUp ? chartUpwardPlaneNormal : -chartUpwardPlaneNormal,
    };
    const double signedStart =
        analyticalContouring::evaluateAnalyticalPlaneDistanceMeters(analyticalBeddingPlane, startMeters);
    const double signedEnd =
        analyticalContouring::evaluateAnalyticalPlaneDistanceMeters(analyticalBeddingPlane, endMeters);
    const double denominator = signedStart - signedEnd;
    if (std::isfinite(denominator) && std::abs(denominator) > 1.0e-12) {
        const double fraction = std::clamp(signedStart / denominator, 0.0, 1.0);
        crossingMetersInOut = startMeters + fraction * edgeVector;
    }
    unitNormalOut = glm::normalize(analyticalBeddingPlane.outwardUnitNormal);
    return std::isfinite(unitNormalOut.x) && std::isfinite(unitNormalOut.y) && std::isfinite(unitNormalOut.z);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
