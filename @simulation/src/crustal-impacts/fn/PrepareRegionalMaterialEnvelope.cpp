#include "crustal-impacts/fn/RegionalImpactCraterInternal.hpp"

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

[[nodiscard]] bool cellOneRingContainsGeneration(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                 const ImpactCraterCatalog& catalog, std::uint32_t queryCell,
                                                 std::uint32_t generationIdentifier) noexcept {
    if (queryCell >= surfaceGrid.totalCellCount) {
        return false;
    }
    if (readCellMaximumActiveFluence(catalog, queryCell) > 0.0 &&
        readCellSurfaceGenerationId(catalog, queryCell) == generationIdentifier) {
        return true;
    }
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[queryCell], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[queryCell][slot];
        if (neighbor < surfaceGrid.totalCellCount && readCellMaximumActiveFluence(catalog, neighbor) > 0.0 &&
            readCellSurfaceGenerationId(catalog, neighbor) == generationIdentifier) {
            return true;
        }
    }
    return false;
}

} // namespace

RegionalActiveGenerationTable buildRegionalActiveGenerationEnvelopes(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCellCoverage& coverage,
    const core::Vector3Double& regionCenterUnit, std::span<const core::Vector3Double> boundaryDirections,
    double safeRegionRadiusMeters, double planetRadiusMeters, double chordPaddingFactor,
    std::uint32_t clampedEndBand) noexcept {
    RegionalActiveGenerationTable table{};
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;

    // Collect every active surface generation across the 1-rings of all uniqueRegionCells together with a genuine
    // witness cell whose OWN surface generation equals candidateGeneration (so inverse Lagrangian walks on remelt
    // seams never start from an unrelated generation's drifted origin).
    bool generationOverflow = false;
    const auto recordCellAndGeneration = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= surfaceGrid.totalCellCount ||
            !(readCellMaximumActiveFluence(catalog, candidateCell) > 0.0)) {
            return;
        }
        const std::uint32_t candidateGeneration = readCellSurfaceGenerationId(catalog, candidateCell);
        for (std::uint32_t existing = 0U; existing < table.generationCount; ++existing) {
            if (table.activeGenerations[existing] == candidateGeneration) {
                return;
            }
        }
        if (table.generationCount < table.activeGenerations.size()) {
            table.activeGenerations[table.generationCount] = candidateGeneration;
            table.generationWitnessCells[table.generationCount] = candidateCell;
            ++table.generationCount;
        } else {
            generationOverflow = true;
        }
    };
    for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
        const std::uint32_t regionCell = coverage.uniqueRegionCells[cellSlot];
        recordCellAndGeneration(regionCell);
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[regionCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            recordCellAndGeneration(surfaceGrid.cellNeighborIndices[regionCell][slot]);
        }
    }
    if (generationOverflow) {
        return table;
    }

    // Verify exact inverse-map seed equivalence across every covered nearest cell for each active generation so
    // hoisted inverse walks match evaluateImpactCraterCatalogAtDirection bit-for-bit even across disconnected
    // same-generation patches.
    for (std::uint32_t generationSlot = 0U; generationSlot < table.generationCount; ++generationSlot) {
        const std::uint32_t generationIdentifier = table.activeGenerations[generationSlot];
        if (coverage.allPointsStrictlyInCenterCell || !spatialIndex.hasAnyMaterialOriginDrift) {
            table.generationWitnessCells[generationSlot] = coverage.authoritativeCenterCell;
            continue;
        }
        std::uint32_t sharedInverseSeed = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
            const std::uint32_t regionCell = coverage.uniqueRegionCells[cellSlot];
            if (!cellOneRingContainsGeneration(surfaceGrid, catalog, regionCell, generationIdentifier)) {
                continue;
            }
            const std::uint32_t cellInverseSeed =
                resolveMaterialInverseSeedCell(surfaceGrid, catalog, generationIdentifier, regionCell);
            if (sharedInverseSeed == std::numeric_limits<std::uint32_t>::max()) {
                sharedInverseSeed = cellInverseSeed;
            } else if (sharedInverseSeed != cellInverseSeed) {
                return table;
            }
        }
        if (sharedInverseSeed == std::numeric_limits<std::uint32_t>::max()) {
            return table;
        }
        table.generationWitnessCells[generationSlot] = sharedInverseSeed;
    }

    // Compute per-generation material envelopes strictly from region points whose 1-ring contains that generation,
    // and determine the tightest safe hoistedBandLimit across all active generations.
    std::uint32_t hoistedBandLimit = clampedEndBand;
    for (std::uint32_t generationSlot = 0U; generationSlot < table.generationCount; ++generationSlot) {
        const std::uint32_t generationIdentifier = table.activeGenerations[generationSlot];
        auto& envelope = table.generationEnvelopes[generationSlot];
        envelope.singleHomogeneousTriangle =
            coverage.allPointsInSingleTriangle &&
            readCellSurfaceGenerationId(catalog, coverage.centerTriangleVertices[0U]) == generationIdentifier &&
            readCellSurfaceGenerationId(catalog, coverage.centerTriangleVertices[1U]) == generationIdentifier &&
            readCellSurfaceGenerationId(catalog, coverage.centerTriangleVertices[2U]) == generationIdentifier;

        const auto appendEnvelopePoint = [&](const core::Vector3Double& worldPoint, std::uint32_t pointCell,
                                             const std::array<std::uint32_t, 3U>& pointVertices,
                                             const std::array<double, 3U>& pointWeights) noexcept {
            const core::Vector3Double pointMaterial = evaluateWorldToMaterialDirectionForGeneration(
                surfaceGrid, catalog, worldPoint, pointCell, generationIdentifier,
                spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins, &pointVertices, &pointWeights);
            const CubeSphereFaceCoordinate pointFace = projectUnitDirectionToCubeSphereFace(pointMaterial);
            const std::size_t writeSlot = envelope.activePointCount++;
            envelope.materialPoints[writeSlot] = pointMaterial;
            envelope.faceCoordinates[writeSlot] = pointFace;
            if (writeSlot == 0U) {
                envelope.commonFaceIndex = pointFace.faceIndex;
                envelope.sameCubeFace = true;
                envelope.minimumFaceCoordinateU = envelope.maximumFaceCoordinateU = pointFace.coordinateU;
                envelope.minimumFaceCoordinateV = envelope.maximumFaceCoordinateV = pointFace.coordinateV;
            } else if (pointFace.faceIndex != envelope.commonFaceIndex) {
                envelope.sameCubeFace = false;
            } else {
                envelope.minimumFaceCoordinateU = std::min(envelope.minimumFaceCoordinateU, pointFace.coordinateU);
                envelope.maximumFaceCoordinateU = std::max(envelope.maximumFaceCoordinateU, pointFace.coordinateU);
                envelope.minimumFaceCoordinateV = std::min(envelope.minimumFaceCoordinateV, pointFace.coordinateV);
                envelope.maximumFaceCoordinateV = std::max(envelope.maximumFaceCoordinateV, pointFace.coordinateV);
            }
        };

        const bool centerHasGeneration =
            cellOneRingContainsGeneration(surfaceGrid, catalog, coverage.authoritativeCenterCell, generationIdentifier);
        if (centerHasGeneration) {
            appendEnvelopePoint(regionCenterUnit, coverage.authoritativeCenterCell, coverage.centerTriangleVertices,
                                coverage.centerTriangleWeights);
        }
        bool allPointsHaveGeneration = centerHasGeneration;
        for (std::size_t pointIndex = 0U; pointIndex < coverage.samplePointCount; ++pointIndex) {
            if (cellOneRingContainsGeneration(surfaceGrid, catalog, coverage.boundaryPointCells[pointIndex],
                                              generationIdentifier)) {
                appendEnvelopePoint(boundaryDirections[pointIndex], coverage.boundaryPointCells[pointIndex],
                                    coverage.boundaryPointVertices[pointIndex],
                                    coverage.boundaryPointWeights[pointIndex]);
            } else {
                allPointsHaveGeneration = false;
            }
        }
        if (envelope.activePointCount == 0U) {
            hoistedBandLimit = 0U;
            break;
        }
        if (!allPointsHaveGeneration) {
            envelope.singleHomogeneousTriangle = false;
        }

        const core::Vector3Double anchorMaterial = envelope.materialPoints[0U];
        const double baselinePaddingMeters =
            (allPointsHaveGeneration ? 1.0 : 2.0) * safeRegionRadiusMeters * chordPaddingFactor;
        double maximumMaterialSpanMeters = baselinePaddingMeters;
        for (std::size_t pointSlot = 1U; pointSlot < envelope.activePointCount; ++pointSlot) {
            const core::Vector3Double& pointMaterial = envelope.materialPoints[pointSlot];
            const double deltaX = pointMaterial.coordinateX - anchorMaterial.coordinateX;
            const double deltaY = pointMaterial.coordinateY - anchorMaterial.coordinateY;
            const double deltaZ = pointMaterial.coordinateZ - anchorMaterial.coordinateZ;
            const double separationMeters =
                std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ) * planetRadiusMeters;
            const double inflatedSpanMeters = envelope.singleHomogeneousTriangle
                                                  ? (separationMeters + 0.25 * safeRegionRadiusMeters)
                                                  : (separationMeters * 1.15 + baselinePaddingMeters);
            maximumMaterialSpanMeters = std::max(maximumMaterialSpanMeters, inflatedSpanMeters);
        }
        envelope.materialRadiusMeters = maximumMaterialSpanMeters;

        for (std::uint32_t bandIndex = 0U; bandIndex < hoistedBandLimit; ++bandIndex) {
            const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
            if (gridResolution == 0U) {
                continue;
            }
            const double conservativeTileWidthMeters = 0.92 * planetRadiusMeters / static_cast<double>(gridResolution);
            if (allPointsHaveGeneration && maximumMaterialSpanMeters <= 0.35 * conservativeTileWidthMeters) {
                continue;
            }
            RegionalFaceTileBox tileBox{};
            if (!tryComputeRegionalFaceTileBox(envelope, gridResolution, tileBox)) {
                hoistedBandLimit = bandIndex;
                break;
            }
        }
    }

    table.hoistedBandLimit = hoistedBandLimit;
    table.valid = true;
    return table;
}

} // namespace derivean::simulation::crustalImpacts::detail
