// Cohesive region-hoisted impact crater gather & evaluator (1,035 lines): collects a strict conservative superset of
// overlapping explicit macro craters and per-band material-bound mesoscale craters once per surface chunk, clipmap
// tile, or collision tile using exact same-face 2D tile-box hoisting (under tectonic shear) or 3x3 cross-face tile
// unions with overflow fallback, and applies exact per-vertex material-space & 1-ring gating after 32-byte SoA
// bounding-sphere culling so every vertex achieves exact parity with evaluateImpactCraterCatalogAtDirection.
#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Populates regionSetOut with a strict conservative superset of all macro craters and mesoscale craters (across bands
// [0, hoistedEndBandIndex)) that can overlap any point within regionBoundingRadiusMeters of regionCenterUnit.
// Reuses vector capacity inside regionSetOut to avoid per-chunk heap allocations.
inline void prepareRegionalImpactCraterSet(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           const ImpactCraterCatalog& catalog,
                                           const ImpactCraterSpatialIndex& spatialIndex,
                                           const core::Vector3Double& regionCenterUnit,
                                           double regionBoundingRadiusMeters,
                                           std::span<const core::Vector3Double> boundaryDirections,
                                           std::uint32_t centerCellIndex, RegionalImpactCraterSet& regionSetOut,
                                           std::uint32_t endBandIndex = mesoscaleBandCount) {
    regionSetOut.macroBounds.clear();
    regionSetOut.macroCraters.clear();
    regionSetOut.mesoscaleBounds.clear();
    regionSetOut.mesoscaleCraters.clear();
    regionSetOut.hoistedEndBandIndex = 0U;
    regionSetOut.homogeneousCellIndex = std::numeric_limits<std::uint32_t>::max();
    regionSetOut.homogeneousOneRing = false;
    regionSetOut.valid = false;
    if (!spatialIndex.hasAnyActiveCraters || !(spatialIndex.planetRadiusMeters > 0.0) ||
        centerCellIndex >= surfaceGrid.totalCellCount) {
        return;
    }

    const double planetRadiusMeters = spatialIndex.planetRadiusMeters;
    const double inversePlanetRadiusMeters = 1.0 / planetRadiusMeters;
    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double safeRegionRadiusMeters = std::max(regionBoundingRadiusMeters, 0.0);
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;
    regionSetOut.planetRadiusMeters = planetRadiusMeters;
    regionSetOut.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;

    // Collect unique Voronoi cells covering the region center, enclosing Delaunay triangle, and all boundary corners,
    // and determine whether all sample points lie strictly inside one convex spherical Delaunay triangle / Voronoi
    // cell.
    std::array<std::uint32_t, 12U> uniqueRegionCells{};
    std::uint32_t uniqueCellCount = 0U;
    bool uniqueCellOverflow = false;
    const auto insertUniqueCell = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= surfaceGrid.totalCellCount) {
            return;
        }
        for (std::uint32_t existing = 0U; existing < uniqueCellCount; ++existing) {
            if (uniqueRegionCells[existing] == cellIndex) {
                return;
            }
        }
        if (uniqueCellCount < uniqueRegionCells.size()) {
            uniqueRegionCells[uniqueCellCount++] = cellIndex;
        } else {
            uniqueCellOverflow = true;
        }
    };
    std::array<std::uint32_t, 3U> centerTriangleVertices{};
    std::array<double, 3U> centerTriangleWeights{};
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t centerTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeCenterCell = centerCellIndex;
    const bool hasAuthoritativeDelaunay = !surfaceGrid.hierarchyNodes.empty() && !surfaceGrid.triangles.empty();
    if (hasAuthoritativeDelaunay) {
        const auto centerLocation = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, regionCenterUnit);
        centerTriangleIndex = centerLocation.triangleIndex;
        triangleHint = centerLocation.triangleIndex;
        authoritativeCenterCell = centerLocation.nearestCellIndex;
        centerTriangleVertices = centerLocation.vertexCellIndices;
        centerTriangleWeights = centerLocation.barycentricWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, regionCenterUnit, authoritativeCenterCell,
                                            centerTriangleVertices, centerTriangleWeights);
    }
    insertUniqueCell(authoritativeCenterCell);
    std::array<std::uint32_t, 3U> sortedCenterTriangle = centerTriangleVertices;
    std::sort(sortedCenterTriangle.begin(), sortedCenterTriangle.end());

    const auto isStrictlyInsideCenterCell = [&](const core::Vector3Double& queryDirection) noexcept -> bool {
        const double centerDot =
            core::computeDotProduct(queryDirection, surfaceGrid.cellDirections[authoritativeCenterCell]);
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[authoritativeCenterCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[authoritativeCenterCell][slot];
            if (neighbor < surfaceGrid.totalCellCount &&
                centerDot - core::computeDotProduct(queryDirection, surfaceGrid.cellDirections[neighbor]) <= 1.0e-9) {
                return false;
            }
        }
        return true;
    };

    const std::size_t samplePointCount = std::min<std::size_t>(boundaryDirections.size(), 8U);
    std::array<std::uint32_t, 8U> boundaryPointCells{};
    std::array<std::array<std::uint32_t, 3U>, 8U> boundaryPointVertices{};
    std::array<std::array<double, 3U>, 8U> boundaryPointWeights{};
    bool allPointsInSingleTriangle = (samplePointCount > 0U);
    bool allPointsStrictlyInCenterCell = (samplePointCount > 0U) &&
                                         surfaceGrid.cellPolygonVertexCounts.size() == surfaceGrid.totalCellCount &&
                                         surfaceGrid.cellNeighborIndices.size() == surfaceGrid.totalCellCount &&
                                         isStrictlyInsideCenterCell(regionCenterUnit);
    for (std::size_t pointIndex = 0U; pointIndex < samplePointCount; ++pointIndex) {
        std::uint32_t pointCell = authoritativeCenterCell;
        if (hasAuthoritativeDelaunay) {
            const auto pointLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                surfaceGrid, boundaryDirections[pointIndex], triangleHint);
            pointCell = pointLocation.nearestCellIndex;
            boundaryPointCells[pointIndex] = pointCell;
            boundaryPointVertices[pointIndex] = pointLocation.vertexCellIndices;
            boundaryPointWeights[pointIndex] = pointLocation.barycentricWeights;
            if (allPointsInSingleTriangle && pointLocation.triangleIndex != centerTriangleIndex) {
                allPointsInSingleTriangle = false;
            }
        } else {
            pointCell =
                locateNearestVoronoiCellFromHint(surfaceGrid, boundaryDirections[pointIndex], authoritativeCenterCell);
            boundaryPointCells[pointIndex] = pointCell;
            locateEnclosingDelaunayTriangleFast(surfaceGrid, boundaryDirections[pointIndex], pointCell,
                                                boundaryPointVertices[pointIndex], boundaryPointWeights[pointIndex]);
            if (allPointsInSingleTriangle) {
                std::array<std::uint32_t, 3U> sortedPointTriangle = boundaryPointVertices[pointIndex];
                std::sort(sortedPointTriangle.begin(), sortedPointTriangle.end());
                if (sortedPointTriangle != sortedCenterTriangle) {
                    allPointsInSingleTriangle = false;
                }
            }
        }
        if (allPointsStrictlyInCenterCell &&
            (pointCell != authoritativeCenterCell || !isStrictlyInsideCenterCell(boundaryDirections[pointIndex]))) {
            allPointsStrictlyInCenterCell = false;
        }
    }
    if (!allPointsStrictlyInCenterCell) {
        for (const std::uint32_t vertexCell : centerTriangleVertices) {
            insertUniqueCell(vertexCell);
        }
        for (std::size_t pointIndex = 0U; pointIndex < samplePointCount; ++pointIndex) {
            insertUniqueCell(boundaryPointCells[pointIndex]);
            for (const std::uint32_t vertexCell : boundaryPointVertices[pointIndex]) {
                insertUniqueCell(vertexCell);
            }
        }
    }
    if (uniqueCellOverflow) {
        return;
    }

    // Only hoist regions smaller than 25% of a Voronoi cell spacing so center+corner cells strictly cover all interior
    // Voronoi cells (larger horizon chunks fall back cleanly to per-vertex evaluation).
    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(surfaceGrid.totalCellCount));
    if (safeRegionRadiusMeters > 0.25 * characteristicCellSpacingMeters) {
        return;
    }

    const auto appendBound = [inversePlanetRadiusMeters](std::vector<RegionalCraterBoundingSphere>& boundsOut,
                                                         const PreparedObliqueCraterGeometry& geometry) {
        const double maximumArcRadians = geometry.outerBoundingRadiusMeters * inversePlanetRadiusMeters;
        boundsOut.push_back(RegionalCraterBoundingSphere{
            .centerDirectionX = geometry.centerDirection.coordinateX,
            .centerDirectionY = geometry.centerDirection.coordinateY,
            .centerDirectionZ = geometry.centerDirection.coordinateZ,
            .maximumChordSquared = maximumArcRadians * maximumArcRadians * 1.02,
        });
    };

    // 1. Gather unique explicit macro craters overlapping the region's bounding sphere.
    if (!catalog.macroCraters.empty() && surfaceGrid.totalCellCount < spatialIndex.macroCellOffsets.size()) {
        std::array<std::uint32_t, 64U> seenMacroIndices{};
        std::uint32_t seenMacroCount = 0U;
        std::vector<std::uint32_t> overflowSeenMacroIndices;
        for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount; ++cellSlot) {
            const std::uint32_t cellIndex = uniqueRegionCells[cellSlot];
            const std::uint32_t beginOffset = spatialIndex.macroCellOffsets[cellIndex];
            const std::uint32_t endOffset = spatialIndex.macroCellOffsets[cellIndex + 1U];
            for (std::uint32_t slot = beginOffset; slot < endOffset; ++slot) {
                const std::uint32_t craterIndex = spatialIndex.macroIndicesByCell[slot];
                if (craterIndex >= catalog.macroCraters.size()) {
                    continue;
                }
                bool alreadySeen = false;
                for (std::uint32_t seen = 0U; seen < seenMacroCount; ++seen) {
                    if (seenMacroIndices[seen] == craterIndex) {
                        alreadySeen = true;
                        break;
                    }
                }
                if (!alreadySeen) {
                    for (const std::uint32_t overflowIndex : overflowSeenMacroIndices) {
                        if (overflowIndex == craterIndex) {
                            alreadySeen = true;
                            break;
                        }
                    }
                }
                if (alreadySeen) {
                    continue;
                }
                if (seenMacroCount < seenMacroIndices.size()) {
                    seenMacroIndices[seenMacroCount++] = craterIndex;
                } else {
                    overflowSeenMacroIndices.push_back(craterIndex);
                }

                const auto& crater = catalog.macroCraters[craterIndex];
                const bool hasPrecomputedMacro = craterIndex < spatialIndex.preparedMacroCraters.size() &&
                                                 spatialIndex.preparedMacroCraters[craterIndex].rimRadiusMeters > 0.0;
                const double outerBoundingRadiusMeters =
                    hasPrecomputedMacro ? spatialIndex.preparedMacroCraters[craterIndex].outerBoundingRadiusMeters
                                        : computeCraterMaximumBoundingRadiusMeters(crater);
                if (!(outerBoundingRadiusMeters > 0.0)) {
                    continue;
                }
                const double deltaX = regionCenterUnit.coordinateX - static_cast<double>(crater.centerDirectionX);
                const double deltaY = regionCenterUnit.coordinateY - static_cast<double>(crater.centerDirectionY);
                const double deltaZ = regionCenterUnit.coordinateZ - static_cast<double>(crater.centerDirectionZ);
                const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                const double maximumArcRadians =
                    (outerBoundingRadiusMeters + safeRegionRadiusMeters) * inversePlanetRadiusMeters;
                if (chordSquared >= maximumArcRadians * maximumArcRadians * 1.04) {
                    continue;
                }
                const PreparedObliqueCraterGeometry geometry =
                    hasPrecomputedMacro ? spatialIndex.preparedMacroCraters[craterIndex]
                                        : prepareObliqueCraterGeometry(crater, gravityMetersPerSecondSquared);
                appendBound(regionSetOut.macroBounds, geometry);
                regionSetOut.macroCraters.push_back(PreparedRegionalCrater{
                    .record = crater,
                    .geometry = geometry,
                    .burialFillMeters = static_cast<double>(crater.burialFillMeters),
                });
            }
        }
    }

    // 2. Gather mesoscale craters for every band where either:
    //    (a) All sample points lie in one homogeneous Delaunay triangle and one interior cube-sphere face so the
    //        1-tile-padded 2D bounding tile box strictly covers every interior vertex's 2x2 stencil (even under
    //        strong tectonic shear!) within <= 36 tiles, OR
    //    (b) Region material span stays strictly inside 0.40 * conservativeTileWidthMeters so the multi-point 3x3
    //        cross-face tile union strictly covers every interior vertex across triangle edges and cube-face seams.
    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    double maximumRegionFluence = 0.0;
    for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount; ++cellSlot) {
        const std::uint32_t cellIndex = uniqueRegionCells[cellSlot];
        if (cellIndex < spatialIndex.cellMaximumOneRingFluence.size()) {
            maximumRegionFluence =
                std::max(maximumRegionFluence, static_cast<double>(spatialIndex.cellMaximumOneRingFluence[cellIndex]));
        }
    }
    regionSetOut.homogeneousOneRing = allPointsStrictlyInCenterCell;
    regionSetOut.homogeneousCellIndex =
        allPointsStrictlyInCenterCell ? authoritativeCenterCell : std::numeric_limits<std::uint32_t>::max();
    if (!(maximumRegionFluence > 0.0) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        regionSetOut.hoistedEndBandIndex = clampedEndBand;
        regionSetOut.valid = true;
        return;
    }

    // Collect every active surface generation across the 1-rings of all uniqueRegionCells together with a genuine
    // witness cell whose OWN surface generation equals candidateGeneration (so inverse Lagrangian walks on remelt
    // seams never start from an unrelated generation's drifted origin).
    std::array<std::uint32_t, 16U> activeGenerations{};
    std::array<std::uint32_t, 16U> generationWitnessCells{};
    std::uint32_t generationCount = 0U;
    bool generationOverflow = false;
    const auto recordCellAndGeneration = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= surfaceGrid.totalCellCount ||
            !(readCellMaximumActiveFluence(catalog, candidateCell) > 0.0)) {
            return;
        }
        const std::uint32_t candidateGeneration = readCellSurfaceGenerationId(catalog, candidateCell);
        for (std::uint32_t existing = 0U; existing < generationCount; ++existing) {
            if (activeGenerations[existing] == candidateGeneration) {
                return;
            }
        }
        if (generationCount < activeGenerations.size()) {
            activeGenerations[generationCount] = candidateGeneration;
            generationWitnessCells[generationCount] = candidateCell;
            ++generationCount;
        } else {
            generationOverflow = true;
        }
    };
    for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount; ++cellSlot) {
        const std::uint32_t regionCell = uniqueRegionCells[cellSlot];
        recordCellAndGeneration(regionCell);
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[regionCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            recordCellAndGeneration(surfaceGrid.cellNeighborIndices[regionCell][slot]);
        }
    }
    if (generationOverflow) {
        regionSetOut.hoistedEndBandIndex = 0U;
        regionSetOut.valid = true;
        return;
    }

    const auto cellOneRingContainsGeneration = [&](std::uint32_t queryCell,
                                                   std::uint32_t generationIdentifier) noexcept -> bool {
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
    };

    // Verify exact inverse-map seed equivalence across every covered nearest cell for each active generation so
    // hoisted inverse walks match evaluateImpactCraterCatalogAtDirection bit-for-bit even across disconnected
    // same-generation patches.
    bool inverseSeedEquivalenceHolds = true;
    for (std::uint32_t generationSlot = 0U; generationSlot < generationCount; ++generationSlot) {
        const std::uint32_t generationIdentifier = activeGenerations[generationSlot];
        if (allPointsStrictlyInCenterCell) {
            // Every interior point has nearestCellIndex == authoritativeCenterCell, so passing authoritativeCenterCell
            // seeds both mapMaterialDirectionToWorldDirection and trySynthesizePreparedMesoscaleCrater identically.
            generationWitnessCells[generationSlot] = authoritativeCenterCell;
            continue;
        }
        if (!spatialIndex.hasAnyMaterialOriginDrift) {
            generationWitnessCells[generationSlot] = authoritativeCenterCell;
            continue;
        }
        std::uint32_t sharedInverseSeed = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount; ++cellSlot) {
            const std::uint32_t regionCell = uniqueRegionCells[cellSlot];
            if (!cellOneRingContainsGeneration(regionCell, generationIdentifier)) {
                continue;
            }
            const std::uint32_t cellInverseSeed =
                resolveMaterialInverseSeedCell(surfaceGrid, catalog, generationIdentifier, regionCell);
            if (sharedInverseSeed == std::numeric_limits<std::uint32_t>::max()) {
                sharedInverseSeed = cellInverseSeed;
            } else if (sharedInverseSeed != cellInverseSeed) {
                inverseSeedEquivalenceHolds = false;
                break;
            }
        }
        if (!inverseSeedEquivalenceHolds || sharedInverseSeed == std::numeric_limits<std::uint32_t>::max()) {
            inverseSeedEquivalenceHolds = false;
            break;
        }
        generationWitnessCells[generationSlot] = sharedInverseSeed;
    }
    if (!inverseSeedEquivalenceHolds) {
        regionSetOut.hoistedEndBandIndex = 0U;
        regionSetOut.valid = true;
        return;
    }

    const double chordPaddingFactor = spatialIndex.hasAnyMaterialOriginDrift ? 1.18 : 1.02;
    constexpr std::uint32_t maximumHoistedTileBoxCount = 36U;
    constexpr std::uint32_t maximumHoistedFallbackTileCount = 64U;
    constexpr std::size_t maximumRegionActiveFluenceBinCount = 64U;
    constexpr double grazingUniformThreshold = 0.06698729810778068;

    struct GenerationMaterialEnvelope {
        std::array<core::Vector3Double, 9U> materialPoints{};
        std::array<CubeSphereFaceCoordinate, 9U> faceCoordinates{};
        std::size_t activePointCount = 0U;
        double materialRadiusMeters = 0.0;
        double minimumFaceU = 1.0;
        double maximumFaceU = -1.0;
        double minimumFaceV = 1.0;
        double maximumFaceV = -1.0;
        std::uint8_t commonFaceIndex = 0U;
        bool sameCubeFace = false;
        bool singleHomogeneousTriangle = false;
    };

    std::array<GenerationMaterialEnvelope, 16U> generationEnvelopes{};

    // Compute per-generation material envelopes strictly from region points whose 1-ring contains that generation,
    // and determine the tightest safe hoistedBandLimit across all active generations.
    std::uint32_t hoistedBandLimit = clampedEndBand;
    for (std::uint32_t generationSlot = 0U; generationSlot < generationCount; ++generationSlot) {
        const std::uint32_t generationIdentifier = activeGenerations[generationSlot];
        auto& envelope = generationEnvelopes[generationSlot];
        envelope.singleHomogeneousTriangle =
            allPointsInSingleTriangle &&
            readCellSurfaceGenerationId(catalog, centerTriangleVertices[0U]) == generationIdentifier &&
            readCellSurfaceGenerationId(catalog, centerTriangleVertices[1U]) == generationIdentifier &&
            readCellSurfaceGenerationId(catalog, centerTriangleVertices[2U]) == generationIdentifier;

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
                envelope.minimumFaceU = envelope.maximumFaceU = pointFace.coordinateU;
                envelope.minimumFaceV = envelope.maximumFaceV = pointFace.coordinateV;
            } else if (pointFace.faceIndex != envelope.commonFaceIndex) {
                envelope.sameCubeFace = false;
            } else {
                envelope.minimumFaceU = std::min(envelope.minimumFaceU, pointFace.coordinateU);
                envelope.maximumFaceU = std::max(envelope.maximumFaceU, pointFace.coordinateU);
                envelope.minimumFaceV = std::min(envelope.minimumFaceV, pointFace.coordinateV);
                envelope.maximumFaceV = std::max(envelope.maximumFaceV, pointFace.coordinateV);
            }
        };

        const bool centerHasGeneration = cellOneRingContainsGeneration(authoritativeCenterCell, generationIdentifier);
        if (centerHasGeneration) {
            appendEnvelopePoint(regionCenterUnit, authoritativeCenterCell, centerTriangleVertices,
                                centerTriangleWeights);
        }
        bool allPointsHaveGeneration = centerHasGeneration;
        for (std::size_t pointIndex = 0U; pointIndex < samplePointCount; ++pointIndex) {
            if (cellOneRingContainsGeneration(boundaryPointCells[pointIndex], generationIdentifier)) {
                appendEnvelopePoint(boundaryDirections[pointIndex], boundaryPointCells[pointIndex],
                                    boundaryPointVertices[pointIndex], boundaryPointWeights[pointIndex]);
            } else {
                allPointsHaveGeneration = false;
            }
        }
        if (envelope.activePointCount == 0U) {
            // Generation only appears via a non-corner triangle vertex outside sampled boundary points: fall back.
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
            bool canUseTileBox = false;
            if (envelope.singleHomogeneousTriangle && envelope.sameCubeFace && gridResolution >= 4U) {
                const double resolutionDouble = static_cast<double>(gridResolution);
                const std::uint32_t maximumTileIndex = gridResolution - 1U;
                const std::uint32_t minimumTileX =
                    std::min(static_cast<std::uint32_t>(std::clamp(
                                 0.5 * (envelope.minimumFaceU + 1.0) * resolutionDouble, 0.0, resolutionDouble)),
                             maximumTileIndex);
                const std::uint32_t maximumTileX =
                    std::min(static_cast<std::uint32_t>(std::clamp(
                                 0.5 * (envelope.maximumFaceU + 1.0) * resolutionDouble, 0.0, resolutionDouble)),
                             maximumTileIndex);
                const std::uint32_t minimumTileY =
                    std::min(static_cast<std::uint32_t>(std::clamp(
                                 0.5 * (envelope.minimumFaceV + 1.0) * resolutionDouble, 0.0, resolutionDouble)),
                             maximumTileIndex);
                const std::uint32_t maximumTileY =
                    std::min(static_cast<std::uint32_t>(std::clamp(
                                 0.5 * (envelope.maximumFaceV + 1.0) * resolutionDouble, 0.0, resolutionDouble)),
                             maximumTileIndex);
                if (minimumTileX >= 1U && maximumTileX + 1U < gridResolution && minimumTileY >= 1U &&
                    maximumTileY + 1U < gridResolution) {
                    const std::uint32_t boxWidth = (maximumTileX - minimumTileX) + 3U;
                    const std::uint32_t boxHeight = (maximumTileY - minimumTileY) + 3U;
                    if (boxWidth * boxHeight <= maximumHoistedTileBoxCount) {
                        canUseTileBox = true;
                    }
                }
            }
            if (!canUseTileBox) {
                hoistedBandLimit = bandIndex;
                break;
            }
        }
    }

    // Iterate bands OUTER and generations INNER so any capacity overflow cleanly rolls back only the current band
    // and falls back seamlessly to per-vertex evaluation for [bandIndex, clampedEndBand).
    for (std::uint32_t bandIndex = 0U; bandIndex < hoistedBandLimit; ++bandIndex) {
        const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
        if (gridResolution == 0U) {
            continue;
        }
        double maximumRegionBandFluence = 0.0;
        for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount; ++cellSlot) {
            const std::uint32_t cellIndex = uniqueRegionCells[cellSlot];
            if (cellIndex < spatialIndex.cellMaximumOneRingBandFluence.size()) {
                maximumRegionBandFluence =
                    std::max(maximumRegionBandFluence,
                             static_cast<double>(spatialIndex.cellMaximumOneRingBandFluence[cellIndex][bandIndex]));
            } else if (cellIndex < spatialIndex.cellMaximumOneRingFluence.size()) {
                maximumRegionBandFluence = std::max(
                    maximumRegionBandFluence, static_cast<double>(spatialIndex.cellMaximumOneRingFluence[cellIndex]));
            }
        }
        if (!(maximumRegionBandFluence > 0.0)) {
            continue;
        }
        const std::size_t bandStartCraterCount = regionSetOut.mesoscaleCraters.size();
        const double resolutionDouble = static_cast<double>(gridResolution);
        const MesoscaleBandTileMetrics metrics =
            computeMesoscaleBandTileMetrics(bandIndex, gridResolution, planetRadiusMeters, chordPaddingFactor);
        bool bandOverflowed = false;

        for (std::uint32_t generationSlot = 0U; generationSlot < generationCount; ++generationSlot) {
            const std::uint32_t generationIdentifier = activeGenerations[generationSlot];
            const std::uint32_t witnessCellIndex = generationWitnessCells[generationSlot];
            const auto& envelope = generationEnvelopes[generationSlot];
            const core::Vector3Double anchorMaterial = envelope.materialPoints[0U];
            const double materialRadiusMeters = envelope.materialRadiusMeters;
            const std::uint64_t generationSeed =
                catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(generationIdentifier) * 0xBF58476D1CE4E5B9ULL);

            std::array<std::uint64_t, maximumRegionActiveFluenceBinCount> activeFluenceBins{};
            std::uint32_t activeFluenceBinCount = 0U;
            for (std::uint32_t cellSlot = 0U; cellSlot < uniqueCellCount && !bandOverflowed; ++cellSlot) {
                std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount> cellBins{};
                const std::uint32_t cellBinCount = collectOneRingActiveFluenceBins(
                    surfaceGrid, catalog, uniqueRegionCells[cellSlot], generationIdentifier, metrics.saturationFluence,
                    cellBins, bandIndex);
                for (std::uint32_t binSlot = 0U; binSlot < cellBinCount; ++binSlot) {
                    bool present = false;
                    for (std::uint32_t existing = 0U; existing < activeFluenceBinCount; ++existing) {
                        if (activeFluenceBins[existing] == cellBins[binSlot]) {
                            present = true;
                            break;
                        }
                    }
                    if (!present) {
                        if (activeFluenceBinCount < activeFluenceBins.size()) {
                            activeFluenceBins[activeFluenceBinCount++] = cellBins[binSlot];
                        } else {
                            bandOverflowed = true;
                            break;
                        }
                    }
                }
            }
            if (bandOverflowed) {
                break;
            }
            if (activeFluenceBinCount == 0U) {
                continue;
            }

            std::array<CubeSphereTileKey, maximumHoistedFallbackTileCount> uniqueTiles{};
            std::uint32_t uniqueTileCount = 0U;
            const bool useSameFaceBox =
                envelope.singleHomogeneousTriangle && envelope.sameCubeFace && gridResolution >= 4U;
            double boxMinimumScaledU = 0.0;
            double boxMaximumScaledU = 0.0;
            double boxMinimumScaledV = 0.0;
            double boxMaximumScaledV = 0.0;
            bool hasSameFaceTileBox = false;
            if (useSameFaceBox) {
                boxMinimumScaledU =
                    std::clamp(0.5 * (envelope.minimumFaceU + 1.0) * resolutionDouble, 0.0, resolutionDouble);
                boxMaximumScaledU =
                    std::clamp(0.5 * (envelope.maximumFaceU + 1.0) * resolutionDouble, 0.0, resolutionDouble);
                boxMinimumScaledV =
                    std::clamp(0.5 * (envelope.minimumFaceV + 1.0) * resolutionDouble, 0.0, resolutionDouble);
                boxMaximumScaledV =
                    std::clamp(0.5 * (envelope.maximumFaceV + 1.0) * resolutionDouble, 0.0, resolutionDouble);
                const std::uint32_t maximumTileIndex = gridResolution - 1U;
                const std::uint32_t minimumTileX =
                    std::min(static_cast<std::uint32_t>(boxMinimumScaledU), maximumTileIndex);
                const std::uint32_t maximumTileX =
                    std::min(static_cast<std::uint32_t>(boxMaximumScaledU), maximumTileIndex);
                const std::uint32_t minimumTileY =
                    std::min(static_cast<std::uint32_t>(boxMinimumScaledV), maximumTileIndex);
                const std::uint32_t maximumTileY =
                    std::min(static_cast<std::uint32_t>(boxMaximumScaledV), maximumTileIndex);
                if (minimumTileX >= 1U && maximumTileX + 1U < gridResolution && minimumTileY >= 1U &&
                    maximumTileY + 1U < gridResolution &&
                    ((maximumTileX - minimumTileX) + 3U) * ((maximumTileY - minimumTileY) + 3U) <=
                        maximumHoistedTileBoxCount) {
                    hasSameFaceTileBox = true;
                    // Pad slightly by 0.02 tiles to strictly enclose floating-point rounding on gnomonic edges.
                    const double paddedMinimumU = boxMinimumScaledU - 0.02;
                    const double paddedMaximumU = boxMaximumScaledU + 0.02;
                    const double paddedMinimumV = boxMinimumScaledV - 0.02;
                    const double paddedMaximumV = boxMaximumScaledV + 0.02;
                    for (std::uint32_t tileY = minimumTileY - 1U; tileY <= maximumTileY + 1U; ++tileY) {
                        const double tileMinimumV = static_cast<double>(tileY);
                        double closestDeltaV = 0.0;
                        if (paddedMaximumV < tileMinimumV) {
                            closestDeltaV = tileMinimumV - paddedMaximumV;
                        } else if (paddedMinimumV > tileMinimumV + 1.0) {
                            closestDeltaV = paddedMinimumV - (tileMinimumV + 1.0);
                        }
                        for (std::uint32_t tileX = minimumTileX - 1U; tileX <= maximumTileX + 1U; ++tileX) {
                            const double tileMinimumU = static_cast<double>(tileX);
                            double closestDeltaU = 0.0;
                            if (paddedMaximumU < tileMinimumU) {
                                closestDeltaU = tileMinimumU - paddedMaximumU;
                            } else if (paddedMinimumU > tileMinimumU + 1.0) {
                                closestDeltaU = paddedMinimumU - (tileMinimumU + 1.0);
                            }
                            if (closestDeltaU * closestDeltaU + closestDeltaV * closestDeltaV <
                                metrics.bandMaximumTileSpanSquared) {
                                uniqueTiles[uniqueTileCount++] =
                                    CubeSphereTileKey{envelope.commonFaceIndex, tileX, tileY};
                            }
                        }
                    }
                    boxMinimumScaledU = paddedMinimumU;
                    boxMaximumScaledU = paddedMaximumU;
                    boxMinimumScaledV = paddedMinimumV;
                    boxMaximumScaledV = paddedMaximumV;
                }
            }
            if (!hasSameFaceTileBox) {
                std::array<CubeSphereTileKey, 9U> localNeighbors{};
                for (std::size_t pointSlot = 0U; pointSlot < envelope.activePointCount && !bandOverflowed;
                     ++pointSlot) {
                    const auto tileCoordinate =
                        quantizeCubeSphereFaceCoordinate(envelope.faceCoordinates[pointSlot], gridResolution);
                    const std::uint32_t neighborCount =
                        collectCubeSphereThreeByThreeTiles(tileCoordinate, gridResolution, localNeighbors);
                    for (std::uint32_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                        const auto& candidateTile = localNeighbors[neighborSlot];
                        bool present = false;
                        for (std::uint32_t existing = 0U; existing < uniqueTileCount; ++existing) {
                            if (uniqueTiles[existing] == candidateTile) {
                                present = true;
                                break;
                            }
                        }
                        if (!present) {
                            if (uniqueTileCount < uniqueTiles.size()) {
                                uniqueTiles[uniqueTileCount++] = candidateTile;
                            } else {
                                bandOverflowed = true;
                                break;
                            }
                        }
                    }
                }
            }
            if (bandOverflowed) {
                break;
            }

            const std::span<const std::uint64_t> activeBinSpan(activeFluenceBins.data(), activeFluenceBinCount);
            for (std::uint32_t tileCursor = 0U; tileCursor < uniqueTileCount; ++tileCursor) {
                const auto& tile = uniqueTiles[tileCursor];
                forEachActiveMesoscaleTileSlot(
                    tile, generationSeed, bandIndex, activeBinSpan, metrics.saturationFluence, maximumRegionBandFluence,
                    [&](std::uint64_t binIndex, double arrivalFluence, std::uint64_t hashFirst, std::uint64_t hashThird,
                        double craterScaledU, double craterScaledV) {
                        double boxDistanceSquared = 0.0;
                        if (hasSameFaceTileBox) {
                            double deltaBoxU = 0.0;
                            if (craterScaledU < boxMinimumScaledU) {
                                deltaBoxU = boxMinimumScaledU - craterScaledU;
                            } else if (craterScaledU > boxMaximumScaledU) {
                                deltaBoxU = craterScaledU - boxMaximumScaledU;
                            }
                            double deltaBoxV = 0.0;
                            if (craterScaledV < boxMinimumScaledV) {
                                deltaBoxV = boxMinimumScaledV - craterScaledV;
                            } else if (craterScaledV > boxMaximumScaledV) {
                                deltaBoxV = craterScaledV - boxMaximumScaledV;
                            }
                            boxDistanceSquared = deltaBoxU * deltaBoxU + deltaBoxV * deltaBoxV;
                            if (boxDistanceSquared >= metrics.bandMaximumTileSpanSquared) {
                                return;
                            }
                        }

                        const std::uint64_t hashFourth = advanceDeterministicImpactHash(hashThird);
                        const double uniformDiameter =
                            std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                        const double inverseDiameterSquared = metrics.inverseMinimumDiameterSquared +
                                                              uniformDiameter * metrics.inverseDiameterSquaredSpan;
                        const double uniformAngle = hashToUnitOpenClosedDouble(hashFourth);
                        const bool isGrazingAngle = uniformAngle < grazingUniformThreshold;
                        if (hasSameFaceTileBox && !isGrazingAngle &&
                            boxDistanceSquared * inverseDiameterSquared >=
                                metrics.circularTileRadiusCoefficientSquared) {
                            return;
                        }

                        const double diameterMeters =
                            std::clamp(1.0 / std::sqrt(inverseDiameterSquared), metrics.minimumDiameterMeters,
                                       metrics.maximumDiameterMeters);
                        const double impactAngleRadians = sampleShoemakerImpactAngleRadians(uniformAngle);
                        const double semiMajorFactor =
                            isGrazingAngle ? computeObliqueCraterSemiMajorFactor(impactAngleRadians) : 1.0;
                        const double maximumOuterRadiusMeters =
                            0.5 * diameterMeters * simpleEjectaOuterRadiusMultiple * semiMajorFactor;
                        const double maximumTileSpan =
                            maximumOuterRadiusMeters * metrics.inverseConservativeTileWidth * chordPaddingFactor;
                        const double maximumTileSpanSquared = maximumTileSpan * maximumTileSpan;
                        if (hasSameFaceTileBox && boxDistanceSquared >= maximumTileSpanSquared) {
                            return;
                        }

                        const double centerU = -1.0 + 2.0 * craterScaledU * metrics.inverseResolution;
                        const double centerV = -1.0 + 2.0 * craterScaledV * metrics.inverseResolution;
                        const core::Vector3Double craterMaterialCenter =
                            cubeSphereCoordinateToUnitDirection(tile.faceIndex, centerU, centerV);
                        const double deltaX = anchorMaterial.coordinateX - craterMaterialCenter.coordinateX;
                        const double deltaY = anchorMaterial.coordinateY - craterMaterialCenter.coordinateY;
                        const double deltaZ = anchorMaterial.coordinateZ - craterMaterialCenter.coordinateZ;
                        const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                        const double pointMaximumMaterialChord =
                            (maximumOuterRadiusMeters * inversePlanetRadiusMeters) * chordPaddingFactor;
                        const double regionMaximumMaterialChord =
                            ((maximumOuterRadiusMeters + materialRadiusMeters) * inversePlanetRadiusMeters) *
                            chordPaddingFactor;
                        if (chordSquared >= regionMaximumMaterialChord * regionMaximumMaterialChord) {
                            return;
                        }

                        const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                            surfaceGrid, catalog, craterMaterialCenter, generationIdentifier, witnessCellIndex,
                            spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins);
                        const double worldDeltaX = regionCenterUnit.coordinateX - craterWorldCenter.coordinateX;
                        const double worldDeltaY = regionCenterUnit.coordinateY - craterWorldCenter.coordinateY;
                        const double worldDeltaZ = regionCenterUnit.coordinateZ - craterWorldCenter.coordinateZ;
                        const double worldChordSquared =
                            worldDeltaX * worldDeltaX + worldDeltaY * worldDeltaY + worldDeltaZ * worldDeltaZ;
                        const double maximumWorldChord =
                            ((maximumOuterRadiusMeters + safeRegionRadiusMeters) * inversePlanetRadiusMeters) * 1.04;
                        if (worldChordSquared >= maximumWorldChord * maximumWorldChord) {
                            return;
                        }

                        ImpactCraterRecord synthesized{};
                        PreparedObliqueCraterGeometry preparedGeometry{};
                        double burialFillMeters = 0.0;
                        if (!trySynthesizePreparedMesoscaleCrater(
                                surfaceGrid, catalog, spatialIndex, craterMaterialCenter, craterWorldCenter,
                                generationIdentifier, witnessCellIndex, arrivalFluence, metrics.saturationFluence,
                                hashFourth, diameterMeters, impactAngleRadians, gravityMetersPerSecondSquared,
                                synthesized, preparedGeometry, burialFillMeters, bandIndex)) {
                            return;
                        }
                        appendBound(regionSetOut.mesoscaleBounds, preparedGeometry);
                        regionSetOut.mesoscaleCraters.push_back(PreparedRegionalCrater{
                            .record = synthesized,
                            .geometry = preparedGeometry,
                            .burialFillMeters = burialFillMeters,
                            .materialCenterDirection = craterMaterialCenter,
                            .maximumMaterialChordSquared = pointMaximumMaterialChord * pointMaximumMaterialChord,
                            .craterScaledU = craterScaledU,
                            .craterScaledV = craterScaledV,
                            .inverseDiameterSquared = inverseDiameterSquared,
                            .maximumTileSpanSquared = maximumTileSpanSquared,
                            .bandMaximumTileSpanSquared = metrics.bandMaximumTileSpanSquared,
                            .circularTileRadiusCoefficientSquared = metrics.circularTileRadiusCoefficientSquared,
                            .arrivalFluence = arrivalFluence,
                            .saturationFluence = metrics.saturationFluence,
                            .fluenceBinIndex = binIndex,
                            .surfaceGenerationIdentifier = generationIdentifier,
                            .bandIndex = bandIndex,
                            .gridResolution = gridResolution,
                            .tileX = tile.tileX,
                            .tileY = tile.tileY,
                            .tileFaceIndex = tile.faceIndex,
                            .isGrazingAngle = isGrazingAngle,
                        });
                    });
            }
        }

        if (bandOverflowed) {
            regionSetOut.mesoscaleCraters.resize(bandStartCraterCount);
            regionSetOut.mesoscaleBounds.resize(bandStartCraterCount);
            hoistedBandLimit = bandIndex;
            break;
        }
    }

    regionSetOut.hoistedEndBandIndex = hoistedBandLimit;
    regionSetOut.valid = true;
}

// Evaluates the hoisted RegionalImpactCraterSet at an interior unitDirection with exact mathematical parity to
// evaluateImpactCraterCatalogAtDirection, applying exact per-vertex material-space & 1-ring gating after compact
// world-space rejection and seamlessly evaluating any remaining fine bands per-vertex if needed.
[[nodiscard]] inline ImpactCraterSample evaluateRegionalImpactCraterSetAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCraterSet& regionSet,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, std::uint32_t endBandIndex = mesoscaleBandCount,
    bool includeGardenedRegolith = true, bool computeTangentSlopes = false, bool elevationOnly = false) noexcept {
    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    if (!regionSet.valid || clampedEndBand < regionSet.hoistedEndBandIndex) {
        return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                    clampedEndBand, includeGardenedRegolith, computeTangentSlopes,
                                                    elevationOnly, preLocatedVertices, preLocatedWeights);
    }

    ImpactCraterSample sample{};
    double weightedEjectaDepthNumerator = 0.0;
    std::array<InteriorCraterFloodConstraint, 8U> inlineFloodConstraints{};
    std::uint32_t inlineFloodCount = 0U;
    std::vector<InteriorCraterFloodConstraint> overflowFloodConstraints;
    double referenceFloodBurialMeters = 0.0;
    const double planetRadiusMeters = regionSet.planetRadiusMeters;
    const double gravityMetersPerSecondSquared = regionSet.gravityMetersPerSecondSquared;

    const auto passesCompactBound = [&unitDirection](const RegionalCraterBoundingSphere& bound) noexcept -> bool {
        const double deltaX = unitDirection.coordinateX - bound.centerDirectionX;
        const double deltaY = unitDirection.coordinateY - bound.centerDirectionY;
        const double deltaZ = unitDirection.coordinateZ - bound.centerDirectionZ;
        return (deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ) < bound.maximumChordSquared;
    };

    for (std::size_t macroIndex = 0U; macroIndex < regionSet.macroCraters.size(); ++macroIndex) {
        if (!passesCompactBound(regionSet.macroBounds[macroIndex])) {
            continue;
        }
        const auto& macroCrater = regionSet.macroCraters[macroIndex];
        InteriorCraterFloodConstraint floodConstraint{};
        accumulatePreparedCraterContribution(macroCrater.record, macroCrater.geometry, unitDirection,
                                             planetRadiusMeters, sample, weightedEjectaDepthNumerator,
                                             gravityMetersPerSecondSquared, &floodConstraint, computeTangentSlopes,
                                             elevationOnly);
        if (floodConstraint.interiorFloodWeight > 0.0) {
            if (inlineFloodCount < inlineFloodConstraints.size()) {
                inlineFloodConstraints[inlineFloodCount++] = floodConstraint;
            } else {
                overflowFloodConstraints.push_back(floodConstraint);
            }
            referenceFloodBurialMeters = std::max(referenceFloodBurialMeters, floodConstraint.craterBurialDepthMeters);
        }
    }

    // Lazily resolved per-vertex material-space coordinate cache (populated only when a mesoscale crater passes the
    // 32-byte world-space bounding sphere, matching evaluateImpactCraterCatalogAtDirection's exact selection
    // predicates).
    struct VertexGenerationMaterialProjection {
        std::uint32_t generationIdentifier = 0U;
        core::Vector3Double materialDirection{};
        CubeSphereFaceCoordinate faceCoordinate{};
        bool valid = false;
    };

    std::array<VertexGenerationMaterialProjection, 2U> cachedProjections{};
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;
    const double maximumLocalFluence =
        nearestCellIndex < spatialIndex.cellMaximumOneRingFluence.size()
            ? static_cast<double>(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex])
            : 0.0;

    const auto resolveVertexProjection =
        [&](std::uint32_t generationIdentifier) noexcept -> const VertexGenerationMaterialProjection& {
        if (cachedProjections[0U].valid && cachedProjections[0U].generationIdentifier == generationIdentifier) {
            return cachedProjections[0U];
        }
        if (cachedProjections[1U].valid && cachedProjections[1U].generationIdentifier == generationIdentifier) {
            return cachedProjections[1U];
        }
        auto& targetSlot = cachedProjections[0U].valid ? cachedProjections[1U] : cachedProjections[0U];
        targetSlot.generationIdentifier = generationIdentifier;
        targetSlot.materialDirection = evaluateWorldToMaterialDirectionForGeneration(
            surfaceGrid, catalog, unitDirection, nearestCellIndex, generationIdentifier,
            spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins, preLocatedVertices, preLocatedWeights);
        targetSlot.faceCoordinate = projectUnitDirectionToCubeSphereFace(targetSlot.materialDirection);
        targetSlot.valid = true;
        return targetSlot;
    };

    const auto passesExactMesoscaleSelection = [&](const PreparedRegionalCrater& candidate) noexcept -> bool {
        if (!regionSet.homogeneousOneRing || nearestCellIndex != regionSet.homogeneousCellIndex) {
            const double maximumBandLocalFluence =
                (nearestCellIndex < spatialIndex.cellMaximumOneRingBandFluence.size() &&
                 candidate.bandIndex < mesoscaleBandCount)
                    ? static_cast<double>(
                          spatialIndex.cellMaximumOneRingBandFluence[nearestCellIndex][candidate.bandIndex])
                    : maximumLocalFluence;
            if (!(maximumBandLocalFluence > 0.0) || candidate.arrivalFluence >= maximumBandLocalFluence) {
                return false;
            }
            if (!hasOneRingGenerationAndFluenceBin(surfaceGrid, catalog, nearestCellIndex,
                                                   candidate.surfaceGenerationIdentifier, candidate.saturationFluence,
                                                   candidate.fluenceBinIndex, candidate.bandIndex)) {
                return false;
            }
        }
        const auto& projection = resolveVertexProjection(candidate.surfaceGenerationIdentifier);
        const CubeSphereTileCoordinate tileCoordinate =
            quantizeCubeSphereFaceCoordinate(projection.faceCoordinate, candidate.gridResolution);
        const CubeSphereTileKey candidateTile{candidate.tileFaceIndex, candidate.tileX, candidate.tileY};
        if (!isTileInCubeSphereNeighborStencil(tileCoordinate, candidate.gridResolution, candidateTile)) {
            return false;
        }
        if (candidate.tileFaceIndex == tileCoordinate.faceIndex) {
            const double queryScaledU = static_cast<double>(tileCoordinate.tileX) + tileCoordinate.localFractionX;
            const double queryScaledV = static_cast<double>(tileCoordinate.tileY) + tileCoordinate.localFractionY;
            if (!passesSameFaceTileBoundingBox(queryScaledU, queryScaledV, candidate.tileX, candidate.tileY,
                                               candidate.bandMaximumTileSpanSquared)) {
                return false;
            }
            const double deltaTileU = candidate.craterScaledU - queryScaledU;
            const double deltaTileV = candidate.craterScaledV - queryScaledV;
            const double deltaTileSquared = deltaTileU * deltaTileU + deltaTileV * deltaTileV;
            if (deltaTileSquared >= candidate.bandMaximumTileSpanSquared ||
                deltaTileSquared >= candidate.maximumTileSpanSquared) {
                return false;
            }
            if (!candidate.isGrazingAngle &&
                deltaTileSquared * candidate.inverseDiameterSquared >= candidate.circularTileRadiusCoefficientSquared) {
                return false;
            }
        }
        const double materialDeltaX =
            projection.materialDirection.coordinateX - candidate.materialCenterDirection.coordinateX;
        const double materialDeltaY =
            projection.materialDirection.coordinateY - candidate.materialCenterDirection.coordinateY;
        const double materialDeltaZ =
            projection.materialDirection.coordinateZ - candidate.materialCenterDirection.coordinateZ;
        return materialDeltaX * materialDeltaX + materialDeltaY * materialDeltaY + materialDeltaZ * materialDeltaZ <
               candidate.maximumMaterialChordSquared;
    };

    if (inlineFloodCount == 0U) {
        for (std::size_t mesoscaleIndex = 0U; mesoscaleIndex < regionSet.mesoscaleCraters.size(); ++mesoscaleIndex) {
            if (!passesCompactBound(regionSet.mesoscaleBounds[mesoscaleIndex])) {
                continue;
            }
            const auto& mesoscaleCrater = regionSet.mesoscaleCraters[mesoscaleIndex];
            if (!passesExactMesoscaleSelection(mesoscaleCrater)) {
                continue;
            }
            accumulatePreparedCraterContribution(mesoscaleCrater.record, mesoscaleCrater.geometry, unitDirection,
                                                 planetRadiusMeters, sample, weightedEjectaDepthNumerator,
                                                 gravityMetersPerSecondSquared, nullptr, computeTangentSlopes,
                                                 elevationOnly);
        }
        if (regionSet.hoistedEndBandIndex < clampedEndBand) {
            accumulateMesoscaleImpactBandsAtDirection(
                surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, regionSet.hoistedEndBandIndex,
                clampedEndBand, sample, weightedEjectaDepthNumerator, 0.0, nullptr, nullptr, computeTangentSlopes,
                elevationOnly, preLocatedVertices, preLocatedWeights);
        }
        if (includeGardenedRegolith) {
            accumulateUnfloodedGardenedRegolith(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                preLocatedVertices, preLocatedWeights, elevationOnly, sample);
        }
    } else {
        ImpactCraterSample preFloodMesoscaleSample{};
        double preFloodWeightedEjectaDepthNumerator = 0.0;
        for (std::size_t mesoscaleIndex = 0U; mesoscaleIndex < regionSet.mesoscaleCraters.size(); ++mesoscaleIndex) {
            if (!passesCompactBound(regionSet.mesoscaleBounds[mesoscaleIndex])) {
                continue;
            }
            const auto& mesoscaleCrater = regionSet.mesoscaleCraters[mesoscaleIndex];
            if (!passesExactMesoscaleSelection(mesoscaleCrater)) {
                continue;
            }
            accumulateSplitCohortPreparedCrater(
                mesoscaleCrater.record, mesoscaleCrater.geometry, mesoscaleCrater.burialFillMeters,
                referenceFloodBurialMeters, unitDirection, planetRadiusMeters, gravityMetersPerSecondSquared, sample,
                weightedEjectaDepthNumerator, &preFloodMesoscaleSample, &preFloodWeightedEjectaDepthNumerator,
                computeTangentSlopes, elevationOnly);
        }
        if (regionSet.hoistedEndBandIndex < clampedEndBand) {
            accumulateMesoscaleImpactBandsAtDirection(
                surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, regionSet.hoistedEndBandIndex,
                clampedEndBand, sample, weightedEjectaDepthNumerator, referenceFloodBurialMeters,
                &preFloodMesoscaleSample, &preFloodWeightedEjectaDepthNumerator, computeTangentSlopes, elevationOnly,
                preLocatedVertices, preLocatedWeights);
        }
        finalizeFloodedCraterSample(
            surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, preLocatedVertices, preLocatedWeights,
            includeGardenedRegolith, inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
            referenceFloodBurialMeters, preFloodMesoscaleSample, preFloodWeightedEjectaDepthNumerator, sample,
            weightedEjectaDepthNumerator, elevationOnly);
    }

    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
}

} // namespace derivean::simulation::crustalImpacts
