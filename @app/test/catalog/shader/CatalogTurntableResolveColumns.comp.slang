// Cohesive Pass 3b (Dedicated Zero-Spill Prismatic Column Cluster Sharp Surface Resolve, 422 lines): captures a single
// 7-cell staggered-hexagonal local star at the 192^3 hit point, snaps via zero-hash local-star Newton steps (re-capturing
// only on the ~10% of grazing pixels that cross a cell boundary), and evaluates 3-tap forward normals with zero hashes.

#include "planet-surface/SurfaceMatterClassTable.slang"
#include "CatalogTurntableColumnarCache.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
#endif

struct ColumnarStarCaptureResult {
    CachedColumnarLocalStar star;
    CatalogLandformMacroSample macroSample;
    float slopeGradient;
    float combinedSignedDistanceMeters;
    float jointCreviceProximity;
    float exposedColumnMask;
    float blockAlbedoModulation;
    float blockMineralTintBias;
};

ColumnarStarCaptureResult captureColumnarLocalStarAtPoint(
    CatalogTurntableFrameUniforms frameUniforms, CatalogSpecimenGeologicalUniforms geologicalUniforms,
    ColumnarCoolingFanWarpCache fanWarpCache, float3 fanOriginMeters, float3 capturePointMeters) {
    ColumnarStarCaptureResult capture = (ColumnarStarCaptureResult)0;
    capture.macroSample = evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, capturePointMeters.xz);
    const GpuColumnContextCell localContext = buildLocalLandformColumnContext(
        geologicalUniforms.columnContext, capture.macroSample, catalogSpecimenPrismaticColumnCluster);
    capture.slopeGradient = max(localContext.elevationAndWater.w, 0.0);
    const float baseSignedDistance = (capturePointMeters.y - capture.macroSample.solidBedElevationMeters) *
                                     rsqrt(1.0 + capture.slopeGradient * capture.slopeGradient);
    const float cellRadiusMeters = clamp(geologicalUniforms.recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cellSpacingMeters = cellRadiusMeters * 1.94;
    const float stepSpacingMeters = clamp(geologicalUniforms.recipe.pass4ColumnarCooling.w, 0.65, 2.8);
    const float3 offsetFromFanOrigin = capturePointMeters - fanOriginMeters;
    const float2 fanDisplacementHorizontal =
        fanWarpCache.centerDisplacementXZ +
        float2(dot(fanWarpCache.displacementGradientEast, offsetFromFanOrigin),
               dot(fanWarpCache.displacementGradientSouth, offsetFromFanOrigin));
    const float2 columnAxisTiltHorizontal = clamp(
        -float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y),
        float2(-0.55, -0.55), float2(0.55, 0.55));
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltHorizontal, columnAxisTiltHorizontal));
    const float2 coolingCoordinate = computeWorldLockedCoolingPlaneUnits(
        geologicalUniforms.grid, capturePointMeters.xz + fanDisplacementHorizontal, cellSpacingMeters);
    const uint planetSeed =
        uint(geologicalUniforms.grid.anchorWorldWholeMetersAndSeedLow.w) ^
        asuint(geologicalUniforms.grid.anchorWorldFractionAndSeedHigh.w);

    // 7-cell staggered-hexagonal star search: caches all 6 base neighbors so ~85% of pixels skip Loop 2 re-hashing.
    const int baseRow = int(floor(coolingCoordinate.y / 0.8660254));
    const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
    const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
    const int2 baseCell = int2(baseColumn, baseRow);
    const int baseDiagonalShift = (baseRow & 1) != 0 ? 0 : -1;
    const int2 baseHexagonalOffsets[6] = {
        int2(1, 0), int2(baseDiagonalShift + 1, 1), int2(baseDiagonalShift, 1),
        int2(-1, 0), int2(baseDiagonalShift, -1), int2(baseDiagonalShift + 1, -1),
    };
    const float2 baseCenterUnits = computeHexagonalSeedCenterUnits(baseCell, planetSeed);
    int2 winningCell = baseCell;
    float2 winningCenterUnits = baseCenterUnits;
    float2 baseDeltaUnits = baseCenterUnits - coolingCoordinate;
    float winningDistanceSquared = dot(baseDeltaUnits, baseDeltaUnits);
    float2 cachedBaseNeighborCenters[6];
    [unroll]
    for (uint starIndex = 0u; starIndex < 6u; ++starIndex) {
        const int2 candidateCell = baseCell + baseHexagonalOffsets[starIndex];
        const float2 centerUnits = computeHexagonalSeedCenterUnits(candidateCell, planetSeed);
        cachedBaseNeighborCenters[starIndex] = centerUnits;
        const float2 deltaUnits = centerUnits - coolingCoordinate;
        const float distanceSquared = dot(deltaUnits, deltaUnits);
        if (distanceSquared < winningDistanceSquared) {
            winningDistanceSquared = distanceSquared;
            winningCell = candidateCell;
            winningCenterUnits = centerUnits;
        }
    }
    const bool winningIsBaseCell = all(winningCell == baseCell);

    const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.028, 0.011, 0.018);
    const float columnEdgeBevelMeters = clamp(geologicalUniforms.recipe.pass4And5Talus.y * 0.35, 0.006, 0.015);
    const float verticalEdgeBevelMeters = min(columnEdgeBevelMeters * 0.75, 0.010);
    const float jointRecessDepthMeters = clamp(jointHalfWidthMeters * 3.8, 0.048, 0.072);

    const int diagonalColumnShift = (winningCell.y & 1) != 0 ? 0 : -1;
    const int2 hexagonalNeighborOffsets[6] = {
        int2(1, 0), int2(diagonalColumnShift + 1, 1), int2(diagonalColumnShift, 1),
        int2(-1, 0), int2(diagonalColumnShift, -1), int2(diagonalColumnShift + 1, -1),
    };
    int2 neighborCells[6];
    float2 neighborCentersUnits[6];
    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        neighborCells[neighborIndex] = winningCell + hexagonalNeighborOffsets[neighborIndex];
        neighborCentersUnits[neighborIndex] =
            winningIsBaseCell ? cachedBaseNeighborCenters[neighborIndex]
                              : computeHexagonalSeedCenterUnits(neighborCells[neighborIndex], planetSeed);
    }

    const float winningTierHash =
        hashPrismaticCellUnitFloat(int3(winningCell.x, 37, winningCell.y), planetSeed ^ 0x53544550u);
    const float winningTierOffsetMeters = (floor(winningTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
    float winningAxialDepthMeters = 0.0;
    const float2 winningDeltaMeters = (winningCenterUnits - coolingCoordinate) * cellSpacingMeters;
    const float winningCapMeters = evaluateCachedPerpendicularCrownMeters(
        winningTierOffsetMeters, winningDeltaMeters, capturePointMeters, capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, columnAxisTiltHorizontal, cosineTilt, winningAxialDepthMeters);

    float closestEdge = 1.0e6;
    float secondEdge = 1.0e6;
    float minimumNeighborPrism = 1.0e6;
    float unshrunkenInside = -1.0e6;
    float minimumUnshrunkenNeighbor = 1.0e6;

    CachedColumnarNeighborPlanes wallZero = (CachedColumnarNeighborPlanes)0;
    CachedColumnarNeighborPlanes wallOne = (CachedColumnarNeighborPlanes)0;
    CachedColumnarNeighborPlanes prismBest = (CachedColumnarNeighborPlanes)0;
    uint wallZeroIndex = 6u;
    uint wallOneIndex = 6u;
    uint prismBestIndex = 6u;
    int2 closestNeighborCell = winningCell;
    float2 closestNeighborDeltaMeters = float2(0.0, 0.0);
    float closestNeighborWall = 1.0e6;
    float closestNeighborCap = 1.0e6;
    float closestNeighborAxialDepth = 0.0;

    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        const float2 neighborCenterUnits = neighborCentersUnits[neighborIndex];
        const float2 edgeAxisUnits = neighborCenterUnits - winningCenterUnits;
        const float2 edgeNormalUnit = edgeAxisUnits / max(length(edgeAxisUnits), 1.0e-5);
        const uint previousIndex = (neighborIndex + 5u) % 6u;
        const uint nextIndex = (neighborIndex + 1u) % 6u;
        const float2 previousAxis = neighborCentersUnits[previousIndex] - neighborCenterUnits;
        const float2 previousNormal = previousAxis / max(length(previousAxis), 1.0e-5);
        const float2 nextAxis = neighborCentersUnits[nextIndex] - neighborCenterUnits;
        const float2 nextNormal = nextAxis / max(length(nextAxis), 1.0e-5);
        const float neighborTierHash = hashPrismaticCellUnitFloat(
            int3(neighborCells[neighborIndex].x, 37, neighborCells[neighborIndex].y), planetSeed ^ 0x53544550u);

        CachedColumnarNeighborPlanes candidatePlane;
        candidatePlane.active = true;
        candidatePlane.neighborCenterUnits = neighborCenterUnits;
        candidatePlane.neighborTierOffsetMeters =
            (floor(neighborTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
        candidatePlane.sharedMidpointUnits = 0.5 * (winningCenterUnits + neighborCenterUnits);
        candidatePlane.sharedNormalUnit = edgeNormalUnit;
        candidatePlane.sharedWallScaleMeters =
            evaluateColumnarBisectorScaleMeters(edgeNormalUnit, cellSpacingMeters, fanWarpCache);
        candidatePlane.previousFlankMidpointUnits = 0.5 * (neighborCenterUnits + neighborCentersUnits[previousIndex]);
        candidatePlane.previousFlankNormalUnit = previousNormal;
        candidatePlane.previousFlankScaleMeters =
            evaluateColumnarBisectorScaleMeters(previousNormal, cellSpacingMeters, fanWarpCache);
        candidatePlane.nextFlankMidpointUnits = 0.5 * (neighborCenterUnits + neighborCentersUnits[nextIndex]);
        candidatePlane.nextFlankNormalUnit = nextNormal;
        candidatePlane.nextFlankScaleMeters =
            evaluateColumnarBisectorScaleMeters(nextNormal, cellSpacingMeters, fanWarpCache);

        float bisectorDistance = 1.0e6;
        float unshrunkenFlank = 1.0e6;
        float neighborWall = 1.0e6;
        float neighborCap = 1.0e6;
        float neighborAxialDepth = 0.0;
        const float neighborPrism = evaluateCachedNeighborPlanesPrismMeters(
            candidatePlane, coolingCoordinate, cellSpacingMeters, jointHalfWidthMeters, columnEdgeBevelMeters,
            verticalEdgeBevelMeters, capturePointMeters, capture.macroSample.solidBedElevationMeters,
            capture.macroSample.terrainGradientHorizontal, columnAxisTiltHorizontal, cosineTilt, bisectorDistance,
            unshrunkenFlank, neighborWall, neighborCap, neighborAxialDepth);

        if (bisectorDistance < closestEdge) {
            secondEdge = closestEdge;
            wallOne = wallZero;
            wallOneIndex = wallZeroIndex;
            closestEdge = bisectorDistance;
            wallZero = candidatePlane;
            wallZeroIndex = neighborIndex;
        } else if (bisectorDistance < secondEdge) {
            secondEdge = bisectorDistance;
            wallOne = candidatePlane;
            wallOneIndex = neighborIndex;
        }
        if (neighborPrism < minimumNeighborPrism) {
            minimumNeighborPrism = neighborPrism;
            prismBest = candidatePlane;
            prismBestIndex = neighborIndex;
            closestNeighborCell = neighborCells[neighborIndex];
            closestNeighborDeltaMeters = (neighborCenterUnits - coolingCoordinate) * cellSpacingMeters;
            closestNeighborWall = neighborWall;
            closestNeighborCap = neighborCap;
            closestNeighborAxialDepth = neighborAxialDepth;
        }
        if (winningCapMeters <= 0.0) {
            unshrunkenInside = max(unshrunkenInside, -length(float2(max(bisectorDistance, 0.0), max(-neighborCap, 0.0))));
        } else {
            minimumUnshrunkenNeighbor =
                min(minimumUnshrunkenNeighbor, max(max(bisectorDistance, unshrunkenFlank), neighborCap));
        }
    }

    const float winningWall = evaluateChamferedPrismIntersectionMeters(
        jointHalfWidthMeters - closestEdge, jointHalfWidthMeters - secondEdge, verticalEdgeBevelMeters);
    float winningPrism = evaluateChamferedPrismIntersectionMeters(winningWall, winningCapMeters, columnEdgeBevelMeters);

    int winningDrumIndex = 0;
    const CachedColumnarTransverseCrack winningCrack = captureCachedTransverseCrack(
        winningCell, winningDeltaMeters, winningAxialDepthMeters, stepSpacingMeters, capture.slopeGradient, planetSeed,
        winningDrumIndex);
    float winningCrossMask = 0.0;
    winningPrism += evaluateCachedTransverseCrackOffsetMeters(
        winningCrack, winningDeltaMeters, winningAxialDepthMeters, winningWall, winningCapMeters, winningCrossMask);

    int neighborDrumIndex = 0;
    CachedColumnarTransverseCrack neighborCrack = (CachedColumnarTransverseCrack)0;
    float neighborCrossMask = 0.0;
    if (minimumNeighborPrism < winningPrism + 0.12) {
        neighborCrack = captureCachedTransverseCrack(
            closestNeighborCell, closestNeighborDeltaMeters, closestNeighborAxialDepth, stepSpacingMeters,
            capture.slopeGradient, planetSeed, neighborDrumIndex);
        minimumNeighborPrism += evaluateCachedTransverseCrackOffsetMeters(
            neighborCrack, closestNeighborDeltaMeters, closestNeighborAxialDepth, closestNeighborWall,
            closestNeighborCap, neighborCrossMask);
    }

    float shrunkenColonnade = winningPrism;
    int2 visualCell = winningCell;
    int visualDrumIndex = winningDrumIndex;
    float visualCapMinusWall = winningCapMeters - winningWall;
    float visualCrossMask = winningCrossMask;
    if (minimumNeighborPrism < winningPrism) {
        shrunkenColonnade = minimumNeighborPrism;
        visualCell = closestNeighborCell;
        visualDrumIndex = neighborDrumIndex;
        visualCapMinusWall = closestNeighborCap - closestNeighborWall;
        visualCrossMask = neighborCrossMask;
    }
    const float unshrunkenColonnade =
        winningCapMeters <= 0.0 ? max(winningCapMeters, unshrunkenInside)
                                : min(winningCapMeters, minimumUnshrunkenNeighbor);
    const float jointCore = unshrunkenColonnade + jointRecessDepthMeters;
    const float colonnade = min(shrunkenColonnade, jointCore);
    const float jointFloorMask = smoothstep(0.012, -0.004, jointCore - shrunkenColonnade);

    const float sculptedCenter = finalizeColumnarCoolingOpticsAndDistanceWithDetail(
        colonnade, baseSignedDistance, 1.0, jointHalfWidthMeters, closestEdge, visualCell, visualDrumIndex,
        visualCapMinusWall, visualCrossMask, jointFloorMask, planetSeed, capture.jointCreviceProximity,
        capture.exposedColumnMask, capture.blockAlbedoModulation, capture.blockMineralTintBias);
    const float centerCutout = evaluateRoundedBoxSignedDistanceMeters(
        capturePointMeters - frameUniforms.specimenCenterOffsetAndBaseElevation.xyz,
        frameUniforms.specimenHalfExtentsAndDetailScale.xyz, 0.05);
    capture.combinedSignedDistanceMeters = polynomialSmoothMax(sculptedCenter, centerCutout, 0.025);

    capture.star.cellSpacingMeters = cellSpacingMeters;
    capture.star.inverseCellSpacingMeters = 1.0 / max(cellSpacingMeters, 0.20);
    capture.star.jointHalfWidthMeters = jointHalfWidthMeters;
    capture.star.columnEdgeBevelMeters = columnEdgeBevelMeters;
    capture.star.verticalEdgeBevelMeters = verticalEdgeBevelMeters;
    capture.star.jointRecessDepthMeters = jointRecessDepthMeters;
    capture.star.centerCoolingCoordinate = coolingCoordinate;
    capture.star.winningCenterUnits = winningCenterUnits;
    capture.star.winningTierOffsetMeters = winningTierOffsetMeters;
    capture.star.columnAxisTiltHorizontal = columnAxisTiltHorizontal;
    capture.star.cosineTilt = cosineTilt;
    capture.star.neighborZero = wallZero;
    capture.star.neighborOne = wallOne;
    capture.star.neighborOne.active = wallOne.active && (secondEdge - closestEdge) < 0.35;
    capture.star.neighborTwo = prismBest;
    capture.star.neighborTwo.active = prismBest.active && (prismBestIndex != wallZeroIndex) &&
                                      (!capture.star.neighborOne.active || prismBestIndex != wallOneIndex);
    capture.star.winningCrack = winningCrack;
    capture.star.closestNeighborCrack = neighborCrack;
    capture.star.closestNeighborSlotIndex =
        prismBestIndex == wallZeroIndex
            ? 0u
            : ((capture.star.neighborOne.active && prismBestIndex == wallOneIndex) ? 1u : 2u);
    return capture;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidth = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    const uint viewportHeight = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    if (threadIdentifier.x >= viewportWidth || threadIdentifier.y >= viewportHeight) {
        return;
    }
    const uint pixelLinearIndex = threadIdentifier.y * viewportWidth + threadIdentifier.x;
    CatalogTurntableGeometrySample sample = geometrySamples[pixelLinearIndex];
    const float4 packedFactors = unpackUnorm8x4Words(asuint(sample.geometricNormalAndLightingFactors.w));
    if (packedFactors.z < 0.25 || packedFactors.z > 0.75) {
        return;
    }

    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight);

    const float coarseDistanceMeters = sample.hitPointAndEyeDistanceMeters.w;
    const float3 coarseHitPointMeters = rayOrigin + rayDirectionUnit * coarseDistanceMeters;
    const float3 coarseNormalRaw = sample.geometricNormalAndLightingFactors.xyz;
    const float3 coarseNormalUnit =
        length(coarseNormalRaw) > 1.0e-5 ? normalize(coarseNormalRaw) : float3(0.0, 1.0, 0.0);

    const ColumnarCoolingFanWarpCache fanWarpCache =
        evaluateColumnarCoolingFanWarpCache(geologicalUniforms.grid, coarseHitPointMeters, geologicalUniforms.recipe);

    // Single local-star capture at the 192^3 hit point + zero-hash local-star Newton snap; re-capture only if the snap
    // stepped more than 0.075 m (crossed a Voronoi boundary or grazed a trilinear corner halo).
    float captureDistanceMeters = coarseDistanceMeters;
    float3 capturePointMeters = coarseHitPointMeters;
    ColumnarStarCaptureResult capture = captureColumnarLocalStarAtPoint(
        frameUniforms, geologicalUniforms, fanWarpCache, coarseHitPointMeters, capturePointMeters);

    float snapOffsetDistanceMeters = 0.0;
    float polishedDistanceValue = capture.combinedSignedDistanceMeters;
    [loop]
    for (uint snapIndex = 0u; snapIndex < 2u; ++snapIndex) {
        if (abs(polishedDistanceValue) <= 0.0025) {
            break;
        }
        snapOffsetDistanceMeters += clamp(polishedDistanceValue * 0.85, -0.24, 0.24);
        polishedDistanceValue = evaluatePrismaticColumnTapFromLocalStar(
            frameUniforms, fanWarpCache, capture.star, capturePointMeters,
            rayDirectionUnit * snapOffsetDistanceMeters, capture.macroSample.solidBedElevationMeters,
            capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    }

    if (abs(snapOffsetDistanceMeters) > 0.075 || abs(polishedDistanceValue) > 0.020) {
        captureDistanceMeters += clamp(snapOffsetDistanceMeters, -0.55, 0.55);
        capturePointMeters = rayOrigin + rayDirectionUnit * captureDistanceMeters;
        capture = captureColumnarLocalStarAtPoint(
            frameUniforms, geologicalUniforms, fanWarpCache, coarseHitPointMeters, capturePointMeters);
        snapOffsetDistanceMeters = 0.0;
        polishedDistanceValue = capture.combinedSignedDistanceMeters;
        if (abs(polishedDistanceValue) > 0.0025 && abs(polishedDistanceValue) < 0.18) {
            snapOffsetDistanceMeters = clamp(polishedDistanceValue * 0.85, -0.18, 0.18);
            polishedDistanceValue = evaluatePrismaticColumnTapFromLocalStar(
                frameUniforms, fanWarpCache, capture.star, capturePointMeters,
                rayDirectionUnit * snapOffsetDistanceMeters, capture.macroSample.solidBedElevationMeters,
                capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
        }
    }

    const float resolvedDistanceMeters = captureDistanceMeters + snapOffsetDistanceMeters;
    const float3 polishOffsetMeters = rayDirectionUnit * snapOffsetDistanceMeters;
    const float3 hitPointMeters = capturePointMeters + polishOffsetMeters;

    const float pixelConeRadiusMeters =
        max(resolvedDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0012);
    const float epsilonMeters = clamp(resolvedDistanceMeters * 0.00075, 0.0025, 0.011);
    const float3 axisSign = float3(rayDirectionUnit.x <= 0.0 ? 1.0 : -1.0, rayDirectionUnit.y <= 0.0 ? 1.0 : -1.0,
                                   rayDirectionUnit.z <= 0.0 ? 1.0 : -1.0);
    const float distanceX = evaluatePrismaticColumnTapFromLocalStar(
        frameUniforms, fanWarpCache, capture.star, capturePointMeters,
        polishOffsetMeters + float3(axisSign.x * epsilonMeters, 0.0, 0.0), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float distanceY = evaluatePrismaticColumnTapFromLocalStar(
        frameUniforms, fanWarpCache, capture.star, capturePointMeters,
        polishOffsetMeters + float3(0.0, axisSign.y * epsilonMeters, 0.0), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float distanceZ = evaluatePrismaticColumnTapFromLocalStar(
        frameUniforms, fanWarpCache, capture.star, capturePointMeters,
        polishOffsetMeters + float3(0.0, 0.0, axisSign.z * epsilonMeters), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float3 rawGradient = (float3(distanceX, distanceY, distanceZ) - float3(polishedDistanceValue)) * axisSign;
    float3 normalUnit = coarseNormalUnit;
    const float gradientLength = length(rawGradient);
    if (gradientLength > 1.0e-5) {
        const float3 analyticalNormalUnit = rawGradient / gradientLength;
        if (dot(analyticalNormalUnit, -rayDirectionUnit) > -0.10) {
            normalUnit = analyticalNormalUnit;
        }
    }
    const float normalDotView = dot(normalUnit, -rayDirectionUnit);
    if (normalDotView < 0.04) {
        normalUnit = normalize(normalUnit - rayDirectionUnit * (0.04 - normalDotView));
    }

    const uint matterClass = (geologicalUniforms.columnContext.packedMetadata >> 20u) & 0xFu;
    const float wetness = saturate(frameUniforms.sunIrradianceOverPiAndWetness.w);
    const float3 baseLinearAlbedo = geologicalUniforms.columnContext.fallbackOptics.xyz;
    const float baseRoughness = geologicalUniforms.columnContext.fallbackOptics.w;
    const float creviceShade = lerp(1.0, 0.80, saturate(capture.jointCreviceProximity * 0.82));
    const float3 mineralTintRgb = lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93),
                                       saturate(0.5 + 0.5 * capture.blockMineralTintBias));
    const float3 resolvedAlbedo = clamp(
        baseLinearAlbedo * creviceShade * mineralTintRgb * clamp(capture.blockAlbedoModulation, 0.72, 1.48),
        float3(0.008), float3(0.95));
    const float resolvedRoughness =
        clamp(lerp(baseRoughness + 0.04, baseRoughness - 0.07, saturate(capture.exposedColumnMask)), 0.16, 0.96);
    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(normalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters = clamp(safeConeRadius / max(length(normalUnit.xz), 0.18), 1.0e-3, 64.0);
    const float bakedOcclusion = clamp(1.0 - 0.22 * capture.jointCreviceProximity, 0.74, 1.0);
    const uint packedMatterClasses = (matterClass & 0xFu) | ((matterClass & 0xFu) << 4u);

    ResolvedSurfaceSample surfaceSample;
    surfaceSample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(normalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(resolvedAlbedo, bakedOcclusion),
        packUnorm8x4Words(float4(resolvedRoughness, wetness, 0.42, 0.0)),
        packResolvedSampleTemperatureAndChannel(288.15, capture.jointCreviceProximity, false,
                                                visibilityChannelSparseSignedDistanceField));
    surfaceSample.word1 = uint4(packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
                                packHalf2Words(float2(0.0, 0.0)), packedMatterClasses,
                                packSignedVectorAndUnorm8(float3(0.0, 1.0, 0.0), 1.25, 0.0));

    const float refinedAmbientOcclusion = saturate(packedFactors.y * lerp(1.0, 0.70, capture.jointCreviceProximity));
    sample.surfaceSample = surfaceSample;
    sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, resolvedDistanceMeters);
    sample.geometricNormalAndLightingFactors = float4(
        normalUnit, asfloat(packUnorm8x4Words(float4(packedFactors.x, refinedAmbientOcclusion, packedFactors.z, 0.0))));
    geometrySamples[pixelLinearIndex] = sample;
}
