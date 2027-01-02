// Production Band A GPU compute builder for procedural 5-7-sided prismatic cooling column meshlets:
// scans world-locked staggered hexagonal cells around the observer in two concentric distance bands (near omnidirectional
// first so close columns & shadow casters can never starve, then frustum-culled mid/far out to Band A edge), queries
// ColumnContextClipmap + stackRecipes, and emits watertight sharp triangular prisms + indirect draw count.
#include "chart-projection/PlanetChartGeometry.slang"
#include "prismatic-meshlets/PrismaticColumnMeshletGeometry.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
RWStructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices : register(u0, space1);
RWStructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances : register(u1, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u2, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<PrismaticColumnBuildUniforms> buildUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<PrismaticColumnBuildUniforms> buildUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
RWStructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
RWStructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances;
RWStructuredBuffer<uint> indirectDrawCommandWords;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint gridColumns = uint(max(buildUniforms.cellGridOriginAndDimensions.z, 0));
    const uint gridRows = uint(max(buildUniforms.cellGridOriginAndDimensions.w, 0));
    if (threadIdentifier.x >= gridColumns || threadIdentifier.y >= gridRows) {
        return;
    }

    const int2 cellCoordinate =
        buildUniforms.cellGridOriginAndDimensions.xy + int2(int(threadIdentifier.x), int(threadIdentifier.y));
    const uint planetSeed = buildUniforms.capacityAndPassFlags.z;
    const float referenceSpacingMeters = max(buildUniforms.referenceSpacingAndInnerRadiusMeters.x, 0.40);
    const float2 observerHorizontalMeters = buildUniforms.observerChartAndMaximumRadiusMeters.xz;
    const WorldLockedCoolingPlaneFrame referenceFrame =
        buildWorldLockedCoolingPlaneFrame(gridUniforms, referenceSpacingMeters);
    const float2 observerCoolingUnits =
        projectChartXZToCoolingPlaneUnits(referenceFrame, gridUniforms, observerHorizontalMeters);
    const float2 centerCoolingUnits =
        computeHexagonalSeedCenterUnitsWorld(cellCoordinate, referenceFrame.anchorCellOrigin, planetSeed);
    float2 unwarpedChartXZ = observerHorizontalMeters +
                             mapCoolingPlaneDeltaToChartXZ(referenceFrame, centerCoolingUnits - observerCoolingUnits);
    unwarpedChartXZ += mapCoolingPlaneDeltaToChartXZ(
        referenceFrame,
        centerCoolingUnits - projectChartXZToCoolingPlaneUnits(referenceFrame, gridUniforms, unwarpedChartXZ));

    const float horizontalDistanceToObserver = length(unwarpedChartXZ - observerHorizontalMeters);
    const float maximumRadiusMeters = buildUniforms.observerChartAndMaximumRadiusMeters.w;
    const float innerRadiusMeters = buildUniforms.referenceSpacingAndInnerRadiusMeters.y;
    const uint passMode = buildUniforms.capacityAndPassFlags.y;
    if (horizontalDistanceToObserver > maximumRadiusMeters) {
        return;
    }
    if (passMode == 0u && horizontalDistanceToObserver > innerRadiusMeters) {
        return;
    }
    if (passMode == 1u && horizontalDistanceToObserver <= innerRadiusMeters) {
        return;
    }

    // Coarse sample at unwarped horizontal center to test columnar recipe presence and refine cooling-fan warp.
    GpuColumnContextCell columnContext =
        sampleColumnContextCell(gridUniforms, columnContextClipmap, unwarpedChartXZ);
    const uint initialRecipeIndex = columnContext.packedMetadata & 0x3FFu;
    GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, initialRecipeIndex);
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    if (columnarWeight <= 0.15) {
        return;
    }

    const float cellRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cellSpacingMeters = cellRadiusMeters * 1.94;
    const float stepSpacingMeters = clamp(recipe.pass4ColumnarCooling.w, 0.65, 2.80);

    // Recompute exact cooling-plane coordinate at the recipe's exact cellSpacingMeters (matches referenceSpacingMeters
    // on uniform outcrops and adapts cleanly when local edifice thickness varies).
    const WorldLockedCoolingPlaneFrame localFrame = buildWorldLockedCoolingPlaneFrame(gridUniforms, cellSpacingMeters);
    const int2 worldCellCoordinate = cellCoordinate + localFrame.anchorCellOrigin;
    const float2 exactCenterCoolingUnits =
        computeHexagonalSeedCenterUnitsWorld(cellCoordinate, localFrame.anchorCellOrigin, planetSeed);
    const float2 localObserverCoolingUnits =
        projectChartXZToCoolingPlaneUnits(localFrame, gridUniforms, observerHorizontalMeters);
    float2 exactUnwarpedChartXZ =
        observerHorizontalMeters +
        mapCoolingPlaneDeltaToChartXZ(localFrame, exactCenterCoolingUnits - localObserverCoolingUnits);
    exactUnwarpedChartXZ += mapCoolingPlaneDeltaToChartXZ(
        localFrame,
        exactCenterCoolingUnits - projectChartXZToCoolingPlaneUnits(localFrame, gridUniforms, exactUnwarpedChartXZ));

    const float rawTierOffsetMeters =
        computePrismaticColumnTierOffsetMeters(worldCellCoordinate, stepSpacingMeters, planetSeed);

    // Four-step fixed-point inversion of the smooth 64 m 3D cooling-fan warp evaluated at the exact crown elevation so
    // tall and short neighboring columns stay locked strictly parallel along every 2-4 cm cooling joint bisector and
    // align to < 1 mm with EvaluateCollisionBubbleSdf.comp.slang (0.0000 m Jolt walking parity).
    float2 columnCrownChartXZ = exactUnwarpedChartXZ;
    float estimatedCrownElevation = columnContext.elevationAndWater.x + rawTierOffsetMeters;
    ColumnarCoolingFanWarpCache fanWarpCache = makeEmptyColumnarCoolingFanWarpCache();
    [unroll]
    for (uint invertStep = 0u; invertStep < 4u; ++invertStep) {
        fanWarpCache = evaluateColumnarCoolingFanWarpCache(
            gridUniforms, float3(columnCrownChartXZ.x, estimatedCrownElevation, columnCrownChartXZ.y), recipe);
        columnCrownChartXZ = exactUnwarpedChartXZ - fanWarpCache.centerDisplacementXZ;
        estimatedCrownElevation =
            sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, columnCrownChartXZ).x + rawTierOffsetMeters;
    }

    // Re-sample exact column context & gradient at the final warped crown horizontal coordinate.
    columnContext = sampleColumnContextCell(gridUniforms, columnContextClipmap, columnCrownChartXZ);
    recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, columnContext.packedMetadata & 0x3FFu);
    const float finalColumnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float dryActiveWeight =
        saturate(columnContext.gatesAndExposure.z) * (1.0 - saturate(columnContext.macroCoupling.x));
    const float standingColumnSlopeMask = smoothstep(0.06, 0.24, slopeGradient);
    const float outerFadeStart = buildUniforms.referenceSpacingAndInnerRadiusMeters.z;
    const float outerFadeEnd = buildUniforms.referenceSpacingAndInnerRadiusMeters.w;
    const float finalHorizontalDistance = length(columnCrownChartXZ - observerHorizontalMeters);
    const float bandAEnvelope = 1.0 - smoothstep(outerFadeStart, outerFadeEnd, finalHorizontalDistance);
    const float activeColumnarWeight = finalColumnarWeight * dryActiveWeight * standingColumnSlopeMask * bandAEnvelope;
    if (activeColumnarWeight <= 0.04) {
        return;
    }

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float2 terrainGradientXZ = sampleColumnElevationGradientXZ(
        gridUniforms, columnContextClipmap, columnCrownChartXZ, solidBedElevationMeters);
    const float crownElevationMeters = solidBedElevationMeters + rawTierOffsetMeters * activeColumnarWeight;
    fanWarpCache = evaluateColumnarCoolingFanWarpCache(
        gridUniforms, float3(columnCrownChartXZ.x, crownElevationMeters, columnCrownChartXZ.y), recipe);

    // Frustum-cull outer band columns in eye-relative projected space (keep inner omnidirectional band for shadows).
    if (passMode != 0u) {
        float3 unusedOutward;
        const float3 eyeRelativeCrown =
            projectPlanetChartPointToAnchorMeters(buildUniforms.eyeMetersAndRadius.w, columnCrownChartXZ,
                                                  crownElevationMeters, unusedOutward) -
            buildUniforms.eyeMetersAndRadius.xyz;
        if (!testPrismaticColumnSphereAgainstFrustum(buildUniforms, eyeRelativeCrown, max(cellSpacingMeters * 3.5, 4.5))) {
            return;
        }
    }

    uint columnSlot = 0u;
    InterlockedAdd(indirectDrawCommandWords[5], 1u, columnSlot);
    const uint maximumCapacity = buildUniforms.capacityAndPassFlags.x;
    if (columnSlot >= maximumCapacity) {
        return;
    }
    InterlockedMax(indirectDrawCommandWords[1], columnSlot + 1u);

    PrismaticColumnGeometryInputs geometryInputs = initializePrismaticColumnGeometryInputs(
        worldCellCoordinate, planetSeed, cellRadiusMeters, stepSpacingMeters, recipe.pass4And5Talus.y,
        exactCenterCoolingUnits, columnCrownChartXZ, crownElevationMeters, solidBedElevationMeters, fanWarpCache,
        solidBedElevationMeters - 4.2, activeColumnarWeight, unpackColumnFallbackMatterClass(columnContext.packedMetadata),
        columnContext.fallbackOptics.xyz, columnContext.fallbackOptics.w, localFrame.inverseJacobianRowEast,
        localFrame.inverseJacobianRowSouth);

    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 12u; ++neighborIndex) {
        const int2 neighborCell =
            cellCoordinate + computeStaggeredHexagonalVoronoiNeighborOffset(cellCoordinate, neighborIndex);
        const int2 neighborWorldCell = neighborCell + localFrame.anchorCellOrigin;
        const float2 neighborCenterUnits =
            computeHexagonalSeedCenterUnitsWorld(neighborCell, localFrame.anchorCellOrigin, planetSeed);
        geometryInputs.neighborCenterCoolingUnits[neighborIndex] = neighborCenterUnits;
        const float2 deltaChartMeters =
            mapLocalCoolingUnitsToChartOffsetMeters(geometryInputs, neighborCenterUnits - exactCenterCoolingUnits);
        const float neighborBedMeters =
            solidBedElevationMeters + clamp(dot(deltaChartMeters, terrainGradientXZ), -4.0, 4.0);
        const float neighborTierOffset =
            computePrismaticColumnTierOffsetMeters(neighborWorldCell, stepSpacingMeters, planetSeed);
        geometryInputs.neighborCrownElevationsMeters[neighborIndex] =
            neighborBedMeters + neighborTierOffset * activeColumnarWeight;
    }

    PrismaticColumnInstanceRecord instanceRecord;
    emitPrismaticColumnMeshlet(geometryInputs, fanWarpCache, columnSlot * prismaticColumnTotalVertexCount,
                               prismaticVertices, instanceRecord);
    prismaticInstances[columnSlot] = instanceRecord;
}
