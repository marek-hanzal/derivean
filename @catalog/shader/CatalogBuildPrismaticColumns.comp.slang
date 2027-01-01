// One-time GPU compute builder for @catalog's Prismatic Column Cluster (Panská skála): delegates directly to the
// EXACT SAME shared @render/shader/prismatic-meshlets/PrismaticColumnMeshletGeometry.slang generator used by
// production Band A, emitting complete intact 5-7-sided cooling columns across the organic cluster silhouette.
#include "prismatic-meshlets/PrismaticColumnMeshletGeometry.slang"
#include "CatalogPrismaticColumnsShared.slang"
#include "CatalogTurntableGeologicalSchema.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices : register(u0, space1);
RWStructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances : register(u1, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u2, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms : register(b2, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms;
RWStructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
RWStructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances;
RWStructuredBuffer<uint> indirectDrawCommandWords;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint gridColumns = uint(max(prismaticUniforms.cellGridOriginAndDimensions.z, 0));
    const uint gridRows = uint(max(prismaticUniforms.cellGridOriginAndDimensions.w, 0));
    if (threadIdentifier.x >= gridColumns || threadIdentifier.y >= gridRows) {
        return;
    }

    const int2 cellCoordinate =
        prismaticUniforms.cellGridOriginAndDimensions.xy + int2(int(threadIdentifier.x), int(threadIdentifier.y));
    const SparseSdfGridUniforms grid = geologicalUniforms.grid;
    const GpuGeologicalStackRecipe recipe = geologicalUniforms.recipe;
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);

    const float cellRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cellSpacingMeters = cellRadiusMeters * 1.94;
    const float stepSpacingMeters = clamp(recipe.pass4ColumnarCooling.w, 0.65, 2.80);

    const float2 originCoolingUnits = computeWorldLockedCoolingPlaneUnits(grid, float2(0.0, 0.0), cellSpacingMeters);
    const float2 centerCoolingUnits = computeHexagonalSeedCenterUnits(cellCoordinate, planetSeed);
    const float2 unwarpedChartXZ = (centerCoolingUnits - originCoolingUnits) * cellSpacingMeters;

    const float tierOffsetMeters = computePrismaticColumnTierOffsetMeters(cellCoordinate, stepSpacingMeters, planetSeed);

    // Four-step fixed-point inversion of the smooth 3D cooling-fan warp evaluated at the exact crown elevation so
    // tall and short neighboring columns stay locked strictly parallel along every 2-4 cm cooling joint bisector.
    float2 columnCrownChartXZ = unwarpedChartXZ;
    CatalogLandformMacroSample macroSample =
        evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, columnCrownChartXZ);
    float crownElevationMeters = clamp(macroSample.solidBedElevationMeters + tierOffsetMeters, 0.55, 17.2);
    ColumnarCoolingFanWarpCache fanWarpCache = makeEmptyColumnarCoolingFanWarpCache();
    [unroll]
    for (uint invertStep = 0u; invertStep < 4u; ++invertStep) {
        fanWarpCache = evaluateColumnarCoolingFanWarpCache(
            grid, float3(columnCrownChartXZ.x, crownElevationMeters, columnCrownChartXZ.y), recipe);
        columnCrownChartXZ = unwarpedChartXZ - fanWarpCache.centerDisplacementXZ;
        macroSample = evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, columnCrownChartXZ);
        crownElevationMeters = clamp(macroSample.solidBedElevationMeters + tierOffsetMeters, 0.55, 17.2);
    }
    fanWarpCache = evaluateColumnarCoolingFanWarpCache(
        grid, float3(columnCrownChartXZ.x, crownElevationMeters, columnCrownChartXZ.y), recipe);

    const float3 specimenHalfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    if (!isCatalogPrismaticColumnInsideCluster(columnCrownChartXZ, specimenHalfExtents)) {
        return;
    }

    uint columnSlot = 0u;
    InterlockedAdd(indirectDrawCommandWords[5], 1u, columnSlot);
    const uint maximumCapacity = prismaticUniforms.capacityAndReserved.x;
    if (columnSlot >= maximumCapacity) {
        return;
    }
    InterlockedMax(indirectDrawCommandWords[1], columnSlot + 1u);

    PrismaticColumnGeometryInputs geometryInputs = initializePrismaticColumnGeometryInputs(
        cellCoordinate, planetSeed, cellRadiusMeters, stepSpacingMeters, recipe.pass4And5Talus.y, centerCoolingUnits,
        columnCrownChartXZ, crownElevationMeters, macroSample.solidBedElevationMeters, fanWarpCache, -0.18, 1.0,
        unpackColumnFallbackMatterClass(geologicalUniforms.columnContext.packedMetadata),
        geologicalUniforms.columnContext.fallbackOptics.xyz, geologicalUniforms.columnContext.fallbackOptics.w);

    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 12u; ++neighborIndex) {
        const int2 neighborCell =
            cellCoordinate + computeStaggeredHexagonalVoronoiNeighborOffset(cellCoordinate, neighborIndex);
        const float2 neighborCenterUnits = computeHexagonalSeedCenterUnits(neighborCell, planetSeed);
        geometryInputs.neighborCenterCoolingUnits[neighborIndex] = neighborCenterUnits;
        const float2 neighborChartXZ =
            columnCrownChartXZ +
            mapLocalCoolingUnitsToChartOffsetMeters(geometryInputs, neighborCenterUnits - centerCoolingUnits);
        float neighborCrown = -0.25;
        if (isCatalogPrismaticColumnInsideCluster(neighborChartXZ, specimenHalfExtents)) {
            const CatalogLandformMacroSample neighborMacro =
                evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, neighborChartXZ);
            const float neighborTier =
                computePrismaticColumnTierOffsetMeters(neighborCell, stepSpacingMeters, planetSeed);
            neighborCrown = clamp(neighborMacro.solidBedElevationMeters + neighborTier, 0.55, 17.2);
        }
        geometryInputs.neighborCrownElevationsMeters[neighborIndex] = neighborCrown;
    }

    PrismaticColumnInstanceRecord instanceRecord;
    emitPrismaticColumnMeshlet(geometryInputs, fanWarpCache, columnSlot * prismaticColumnTotalVertexCount,
                               prismaticVertices, instanceRecord);
    prismaticInstances[columnSlot] = instanceRecord;
}
