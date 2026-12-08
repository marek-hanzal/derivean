#include "world/CameraSubmergenceState.slang"
#include "world/SurfaceGeometryCommon.slang"
#include "simulation/math/AccurateSinc.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/SurfaceColumnElevation.slang"
#include "world/SurfaceRenderQuadCommon.slang"
#include "world/SurfaceQuadDrawCommand.slang"
#include "simulation/SurfaceCellState.slang"

#include "simulation/surface/HorizonSeamTriangle.slang"
#include "simulation/surface/SurfaceCurvature.slang"
#include "simulation/surface/HorizonSeamSampling.slang"

#include "simulation/planet/PlanetCellState.slang"

struct SurfaceCullUniforms {
    float4 frustumPlanes[6];
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainQuantizationMeters;
    float4 domainSealDropsMeters;
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
    float4 cameraPositionAndPlanetRadius;
    uint4 rigidSurfaceMaterialSlots;
    float4 shadowLightDirectionAndMode; // xyz = direction toward the light, w = shadow pass
    uint maximumQuadCapacity;
    float planetReferenceFluidDepthMeters;
    uint horizonSeamTriangleCount;
    uint reservedPadding2;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceCullUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t2, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t3, space0);
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u1, space1);
RWStructuredBuffer<CameraSubmergenceState> cameraSubmergenceState : register(u2, space1);
#else
ConstantBuffer<SurfaceCullUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads;
RWStructuredBuffer<uint> indirectDrawCommandWords;
RWStructuredBuffer<CameraSubmergenceState> cameraSubmergenceState;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

#include "simulation/surface/mesh/SampledColumnPoint.slang"
#include "simulation/surface/mesh/SurfaceMeshSampling.slang"
#include "simulation/surface/mesh/SurfaceMeshWallSampling.slang"
#include "simulation/surface/mesh/SurfaceMeshCameraSubmergence.slang"
#include "simulation/surface/mesh/SurfaceMeshWallDecisions.slang"
#include "simulation/surface/mesh/SurfaceMeshLevelClipping.slang"
#include "simulation/surface/mesh/FindSurfaceMeshWallNeighbors.slang"
#include "simulation/surface/mesh/EvaluateSurfaceMeshPieceWalls.slang"
#include "simulation/surface/mesh/SurfaceMeshFacePacking.slang"
#include "simulation/surface/mesh/SurfaceMeshQuadWriting.slang"
#include "simulation/surface/mesh/SurfaceMeshVisibility.slang"
#include "simulation/surface/mesh/ReadSurfaceMeshNeighborhood.slang"
#include "simulation/surface/mesh/ReconstructSurfaceMeshColumn.slang"
#include "simulation/surface/mesh/SurfaceMeshAmbientOcclusion.slang"

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastCell = dispatchThreadIdentifier.x;
    const uint northCell = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastCell >= kDomainDimension || northCell >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const bool shadowPass = uniforms.shadowLightDirectionAndMode.w > 0.5;
    const float cellSpacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float verticalQuantizationMeters = uniforms.domainQuantizationMeters[domainIndex];
    const float sealDropMeters = uniforms.domainSealDropsMeters[domainIndex];
    const float planetRadiusMeters = uniforms.cameraPositionAndPlanetRadius.w;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    // Compute both endpoints from the shared integer cell index so cell(e).max == cell(e+1).min bit-for-bit (#108).
    const float minimumEastMeters =
        float(eastCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float maximumEastMeters =
        float(eastCell + 1u) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float minimumNorthMeters =
        float(northCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];
    const float maximumNorthMeters =
        float(northCell + 1u) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];
    const float minimumWorldSouthMeters = -maximumNorthMeters;
    const float maximumWorldSouthMeters = -minimumNorthMeters;

    const float4 columnBounds = float4(minimumEastMeters, minimumWorldSouthMeters, maximumEastMeters, maximumWorldSouthMeters);
    const float clipEpsilon = 1.0e-5;
    const uint fineDomain = (domainIndex > 0u) ? (domainIndex - 1u) : 0u;
    float4 visiblePieces[4];
    float4 fineBounds;
    const uint pieceCount = clipSurfaceMeshColumn(domainIndex, fineDomain, columnBounds, clipEpsilon, visiblePieces, fineBounds);
    if (pieceCount == 0u) {
        return;
    }

    const float3 cameraPosition = uniforms.cameraPositionAndPlanetRadius.xyz;
    const bool ownsCameraColumn = !shadowPass && containsSurfacePoint(columnBounds, cameraPosition.xz) &&
        (domainIndex == 0u || !containsSurfacePoint(fineBounds, cameraPosition.xz));

    if (rejectSurfaceMeshSidePlanes(columnBounds, cameraPosition, ownsCameraColumn, shadowPass)) {
        return;
    }

    const uint2 cell = uint2(eastCell, northCell);
    const SurfaceMeshNeighborhood neighborhood = readSurfaceMeshNeighborhood(
        domainIndex, cell, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters
    );
    const SurfaceMeshColumnGeometry geometry = reconstructSurfaceMeshColumn(
        neighborhood, columnBounds, cellSpacingMeters, planetRadiusMeters
    );

    const float cellMaxTopHeight = max(max(geometry.heights.x, geometry.heights.y), max(geometry.heights.z, geometry.heights.w));
    const float cellMinTopHeight = min(min(geometry.heights.x, geometry.heights.y), min(geometry.heights.z, geometry.heights.w));

    const SurfaceMeshWallNeighbors neighbors = findSurfaceMeshWallNeighbors(
        neighborhood, geometry, domainIndex, cell, columnBounds, cellSpacingMeters, cellMinTopHeight,
        sealDropMeters, planetRadiusMeters
    );
    const float3 lightDirection = uniforms.shadowLightDirectionAndMode.xyz;
    PieceWallDecisions decisions[4];
    uint emittedQuadCount = 0u;
    float columnMinHeightMeters = cellMinTopHeight;
    const float invSpacing = 1.0 / cellSpacingMeters;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const float pieceMinEast = piece.x;
        const float pieceMinSouth = piece.y;
        const float pieceMaxEast = piece.z;
        const float pieceMaxSouth = piece.w;

        const float u0 = (pieceMinEast == minimumEastMeters) ? 0.0 : clamp((pieceMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
        const float u1 = (pieceMaxEast == maximumEastMeters) ? 1.0 : clamp((pieceMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
        // v = 0 at maximumWorldSouthMeters (SW/SE), v = 1 at minimumWorldSouthMeters (NW/NE).
        const float v0 = (pieceMaxSouth == maximumWorldSouthMeters) ? 0.0 : clamp((maximumWorldSouthMeters - pieceMaxSouth) * invSpacing, 0.0, 1.0);
        const float v1 = (pieceMinSouth == minimumWorldSouthMeters) ? 1.0 : clamp((maximumWorldSouthMeters - pieceMinSouth) * invSpacing, 0.0, 1.0);

        const float pSW = bilerpQuad(geometry.heights.x, geometry.heights.y, geometry.heights.z, geometry.heights.w, u0, v0);
        const float pSE = bilerpQuad(geometry.heights.x, geometry.heights.y, geometry.heights.z, geometry.heights.w, u1, v0);
        const float pNE = bilerpQuad(geometry.heights.x, geometry.heights.y, geometry.heights.z, geometry.heights.w, u1, v1);
        const float pNW = bilerpQuad(geometry.heights.x, geometry.heights.y, geometry.heights.z, geometry.heights.w, u0, v1);

        if (ownsCameraColumn && containsSurfacePoint(piece, cameraPosition.xz)) {
            // Use the top of the clipped piece before culling and allocation. It has its own triangle diagonal.
            const uint columnIndex = domainIndex * kCellsPerDomain + northCell * kDomainDimension + eastCell;
            sampleCameraSubmergence(columnIndex, cameraPosition, piece, float4(pSW, pSE, pNE, pNW));
        }

        const PieceWallDecisions wallDecisions = evaluateSurfaceMeshPieceWalls(
            piece, columnBounds, fineBounds, float4(pSW, pSE, pNE, pNW), geometry, neighborhood, neighbors,
            domainIndex, fineDomain, cellMinTopHeight, planetRadiusMeters, clipEpsilon, invSpacing,
            float4(u0, u1, v0, v1), cellSpacingMeters, cameraPosition, lightDirection, shadowPass
        );

        decisions[pieceIndex] = wallDecisions;
        emittedQuadCount += 1u;
        if (wallDecisions.emitEast) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(wallDecisions.eastBottom.x, wallDecisions.eastBottom.y));
        }
        if (wallDecisions.emitWest) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(wallDecisions.westBottom.x, wallDecisions.westBottom.y));
        }
        if (wallDecisions.emitNorth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(wallDecisions.northBottom.x, wallDecisions.northBottom.y));
        }
        if (wallDecisions.emitSouth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(wallDecisions.southBottom.x, wallDecisions.southBottom.y));
        }
    }

    const bool isWater = uint(neighborhood.center.gpuMaterialIndex + 0.5) == kWaterMaterialIndex;
    if (rejectSurfaceMeshBounds(columnBounds, columnMinHeightMeters, cellMaxTopHeight, cameraPosition, isWater, shadowPass)) {
        return;
    }

    // With at most four pieces and five faces per cell, four 512² domains request at most 20,971,520 quads.
    uint writeQuadIndex = 0u;
    InterlockedAdd(indirectDrawCommandWords[requestedSurfaceQuadCountWord], emittedQuadCount, writeQuadIndex);
    const uint writeQuadLimit = min(writeQuadIndex + emittedQuadCount, uniforms.maximumQuadCapacity);
    if (writeQuadIndex >= writeQuadLimit) {
        return;
    }

    const uint materialIndex = min(uint(neighborhood.center.gpuMaterialIndex + 0.5), 127u);
    const float topAmbientOcclusion = evaluateSurfaceMeshAmbientOcclusion(neighborhood, cell, cellSpacingMeters, geometry.smoothFactor);
    const uint topFaceSlot = (geometry.smoothFactor >= 0.99) ? 5u : 0u;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount && writeQuadIndex < writeQuadLimit; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const PieceWallDecisions wallDecisions = decisions[pieceIndex];

        writeSurfaceMeshPieceQuads(
            piece, wallDecisions, columnBounds, invSpacing,
            geometry.heights, geometry.temperatures,
            geometry.southWestNormal, geometry.southEastNormal, geometry.northEastNormal, geometry.northWestNormal, geometry.cliffs,
            geometry.smoothFactor, neighborhood.center.temperatureKelvin, materialIndex, topFaceSlot, topAmbientOcclusion, writeQuadIndex, writeQuadLimit
        );

    }
}
