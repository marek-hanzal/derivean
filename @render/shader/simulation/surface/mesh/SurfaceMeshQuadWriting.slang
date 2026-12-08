#pragma once

void writeSurfaceMeshPieceQuads(
    float4 piece, PieceWallDecisions decisions, float4 columnBounds, float invSpacing,
    float4 cornerHeights, float4 cornerTemperatures, float3 cornerN_SW, float3 cornerN_SE, float3 cornerN_NE, float3 cornerN_NW,
    bool4 cornerCliffs, float cellSmoothFactor, float centerTemperatureKelvin,
    uint materialIndex, uint topFaceSlot, float topAo, inout uint writeQuadIndex, uint writeQuadLimit
) {
    const float minimumEastMeters = columnBounds.x;
    const float minimumWorldSouthMeters = columnBounds.y;
    const float maximumEastMeters = columnBounds.z;
    const float maximumWorldSouthMeters = columnBounds.w;


    const float cornerH_SW = cornerHeights.x;
    const float cornerH_SE = cornerHeights.y;
    const float cornerH_NE = cornerHeights.z;
    const float cornerH_NW = cornerHeights.w;
    const float cornerT_SW = cornerTemperatures.x;
    const float cornerT_SE = cornerTemperatures.y;
    const float cornerT_NE = cornerTemperatures.z;
    const float cornerT_NW = cornerTemperatures.w;
    const float u0 = (piece.x == minimumEastMeters) ? 0.0 : clamp((piece.x - minimumEastMeters) * invSpacing, 0.0, 1.0);
    const float u1 = (piece.z == maximumEastMeters) ? 1.0 : clamp((piece.z - minimumEastMeters) * invSpacing, 0.0, 1.0);
    const float v0 = (piece.w == maximumWorldSouthMeters) ? 0.0 : clamp((maximumWorldSouthMeters - piece.w) * invSpacing, 0.0, 1.0);
    const float v1 = (piece.y == minimumWorldSouthMeters) ? 1.0 : clamp((maximumWorldSouthMeters - piece.y) * invSpacing, 0.0, 1.0);

    const float pH_SW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v0);
    const float pH_SE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v0);
    const float pH_NE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v1);
    const float pH_NW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v1);

    const float pT_SW = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u0, v0);
    const float pT_SE = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u1, v0);
    const float pT_NE = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u1, v1);
    const float pT_NW = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u0, v1);

    const float3 pN_SW = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u0), lerp(cornerN_NW, cornerN_NE, u0), v0));
    const float3 pN_SE = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u1), lerp(cornerN_NW, cornerN_NE, u1), v0));
    const float3 pN_NE = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u1), lerp(cornerN_NW, cornerN_NE, u1), v1));
    const float3 pN_NW = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u0), lerp(cornerN_NW, cornerN_NE, u0), v1));

    SurfaceRenderQuad topQuad;
    topQuad.boundsAndExtents = piece;
    topQuad.cornerHeights = float4(pH_SW, pH_SE, pH_NE, pH_NW);
    topQuad.cornerTemperatures = float4(pT_SW, pT_SE, pT_NE, pT_NW);
    topQuad.normalsAndMeta = uint4(
        packTwoNormals32(pN_SW, pN_SE),
        packTwoNormals32(pN_NE, pN_NW),
        asuint(cellSmoothFactor),
        packFaceMaterialOcclusion(materialIndex, topFaceSlot, topAo)
    );
    visibleQuads[writeQuadIndex++] = topQuad;

    const float4 riserTemps = float4(
        centerTemperatureKelvin, centerTemperatureKelvin, centerTemperatureKelvin, centerTemperatureKelvin
    );
    const float3 smoothSkirtNormal = normalize(pN_SW + pN_SE + pN_NE + pN_NW);
    const uint packedSkirtNormal = packTwoNormals32(smoothSkirtNormal, smoothSkirtNormal);
    // Use smooth slope normal on D1..D3 seam skirts AND on D0's outer morph ring (cellSmoothFactor > 0.25)
    // so morphed rolling hillsides blend seamlessly into D1 without dark vertical voxel speckles.
    const bool smoothTerrainCell = (cellSmoothFactor >= 0.25);
    if (decisions.emitEast && writeQuadIndex < writeQuadLimit) {
        const uint isSmoothSkirt = (smoothTerrainCell && !(cornerCliffs.y || cornerCliffs.z)) ? 1u : 0u;
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndExtents = decisions.eastBounds;
        sideQuad.cornerHeights = float4(decisions.eastBottom, decisions.eastTopNorth, decisions.eastTopSouth);
        sideQuad.cornerTemperatures = riserTemps;
        sideQuad.normalsAndMeta = uint4(
            isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
            isSmoothSkirt,
            asuint(cellSmoothFactor),
            packFaceMaterialOcclusion(materialIndex, 1u, isSmoothSkirt != 0u ? 1.0 : 0.94)
        );
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (decisions.emitWest && writeQuadIndex < writeQuadLimit) {
        const uint isSmoothSkirt = (smoothTerrainCell && !(cornerCliffs.x || cornerCliffs.w)) ? 1u : 0u;
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndExtents = decisions.westBounds;
        sideQuad.cornerHeights = float4(decisions.westBottom, decisions.westTopSouth, decisions.westTopNorth);
        sideQuad.cornerTemperatures = riserTemps;
        sideQuad.normalsAndMeta = uint4(
            isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
            isSmoothSkirt,
            asuint(cellSmoothFactor),
            packFaceMaterialOcclusion(materialIndex, 2u, isSmoothSkirt != 0u ? 1.0 : 0.92)
        );
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (decisions.emitNorth && writeQuadIndex < writeQuadLimit) {
        const uint isSmoothSkirt = (smoothTerrainCell && !(cornerCliffs.z || cornerCliffs.w)) ? 1u : 0u;
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndExtents = decisions.northBounds;
        sideQuad.cornerHeights = float4(decisions.northBottom, decisions.northTopWest, decisions.northTopEast);
        sideQuad.cornerTemperatures = riserTemps;
        sideQuad.normalsAndMeta = uint4(
            isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
            isSmoothSkirt,
            asuint(cellSmoothFactor),
            packFaceMaterialOcclusion(materialIndex, 3u, isSmoothSkirt != 0u ? 1.0 : 0.93)
        );
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (decisions.emitSouth && writeQuadIndex < writeQuadLimit) {
        const uint isSmoothSkirt = (smoothTerrainCell && !(cornerCliffs.x || cornerCliffs.y)) ? 1u : 0u;
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndExtents = decisions.southBounds;
        sideQuad.cornerHeights = float4(decisions.southBottom, decisions.southTopEast, decisions.southTopWest);
        sideQuad.cornerTemperatures = riserTemps;
        sideQuad.normalsAndMeta = uint4(
            isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
            isSmoothSkirt,
            asuint(cellSmoothFactor),
            packFaceMaterialOcclusion(materialIndex, 4u, isSmoothSkirt != 0u ? 1.0 : 0.95)
        );
        visibleQuads[writeQuadIndex++] = sideQuad;
    }

}
