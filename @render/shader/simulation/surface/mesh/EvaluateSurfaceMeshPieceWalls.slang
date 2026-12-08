#pragma once

PieceWallDecisions evaluateSurfaceMeshPieceWalls(
    float4 piece, float4 columnBounds, float4 fineBounds, float4 pieceCornerHeights,
    SurfaceMeshColumnGeometry geometry, SurfaceMeshNeighborhood neighborhood, SurfaceMeshWallNeighbors neighbors,
    uint domainIndex, uint fineDomain,
    float cellMinTopHeight, float planetRadiusMeters, float clipEpsilon, float invSpacing,
    float4 pieceFractions, float cellSpacingMeters, float3 cameraPosition, float3 lightDirection, bool shadowPass
) {
    const float minimumEastMeters = columnBounds.x;
    const float minimumWorldSouthMeters = columnBounds.y;
    const float maximumEastMeters = columnBounds.z;
    const float maximumWorldSouthMeters = columnBounds.w;

    const float pieceMinEast = piece.x;
    const float pieceMinSouth = piece.y;
    const float pieceMaxEast = piece.z;
    const float pieceMaxSouth = piece.w;
    const float fineMinEast = fineBounds.x;
    const float fineMinWorldSouth = fineBounds.y;
    const float fineMaxEast = fineBounds.z;
    const float fineMaxWorldSouth = fineBounds.w;
    const float pSW = pieceCornerHeights.x;
    const float pSE = pieceCornerHeights.y;
    const float pNE = pieceCornerHeights.z;
    const float pNW = pieceCornerHeights.w;
    const float cornerH_SW = geometry.heights.x;
    const float cornerH_SE = geometry.heights.y;
    const float cornerH_NE = geometry.heights.z;
    const float cornerH_NW = geometry.heights.w;
    const float u0 = pieceFractions.x;
    const float u1 = pieceFractions.y;
    const float v0 = pieceFractions.z;
    const float v1 = pieceFractions.w;

    PieceWallDecisions decisions;
    decisions.emitEast = false;
    decisions.emitWest = false;
    decisions.emitNorth = false;
    decisions.emitSouth = false;
    decisions.eastBounds = piece;
    decisions.westBounds = piece;
    decisions.northBounds = piece;
    decisions.southBounds = piece;
    decisions.eastBottom = float2(cellMinTopHeight, cellMinTopHeight);
    decisions.westBottom = float2(cellMinTopHeight, cellMinTopHeight);
    decisions.northBottom = float2(cellMinTopHeight, cellMinTopHeight);
    decisions.southBottom = float2(cellMinTopHeight, cellMinTopHeight);
    decisions.eastTopSouth = pSE; decisions.eastTopNorth = pNE;
    decisions.westTopNorth = pNW; decisions.westTopSouth = pSW;
    decisions.northTopEast = pNE; decisions.northTopWest = pNW;
    decisions.southTopWest = pSW; decisions.southTopEast = pSE;

    const float seamMinSouth = max(pieceMinSouth, fineMinWorldSouth);
    const float seamMaxSouth = min(pieceMaxSouth, fineMaxWorldSouth);
    const float seamMinEast = max(pieceMinEast, fineMinEast);
    const float seamMaxEast = min(pieceMaxEast, fineMaxEast);

    // East wall (+X at pieceMaxEast): left=(maxE, maxS)->pSE, right=(maxE, minS)->pNE
    if (shadowPass ? lightDirection.x > 0.0 : cameraPosition.x > pieceMaxEast) {
        const bool onCoarseEdge = (pieceMaxEast >= maximumEastMeters - clipEpsilon);
        const bool onFineSeam =
            (domainIndex > 0u) && (abs(pieceMaxEast - fineMinEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
        if (onCoarseEdge && (neighbors.sharpCliffs.x || onFineSeam)) {
            float bottom = neighbors.sharpCliffs.x ? neighbors.minimumHeights.x : 1.0e30;
            if (onFineSeam) {
                const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                bottom = min(bottom, min(min(pSE, pNE), fineRimMin) - neighbors.seamSkirtMargin);
            }
            float2 bottomCorners = float2(bottom, bottom);
            const float2 wallTop = float2(pSE, pNE);
            if (neighbors.mixedEdges.x) {
                bottomCorners = resolveMixedSurfaceWallBottom(
                    neighborhood.east, float2(geometry.continuousHeights.y, geometry.continuousHeights.z),
                    bool2(geometry.cliffs.y, geometry.cliffs.z), float2(geometry.morphWeights.y, geometry.morphWeights.z), wallTop
                );
            }
            if (any(wallTop > bottomCorners + 1.0e-4)) {
                decisions.emitEast = true;
                decisions.eastBounds = piece;
                decisions.eastBottom = bottomCorners;
            }
        } else if (onFineSeam) {
            const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
            const float sv0 = clamp((maximumWorldSouthMeters - seamMaxSouth) * invSpacing, 0.0, 1.0);
            const float sv1 = clamp((maximumWorldSouthMeters - seamMinSouth) * invSpacing, 0.0, 1.0);
            const float topS = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, sv0);
            const float topN = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, sv1);
            const float bottom = min(min(topS, topN), fineRimMin) - neighbors.seamSkirtMargin;
            if (max(topS, topN) > bottom + 1.0e-4) {
                decisions.emitEast = true;
                decisions.eastBounds = float4(pieceMinEast, seamMinSouth, pieceMaxEast, seamMaxSouth);
                decisions.eastBottom = float2(bottom, bottom);
                decisions.eastTopSouth = topS;
                decisions.eastTopNorth = topN;
            }
        }
    }

    // West wall (-X at pieceMinEast): left=(minE, minS)->pNW, right=(minE, maxS)->pSW
    if (shadowPass ? lightDirection.x < 0.0 : cameraPosition.x < pieceMinEast) {
        const bool onCoarseEdge = (pieceMinEast <= minimumEastMeters + clipEpsilon);
        const bool onFineSeam =
            (domainIndex > 0u) && (abs(pieceMinEast - fineMaxEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
        if (onCoarseEdge && (neighbors.sharpCliffs.y || onFineSeam)) {
            float bottom = neighbors.sharpCliffs.y ? neighbors.minimumHeights.y : 1.0e30;
            if (onFineSeam) {
                const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                bottom = min(bottom, min(min(pNW, pSW), fineRimMin) - neighbors.seamSkirtMargin);
            }
            float2 bottomCorners = float2(bottom, bottom);
            const float2 wallTop = float2(pNW, pSW);
            if (neighbors.mixedEdges.y) {
                bottomCorners = resolveMixedSurfaceWallBottom(
                    neighborhood.west, float2(geometry.continuousHeights.w, geometry.continuousHeights.x),
                    bool2(geometry.cliffs.w, geometry.cliffs.x), float2(geometry.morphWeights.w, geometry.morphWeights.x), wallTop
                );
            }
            if (any(wallTop > bottomCorners + 1.0e-4)) {
                decisions.emitWest = true;
                decisions.westBounds = piece;
                decisions.westBottom = bottomCorners;
            }
        } else if (onFineSeam) {
            const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
            const float sv0 = clamp((maximumWorldSouthMeters - seamMaxSouth) * invSpacing, 0.0, 1.0);
            const float sv1 = clamp((maximumWorldSouthMeters - seamMinSouth) * invSpacing, 0.0, 1.0);
            const float topS = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, sv0);
            const float topN = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, sv1);
            const float bottom = min(min(topN, topS), fineRimMin) - neighbors.seamSkirtMargin;
            if (max(topN, topS) > bottom + 1.0e-4) {
                decisions.emitWest = true;
                decisions.westBounds = float4(pieceMinEast, seamMinSouth, pieceMaxEast, seamMaxSouth);
                decisions.westBottom = float2(bottom, bottom);
                decisions.westTopNorth = topN;
                decisions.westTopSouth = topS;
            }
        }
    }

    // North wall (-Z at pieceMinSouth): left=(maxE, minS)->pNE, right=(minE, minS)->pNW
    if (shadowPass ? lightDirection.z < 0.0 : cameraPosition.z < pieceMinSouth) {
        const bool onCoarseEdge = (pieceMinSouth <= minimumWorldSouthMeters + clipEpsilon);
        const bool onFineSeam =
            (domainIndex > 0u) && (abs(pieceMinSouth - fineMaxWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
        if (onCoarseEdge && (neighbors.sharpCliffs.z || onFineSeam)) {
            float bottom = neighbors.sharpCliffs.z ? neighbors.minimumHeights.z : 1.0e30;
            if (onFineSeam) {
                const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters);
                bottom = min(bottom, min(min(pNE, pNW), fineRimMin) - neighbors.seamSkirtMargin);
            }
            float2 bottomCorners = float2(bottom, bottom);
            const float2 wallTop = float2(pNE, pNW);
            if (neighbors.mixedEdges.z) {
                bottomCorners = resolveMixedSurfaceWallBottom(
                    neighborhood.north, float2(geometry.continuousHeights.z, geometry.continuousHeights.w),
                    bool2(geometry.cliffs.z, geometry.cliffs.w), float2(geometry.morphWeights.z, geometry.morphWeights.w), wallTop
                );
            }
            if (any(wallTop > bottomCorners + 1.0e-4)) {
                decisions.emitNorth = true;
                decisions.northBounds = piece;
                decisions.northBottom = bottomCorners;
            }
        } else if (onFineSeam) {
            const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters);
            const float su0 = clamp((seamMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
            const float su1 = clamp((seamMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
            const float topW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su0, v1);
            const float topE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su1, v1);
            const float bottom = min(min(topE, topW), fineRimMin) - neighbors.seamSkirtMargin;
            if (max(topE, topW) > bottom + 1.0e-4) {
                decisions.emitNorth = true;
                decisions.northBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast, pieceMaxSouth);
                decisions.northBottom = float2(bottom, bottom);
                decisions.northTopEast = topE;
                decisions.northTopWest = topW;
            }
        }
    }

    // South wall (+Z at pieceMaxSouth): left=(minE, maxS)->pSW, right=(maxE, maxS)->pSE
    if (shadowPass ? lightDirection.z > 0.0 : cameraPosition.z > pieceMaxSouth) {
        const bool onCoarseEdge = (pieceMaxSouth >= maximumWorldSouthMeters - clipEpsilon);
        const bool onFineSeam =
            (domainIndex > 0u) && (abs(pieceMaxSouth - fineMinWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
        if (onCoarseEdge && (neighbors.sharpCliffs.w || onFineSeam)) {
            float bottom = neighbors.sharpCliffs.w ? neighbors.minimumHeights.w : 1.0e30;
            if (onFineSeam) {
                const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters);
                bottom = min(bottom, min(min(pSW, pSE), fineRimMin) - neighbors.seamSkirtMargin);
            }
            float2 bottomCorners = float2(bottom, bottom);
            const float2 wallTop = float2(pSW, pSE);
            if (neighbors.mixedEdges.w) {
                bottomCorners = resolveMixedSurfaceWallBottom(
                    neighborhood.south, float2(geometry.continuousHeights.x, geometry.continuousHeights.y),
                    bool2(geometry.cliffs.x, geometry.cliffs.y), float2(geometry.morphWeights.x, geometry.morphWeights.y), wallTop
                );
            }
            if (any(wallTop > bottomCorners + 1.0e-4)) {
                decisions.emitSouth = true;
                decisions.southBounds = piece;
                decisions.southBottom = bottomCorners;
            }
        } else if (onFineSeam) {
            const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters);
            const float su0 = clamp((seamMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
            const float su1 = clamp((seamMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
            const float topW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su0, v0);
            const float topE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su1, v0);
            const float bottom = min(min(topW, topE), fineRimMin) - neighbors.seamSkirtMargin;
            if (max(topW, topE) > bottom + 1.0e-4) {
                decisions.emitSouth = true;
                decisions.southBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast, pieceMaxSouth);
                decisions.southBottom = float2(bottom, bottom);
                decisions.southTopWest = topW;
                decisions.southTopEast = topE;
            }
        }
    }
    return decisions;
}
