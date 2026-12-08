#pragma once

uint clipSurfaceMeshColumn(
    uint domainIndex, uint fineDomain, float4 columnBounds, float clipEpsilon,
    out float4 visiblePieces[4], out float4 fineBounds
) {
    const float minimumEastMeters = columnBounds.x;
    const float minimumWorldSouthMeters = columnBounds.y;
    const float maximumEastMeters = columnBounds.z;
    const float maximumWorldSouthMeters = columnBounds.w;

    fineBounds = float4(0.0);
    // Clear all unused outputs. Exact east/south endpoints avoid re-addition drift.
    visiblePieces[0] = float4(0.0);
    visiblePieces[1] = float4(0.0);
    visiblePieces[2] = float4(0.0);
    visiblePieces[3] = float4(0.0);
    uint pieceCount = 0u;

    float fineMinEast = 0.0;
    float fineMaxEast = 0.0;
    float fineMinWorldSouth = 0.0;
    float fineMaxWorldSouth = 0.0;

    if (domainIndex == 0u) {
        visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, maximumEastMeters, maximumWorldSouthMeters);
        pieceCount = 1u;
    } else {
        const float fineHalfSpan = 256.0 * uniforms.domainSpacingsMeters[fineDomain];
        fineMinEast = -fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        fineMaxEast = fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        const float fineMinNorth = -fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        const float fineMaxNorth = fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        fineMinWorldSouth = -fineMaxNorth;
        fineMaxWorldSouth = -fineMinNorth;

        fineBounds = float4(fineMinEast, fineMinWorldSouth, fineMaxEast, fineMaxWorldSouth);

        const float overlapMinEast = max(minimumEastMeters, fineMinEast);
        const float overlapMaxEast = min(maximumEastMeters, fineMaxEast);
        const float overlapMinSouth = max(minimumWorldSouthMeters, fineMinWorldSouth);
        const float overlapMaxSouth = min(maximumWorldSouthMeters, fineMaxWorldSouth);

        if (overlapMinEast >= overlapMaxEast - clipEpsilon || overlapMinSouth >= overlapMaxSouth - clipEpsilon) {
            visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, maximumEastMeters, maximumWorldSouthMeters);
            pieceCount = 1u;
        } else if (overlapMinEast <= minimumEastMeters + clipEpsilon &&
                   overlapMaxEast >= maximumEastMeters - clipEpsilon &&
                   overlapMinSouth <= minimumWorldSouthMeters + clipEpsilon &&
                   overlapMaxSouth >= maximumWorldSouthMeters - clipEpsilon) {
            return 0u;
        } else {
            if (overlapMinEast > minimumEastMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    minimumEastMeters,
                    minimumWorldSouthMeters,
                    overlapMinEast,
                    maximumWorldSouthMeters
                );
            }
            if (maximumEastMeters > overlapMaxEast + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMaxEast,
                    minimumWorldSouthMeters,
                    maximumEastMeters,
                    maximumWorldSouthMeters
                );
            }
            if (overlapMinSouth > minimumWorldSouthMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    minimumWorldSouthMeters,
                    overlapMaxEast,
                    overlapMinSouth
                );
            }
            if (maximumWorldSouthMeters > overlapMaxSouth + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    overlapMaxSouth,
                    overlapMaxEast,
                    maximumWorldSouthMeters
                );
            }
            if (pieceCount == 0u) {
                return 0u;
            }
        }
    }
    return pieceCount;
}
