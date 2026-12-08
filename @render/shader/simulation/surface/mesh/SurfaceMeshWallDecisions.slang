#pragma once

struct PieceWallDecisions {
    bool emitEast;
    bool emitWest;
    bool emitNorth;
    bool emitSouth;
    float4 eastBounds;
    float4 westBounds;
    float4 northBounds;
    float4 southBounds;
    float2 eastBottom;
    float2 westBottom;
    float2 northBottom;
    float2 southBottom;
    float eastTopSouth;
    float eastTopNorth;
    float westTopNorth;
    float westTopSouth;
    float northTopEast;
    float northTopWest;
    float southTopWest;
    float southTopEast;
};
