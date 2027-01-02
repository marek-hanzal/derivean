// C^0 2x2 sub-cell clipmap elevation reconstruction from packed IEEE-754 binary16 midpoint residuals stored in the
// trailing 8 bytes of each 192-byte GpuColumnContextCell (zero extra VRAM; exact bilinear fast path on Rings 0..2, 5..8).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

uint2 loadColumnSubcellResidualWordsFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride + 184u;
    return clipmapBuffer.Load2(baseByteOffset);
#else
    return uint2(clipmapBuffer[cellIndex].packedSubcellResidualsEastSouth,
                 clipmapBuffer[cellIndex].packedSubcellResidualCenterAndReserved);
#endif
}

uint loadColumnSubcellEastSouthWordFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return clipmapBuffer.Load(cellIndex * sparseSdfColumnContextCellByteStride + 184u);
#else
    return clipmapBuffer[cellIndex].packedSubcellResidualsEastSouth;
#endif
}

float evaluateSubcellClipmapElevationMeters(ColumnContextClipmapBuffer clipmapBuffer,
                                            SparseSdfToroidalCornerQuery corners, float elevation00, float elevation10,
                                            float elevation01, float elevation11, float residualScale) {
    const float fractionEast = corners.bilinearFraction.x;
    const float fractionSouth = corners.bilinearFraction.y;
    const float weight00 = (1.0 - fractionEast) * (1.0 - fractionSouth);
    const float weight10 = fractionEast * (1.0 - fractionSouth);
    const float weight01 = (1.0 - fractionEast) * fractionSouth;
    const float weight11 = fractionEast * fractionSouth;
    const float bilinearElevation =
        elevation00 * weight00 + elevation10 * weight10 + elevation01 * weight01 + elevation11 * weight11;
    if (residualScale <= 1.0e-4 || corners.ringIndex < 3u || corners.ringIndex > 4u) {
        return bilinearElevation;
    }

    const uint2 packed00 = loadColumnSubcellResidualWordsFromBuffer(clipmapBuffer, corners.index00);
    const uint packed10EastSouth = loadColumnSubcellEastSouthWordFromBuffer(clipmapBuffer, corners.index10);
    const uint packed01EastSouth = loadColumnSubcellEastSouthWordFromBuffer(clipmapBuffer, corners.index01);
    const uint residualEast00Bits = packed00.x & 0xFFFFu;
    const uint residualSouth00Bits = packed00.x >> 16u;
    const uint residualCenter00Bits = packed00.y & 0xFFFFu;
    const uint residualSouth10Bits = packed10EastSouth >> 16u;
    const uint residualEast01Bits = packed01EastSouth & 0xFFFFu;
    if ((residualEast00Bits | residualSouth00Bits | residualCenter00Bits | residualSouth10Bits | residualEast01Bits) ==
        0u) {
        return bilinearElevation;
    }

    const float northMidpoint = 0.5 * (elevation00 + elevation10) + f16tof32(residualEast00Bits) * residualScale;
    const float southMidpoint = 0.5 * (elevation01 + elevation11) + f16tof32(residualEast01Bits) * residualScale;
    const float westMidpoint = 0.5 * (elevation00 + elevation01) + f16tof32(residualSouth00Bits) * residualScale;
    const float eastMidpoint = 0.5 * (elevation10 + elevation11) + f16tof32(residualSouth10Bits) * residualScale;
    const float centerPoint =
        0.25 * (elevation00 + elevation10 + elevation01 + elevation11) + f16tof32(residualCenter00Bits) * residualScale;

    const bool eastHalf = fractionEast >= 0.5;
    const bool southHalf = fractionSouth >= 0.5;
    const float subFractionEast = eastHalf ? ((fractionEast - 0.5) * 2.0) : (fractionEast * 2.0);
    const float subFractionSouth = southHalf ? ((fractionSouth - 0.5) * 2.0) : (fractionSouth * 2.0);
    float quadrant00, quadrant10, quadrant01, quadrant11;
    if (!eastHalf && !southHalf) {
        quadrant00 = elevation00;
        quadrant10 = northMidpoint;
        quadrant01 = westMidpoint;
        quadrant11 = centerPoint;
    } else if (eastHalf && !southHalf) {
        quadrant00 = northMidpoint;
        quadrant10 = elevation10;
        quadrant01 = centerPoint;
        quadrant11 = eastMidpoint;
    } else if (!eastHalf && southHalf) {
        quadrant00 = westMidpoint;
        quadrant10 = centerPoint;
        quadrant01 = elevation01;
        quadrant11 = southMidpoint;
    } else {
        quadrant00 = centerPoint;
        quadrant10 = eastMidpoint;
        quadrant01 = southMidpoint;
        quadrant11 = elevation11;
    }
    const float topEdge = lerp(quadrant00, quadrant10, subFractionEast);
    const float bottomEdge = lerp(quadrant01, quadrant11, subFractionEast);
    return lerp(topEdge, bottomEdge, subFractionSouth);
}
