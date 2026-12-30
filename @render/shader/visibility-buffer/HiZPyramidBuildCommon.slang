// Shared uniform schema for conservative reversed-Z Hierarchical-Z (Hi-Z) occlusion pyramid generation
// (Greene, Kass & Miller 1993; docs/credits.md). Shared across #617 Band B/C GPU Meshlets and #616 3D Surfels.
#pragma once

// Matches C++ HierarchicalDepthBuildUniforms (32 bytes, 2 x 16B std140).
struct HierarchicalDepthBuildUniforms {
    // x = sourceWidthPixels, y = sourceHeightPixels, z = destinationWidthPixels, w = destinationHeightPixels.
    uint4 sourceAndDestinationDimensions;
    // x = writeScratchTexture (0 or 1), y = reserved, z = reserved, w = reserved.
    uint4 buildOptionsAndReserved;
};

struct HiZDownsampleFootprint {
    uint sourceWidth;
    uint sourceHeight;
    uint baseX;
    uint baseY;
    bool extraColumn;
    bool extraRow;
};

bool resolveHiZDownsampleFootprint(uint3 threadIdentifier, HierarchicalDepthBuildUniforms buildUniforms,
                                   out HiZDownsampleFootprint footprintOut) {
    const uint sourceWidth = buildUniforms.sourceAndDestinationDimensions.x;
    const uint sourceHeight = buildUniforms.sourceAndDestinationDimensions.y;
    const uint destinationWidth = buildUniforms.sourceAndDestinationDimensions.z;
    const uint destinationHeight = buildUniforms.sourceAndDestinationDimensions.w;
    footprintOut.sourceWidth = sourceWidth;
    footprintOut.sourceHeight = sourceHeight;
    footprintOut.baseX = threadIdentifier.x * 2u;
    footprintOut.baseY = threadIdentifier.y * 2u;
    footprintOut.extraColumn = ((sourceWidth & 1u) != 0u) && (threadIdentifier.x + 1u == destinationWidth) &&
                               (footprintOut.baseX + 2u < sourceWidth);
    footprintOut.extraRow = ((sourceHeight & 1u) != 0u) && (threadIdentifier.y + 1u == destinationHeight) &&
                            (footprintOut.baseY + 2u < sourceHeight);
    return threadIdentifier.x < destinationWidth && threadIdentifier.y < destinationHeight;
}
