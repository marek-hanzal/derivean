#pragma once

// Maps haloThreadIndex in [0..143] onto the 144 two-ring perimeter cells surrounding [2..17]x[2..17] in a 20x20 tile.
void computeTwoRingHaloTileCoordinates(uint haloThreadIndex, out uint haloTileEast, out uint haloTileNorth) {
    if (haloThreadIndex < 40u) {
        haloTileEast = haloThreadIndex % 20u;
        haloTileNorth = haloThreadIndex / 20u;
    } else if (haloThreadIndex < 80u) {
        const uint haloStripOffset = haloThreadIndex - 40u;
        haloTileEast = haloStripOffset % 20u;
        haloTileNorth = 18u + (haloStripOffset / 20u);
    } else if (haloThreadIndex < 112u) {
        const uint haloStripOffset = haloThreadIndex - 80u;
        haloTileEast = haloStripOffset & 1u;
        haloTileNorth = 2u + (haloStripOffset >> 1u);
    } else {
        const uint haloStripOffset = haloThreadIndex - 112u;
        haloTileEast = 18u + (haloStripOffset & 1u);
        haloTileNorth = 2u + (haloStripOffset >> 1u);
    }
}

// Maps haloThreadIndex in [0..63] onto the 64 cardinal 1-ring perimeter cells surrounding [1..16]x[1..16] in an 18x18 tile.
void computeOneRingScaleHaloCoordinates(uint haloThreadIndex, out uint scaleHaloEast, out uint scaleHaloNorth) {
    if (haloThreadIndex < 16u) {
        scaleHaloEast = 1u + haloThreadIndex;
        scaleHaloNorth = 0u;
    } else if (haloThreadIndex < 32u) {
        scaleHaloEast = 1u + (haloThreadIndex - 16u);
        scaleHaloNorth = 17u;
    } else if (haloThreadIndex < 48u) {
        scaleHaloEast = 0u;
        scaleHaloNorth = 1u + (haloThreadIndex - 32u);
    } else {
        scaleHaloEast = 17u;
        scaleHaloNorth = 1u + (haloThreadIndex - 48u);
    }
}
