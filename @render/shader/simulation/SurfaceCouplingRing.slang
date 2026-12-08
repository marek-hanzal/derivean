static const uint kFineCellsPerCoarseCell = 8u;
static const uint kSurfaceHaloWidth = 2u * kFineCellsPerCoarseCell;
static const uint kCoarseFootprintWidth = kDomainDimension / kFineCellsPerCoarseCell;
static const int kUnshiftedCoarseFootprintOrigin = int((kDomainDimension - kCoarseFootprintWidth) / 2u);
// A fractional footprint covers at most 65 columns. Adding both exterior sides
// gives at most 67 columns, hence 264 distinct ring cells. The three momentum
// summaries are above every pair's local transfer records.
static const uint kExteriorMomentumScratchStart = 4u * (kCoarseFootprintWidth + 2u);
// The halo uses the next ring-sized slice for coarse inflow momentum, gross volume and peak fine speed squared.
static const uint kExteriorInflowScratchStart = kExteriorMomentumScratchStart + 4u;

// Work in fine-index units so forward and inverse mappings share the same rounding
// at half-cell offsets. A fine center on a coarse edge belongs to the higher index.
int computeFirstFineIndexInUnshiftedCoarseColumn(float relativeOffsetCoarseCells) {
    return int(ceil(-float(kFineCellsPerCoarseCell) * relativeOffsetCoarseCells - 0.5));
}

uint computeFirstFineIndexForCoarseSegment(uint coarseIndex, float relativeOffsetCoarseCells) {
    const int first = computeFirstFineIndexInUnshiftedCoarseColumn(relativeOffsetCoarseCells) +
        (int(coarseIndex) - kUnshiftedCoarseFootprintOrigin) * int(kFineCellsPerCoarseCell);
    return uint(clamp(first, 0, int(kDomainDimension)));
}

uint resolveCoarseFaceIndex(uint fineIndex, float relativeOffsetCoarseCells, uint minimumRingIndex, uint maximumRingIndex) {
    const int relativeFine = int(fineIndex) - computeFirstFineIndexInUnshiftedCoarseColumn(relativeOffsetCoarseCells);
    const int coarseIndex = kUnshiftedCoarseFootprintOrigin +
        int(floor(float(relativeFine) / float(kFineCellsPerCoarseCell)));
    return uint(clamp(coarseIndex, int(minimumRingIndex + 1u), int(maximumRingIndex - 1u)));
}

// Both the halo momentum budget and reflux visit these fully exposed coarse cells.
uint countExteriorRingCells(uint minimumEast, uint maximumEast, uint minimumNorth, uint maximumNorth) {
    return 2u * ((maximumEast - minimumEast + 1u) + (maximumNorth - minimumNorth - 1u));
}

float computeWetColumnDepthMeters(float fluidDepthMeters) {
    return (fluidDepthMeters > kDryDepthThresholdMeters) ? fluidDepthMeters : 0.0;
}

// The ring surrounds the shifted fine footprint. Every reflux cell has 100% exposed composite area.
uint2 resolveExteriorRingCoordinates(uint ringIndex, uint minimumEast, uint maximumEast, uint minimumNorth, uint maximumNorth) {
    const uint width = maximumEast - minimumEast + 1u;
    const uint innerHeight = maximumNorth - minimumNorth - 1u;
    if (ringIndex < width) {
        return uint2(minimumEast + ringIndex, minimumNorth);
    }
    if (ringIndex < 2u * width) {
        return uint2(minimumEast + (ringIndex - width), maximumNorth);
    }
    if (ringIndex < 2u * width + innerHeight) {
        return uint2(minimumEast, minimumNorth + 1u + (ringIndex - 2u * width));
    }
    return uint2(maximumEast, minimumNorth + 1u + (ringIndex - 2u * width - innerHeight));
}
