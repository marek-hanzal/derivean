#pragma once

namespace derivean::terrain::sparseSdf {

// CPU-resident pre-Meso local archetype relief samples at corner (0, 0) and half-cell offsets (+0.5, 0), (0, +0.5),
// (+0.5, +0.5) for mid-range clipmap rings (Rings 3..4) used to pack exact C^0 binary16 midpoint residuals into
// GpuColumnContextCell without re-evaluating corner neighbors on toroidal scrolls.
struct SubcellRawElevationTriple {
    float cornerReliefMeters = 0.0f;
    float eastMidpointReliefMeters = 0.0f;
    float southMidpointReliefMeters = 0.0f;
    float centerReliefMeters = 0.0f;
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
