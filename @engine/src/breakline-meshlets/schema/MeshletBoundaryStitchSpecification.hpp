#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Deterministic border stride and elevation pinning specification guaranteeing zero-crack, zero-T-junction stitching
// between adjacent Band B meshlets of differing detail and across the 3 km (Band A) and 60 km (Band C) band seams.
struct MeshletBoundaryStitchSpecification {
    std::uint32_t westBorderStepCells = 1U;
    std::uint32_t eastBorderStepCells = 1U;
    std::uint32_t northBorderStepCells = 1U;
    std::uint32_t southBorderStepCells = 1U;
    // Optional exact border elevations (one per retained coarse border vertex along the corresponding side) pinning
    // Band B borders bitwise-identically to Band A (3 km) or Band C (60 km) boundary vertices.
    std::vector<double> westBorderElevationOverridesMeters;
    std::vector<double> eastBorderElevationOverridesMeters;
    std::vector<double> northBorderElevationOverridesMeters;
    std::vector<double> southBorderElevationOverridesMeters;
};

} // namespace derivean::engine::breaklineMeshlets
