#pragma once

#include <cstdint>

namespace derivean::terrain {

// Optional layer-by-layer surface elevation & buoyancy breakdown populated by `sampleTerrain`
// only when a caller passes a non-null pointer (`nullptr` on the hot voxel/cube streaming path).
// Satisfies: macroElevationM + landformDFelsicM + landformDBasaltM + landformDCoverM
//            + impactOffsetM + glacierIceM + volcanicDepositOffsetM + cascadeDeltaM == finalGroundM.
struct TerrainBreakdown {
    int32_t dominantCell{-1};
    bool primordial{false};
    double macroElevationM{};
    double compactedSedimentM{};
    double landformDFelsicM{};
    double landformDBasaltM{};
    double landformDCoverM{};
    double impactOffsetM{};
    double glacierIceM{};
    double volcanicDepositOffsetM{};
    double cascadeDeltaM{};
    double riverDepthM{};
    double finalGroundM{};

    // Mechanical column load & Airy buoyancy summary (valid when `!primordial`).
    // `dominantCellElevM - columnLoadAiryM` (single-cell support) and `macroElevationM - triAiryM`
    // (triangle-interpolated support) both compare identical spatial supports; the difference is
    // the total non-Airy residual (flexure + dynamic topography + water/ice loading + datum).
    bool hasColumnLoad{false};
    double dominantCellElevM{};
    double triAiryM{};
    double columnLoadCrustM{};
    double columnLoadAiryM{};
    double columnLoadBasaltDensityKgM3{};
    double columnLoadExcessKgM2{};
    double columnLoadThermalExcessKgM2{};
    double columnLoadEclogiteExcessKgM2{};
    bool columnLoadContinental{false};
};

} // namespace derivean::terrain
