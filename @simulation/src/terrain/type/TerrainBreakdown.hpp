#pragma once

#include <cstdint>

namespace derivean::terrain {

// Optional layer-by-layer surface elevation & buoyancy breakdown populated by `sampleTerrain`
// only when a caller passes a non-null pointer (`nullptr` on the hot voxel/cube streaming path).
// Satisfies: macroElevationM + landformDFelsicM + landformDBasaltM + landformDCoverM
//            + impactOffsetM + glacierIceM + volcanicDepositOffsetM == finalGroundM.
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
    double riverDepthM{};
    double finalGroundM{};

    // Dominant-cell mechanical column load & Airy buoyancy summary (valid when `!primordial`).
    bool hasColumnLoad{false};
    double columnLoadCrustM{};
    double columnLoadAiryM{};
    double columnLoadBasaltDensityKgM3{};
    double columnLoadExcessKgM2{};
    double columnLoadThermalExcessKgM2{};
    double columnLoadEclogiteExcessKgM2{};
    bool columnLoadContinental{false};
};

} // namespace derivean::terrain
