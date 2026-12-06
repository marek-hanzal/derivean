#pragma once

#include <cstdint>

namespace derivean::render::simulation {

// Per-region 1-cell hosting interior thermal column mirrored alongside surface radiative jumps
// so landed surface domains receive the exact same basal geothermal flux as the SCVT planet across
// live 60 Hz play, deep-time jumps, nearby cell crossings, LRU cache restores, and replays (#87, #93).
struct SurfaceAnchorInteriorColumn {
    double specificEnthalpyEquivalentKelvin = 2583.3333333333335;
    double thermalColumnDepthMeters = 2000.0;
    double mantleTemperatureDeltaKelvin = 0.0;
    double crustThicknessMeters = 0.0;
    std::uint32_t hostingPlanetCellIndex = 0U;
};

} // namespace derivean::render::simulation
