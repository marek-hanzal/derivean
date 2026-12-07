#pragma once

#include <cstddef>

namespace derivean::render::simulation {

// 32-byte GPU-aligned 1-cell hosting interior thermal column evolved strictly on the GPU
// (`SurfaceAnchorInteriorStep.comp.slang`) and read by `SurfaceRadiativeJump.comp.slang` so landed
// surface domains receive the exact same basal geothermal flux as the SCVT planet across live 60 Hz
// play, deep-time jumps, nearby cell crossings, LRU cache restores, and replays (#87, #93, #112).
struct alignas(16) SurfaceAnchorInteriorColumn {
    float depthEnthalpyHigh = 2000.0f * 2583.3333f;
    float depthEnthalpyLow = 0.0f;
    float thermalColumnDepthMeters = 2000.0f;
    float thermoMaterialIndex = 0.0f;
    float mantleTemperatureDeltaHigh = 0.0f;
    float mantleTemperatureDeltaLow = 0.0f;
    float crustThicknessMeters = 0.0f;
    float currentMaterialIndex = 0.0f;
};

static_assert(sizeof(SurfaceAnchorInteriorColumn) == 32U, "SurfaceAnchorInteriorColumn must remain 32 bytes (two float4s)");

} // namespace derivean::render::simulation
