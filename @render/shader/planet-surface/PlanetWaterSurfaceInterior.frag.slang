#include "planet-surface/PlanetWaterSurfaceBody.slang"

// Pass 2 continuous interior water entry point (4..32 m fully wet heightfields): zero discard restores hardware
// Early-Z and Apple Silicon TBDR Hidden Surface Removal across all interior water geometry.
[shader("fragment")]
float4 fragmentMain(PlanetWaterSurfaceVertexOutput input) : SV_Target {
    return shadePlanetWaterSurfaceFragment(input, saturate(input.waterAttributes.y));
}
