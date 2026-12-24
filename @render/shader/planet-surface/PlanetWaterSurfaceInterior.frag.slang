#include "planet-surface/PlanetWaterSurfaceBody.slang"

// Pass 2 interior water entry point (3D WaterVoxelRoof and WaterWall draws): zero discard restores hardware Early-Z
// and Apple Silicon TBDR Hidden Surface Removal across all close-range water geometry.
[shader("fragment")]
float4 fragmentMain(PlanetWaterSurfaceVertexOutput input) : SV_Target {
    return shadePlanetWaterSurfaceFragment(input, saturate(input.waterAttributes.y));
}
