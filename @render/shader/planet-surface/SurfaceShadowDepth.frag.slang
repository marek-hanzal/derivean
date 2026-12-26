#include "planet-surface/PlanetSurfaceUniforms.slang"

// Shadow-map depth-only fragment shader for Pass-1 terrain: discards transparent far-field liquid water surfaces
// so Pass-1 ocean sheets never cast false opaque shadows onto submerged Pass-1 seabeds beneath Pass-2 water.
[shader("fragment")]
void fragmentMain(PlanetSurfaceVertexOutput input) {
    if (input.liquidWaterAndGrainScale.x > 0.25) {
        discard;
    }
}
