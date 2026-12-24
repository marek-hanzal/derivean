#include "planet-surface/PlanetWaterSurfaceBody.slang"

// Pass 2 continuous shoreline water entry point: preserves dry-shoreline discard for 8..32 m interpolated heightfields.
[shader("fragment")]
float4 fragmentMain(PlanetWaterSurfaceVertexOutput input) : SV_Target {
    const float waterPresenceWeight = saturate(input.waterAttributes.y);
    if (waterPresenceWeight < 0.01) {
        discard;
    }
    return shadePlanetWaterSurfaceFragment(input, waterPresenceWeight);
}
