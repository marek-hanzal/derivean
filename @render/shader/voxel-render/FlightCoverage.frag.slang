#include "voxel-render/FlightSurfaceColor.slang"

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    return float4(surfaceDisplayColor(input, normalize(-input.fromEye)), 1.0);
}
