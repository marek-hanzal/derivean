#include "voxel-render/FlightSurfaceColor.slang"

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    return encodeVoxelDisplay(surfaceDisplayColor(input, normalize(-input.fromEye)));
}
