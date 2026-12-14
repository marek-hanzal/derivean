#include "voxel-render/FlightSurfaceColor.slang"

[shader("fragment")]
void fragmentMain(FlightSurfaceVaryings input, out float4 color : SV_Target0, out float owner : SV_Target1) {
    color = encodeVoxelDisplay(surfaceDisplayColor(input, normalize(-input.fromEye)));
    // R32_FLOAT stores all committed point ordinals exactly. Zero denotes uncovered sky.
    const float ordinal = float(input.sourcePoint + 1);
    owner = dot(input.outward, input.fromEye) < 0 ? ordinal : -ordinal;
}
