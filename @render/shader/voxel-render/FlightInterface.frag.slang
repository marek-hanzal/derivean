#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightSurfaceColor.slang"

[shader("fragment")]
void fragmentMain(FlightSurfaceVaryings input, out float4 color : SV_Target0, out float owner : SV_Target1) {
    color = encodeVoxelDisplay(surfaceDisplayColor(input, normalize(-input.fromEye)));
    owner = encodeFlightSource(input.sourcePair, dot(input.outward, input.fromEye) < 0);
}
