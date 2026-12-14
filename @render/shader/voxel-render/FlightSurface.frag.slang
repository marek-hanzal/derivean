#include "voxel-render/FlightSurfaceVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    return shadeVoxel(input.reflectanceAndRoughness, input.emissionAndGloss, input.outward,
                      normalize(-input.fromEye));
}
