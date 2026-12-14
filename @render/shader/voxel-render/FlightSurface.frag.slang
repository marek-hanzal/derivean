#include "voxel-render/FlightSurfaceVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

float3 surfaceDisplayColor(FlightSurfaceVaryings input, float3 towardEye) {
    if (voxelLighting.directionAndIrradiance.w == 0) {
        return displayVoxel(input.emissionAndGloss.rgb, float3(0, 0, 0)).rgb;
    }
    // A unit planar patch projects |n_i| area onto each voxel lattice plane.
    // Weight the exposed orientations on the viewed side by their projected area.
    // See docs/voxel-render.md for the visibility approximation at grazing angles.
    const float3 products = input.outward * towardEye;
    const float3 weights = max(0, dot(input.outward, towardEye) < 0 ? -products : products);
    const float total = weights.x + weights.y + weights.z;
    if (total == 0) {
        return displayVoxel(input.emissionAndGloss.rgb, float3(0, 0, 0)).rgb;
    }
    float3 display = float3(0, 0, 0);
    [unroll]
    for (uint axis = 0; axis < 3; ++axis) {
        if (weights[axis] > 0) {
            float3 normal = float3(0, 0, 0);
            normal[axis] = sign(input.outward[axis]);
            // Resolve the response of each real orientation like the native UNORM image.
            // Applying nonlinear exposure after the sum brightens the unlit projected area.
            display += (weights[axis] / total) *
                shadeVoxel(input.reflectanceAndRoughness, input.emissionAndGloss, normal, towardEye).rgb;
        }
    }
    return display;
}

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    const float3 display = surfaceReflection(input, normalize(-input.fromEye));
    return displayVoxel(input.emissionAndGloss.rgb, reflected);
}
