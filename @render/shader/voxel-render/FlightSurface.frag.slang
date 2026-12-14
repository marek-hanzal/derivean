#include "voxel-render/FlightSurfaceVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

float3 surfaceDisplayColor(FlightSurfaceVaryings input, float3 towardEye) {
    if (voxelLighting.directionAndIrradiance.w == 0) {
        return linearVoxelDisplay(input.emissionAndGloss.rgb, float3(0, 0, 0));
    }
    // A unit planar patch projects |n_i| area onto each voxel lattice plane.
    // Weight the exposed orientations on the viewed side by their projected area.
    // See docs/voxel-render.md for the visibility approximation at grazing angles.
    const float3 products = input.outward * towardEye;
    const float3 weights = max(0, dot(input.outward, towardEye) < 0 ? -products : products);
    const float total = weights.x + weights.y + weights.z;
    if (total == 0) {
        return linearVoxelDisplay(input.emissionAndGloss.rgb, float3(0, 0, 0));
    }
    float3 display = float3(0, 0, 0);
    [unroll]
    for (uint axis = 0; axis < 3; ++axis) {
        if (weights[axis] > 0) {
            float3 normal = float3(0, 0, 0);
            normal[axis] = sign(input.outward[axis]);
            // Resolve projected area in linear display light before sRGB encoding.
            // Applying nonlinear exposure after the sum brightens the unlit projected area.
            display += (weights[axis] / total) *
                linearVoxelColor(input.reflectanceAndRoughness, input.emissionAndGloss, normal, towardEye);
        }
    }
    return display;
}

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    return encodeVoxelDisplay(surfaceDisplayColor(input, normalize(-input.fromEye)));
}
