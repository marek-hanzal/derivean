#include "world/CameraDisplayTransform.slang"
#include "world/OrbitalPlayerArrow.slang"
#include "world/OrbitalPlayerMarkerVertex.slang"

[shader("fragment")]
float4 fsMain(MarkerVertex input) : SV_Target {
    const float distancePixels = orbitalPlayerArrowDistance(
        input.offsetPixels, normalize(input.headingPixels), input.displayPixelScale
    );
    const float2 coverage = orbitalPlayerArrowCoverage(distancePixels, input.displayPixelScale);
    const float outlineOpacity = coverage.x * (1.0 - coverage.y);
    const float3 premultipliedColor =
        encodeLinearToSrgb(orbitalPlayerArrowOutlineColor) * outlineOpacity +
        encodeLinearToSrgb(orbitalPlayerArrowFillColor) * coverage.y;
    return float4(premultipliedColor, outlineOpacity + coverage.y);
}
