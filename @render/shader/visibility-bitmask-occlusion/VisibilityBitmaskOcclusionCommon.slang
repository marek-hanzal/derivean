// Shared Screen-Space Visibility Bitmask Ambient Occlusion & 1-Bounce Micro-Bounce structures and helpers.
// References: Therrien, Levesque & Gilet (2023) Screen Space Indirect Lighting with Visibility Bitmask
// (arXiv:2301.11376 / The Visual Computer / EGSR 2023); Jimenez et al. (2016) GTAO slice geometry;
// Jimenez (2014) Interleaved Gradient Noise. See docs/credits.md.
#pragma once

static const float visibilityBitmaskPi = 3.14159265;
static const float visibilityBitmaskHalfPi = 1.57079633;
static const uint visibilityBitmaskSectorCount = 32u;

static const uint visibilityBitmaskFlagHierarchicalDepthActive = 1u;
static const uint visibilityBitmaskFlagPreviousColorValid = 2u;
static const uint visibilityBitmaskFlagMicroBounceEnabled = 4u;

// Matches C++ VisibilityBitmaskOcclusionUniforms (160 bytes, std140).
struct VisibilityBitmaskOcclusionUniforms {
    // Previous frame eye-relative view-projection matrix for 1-bounce screen-space radiance reprojection.
    float4x4 previousViewProjection;
    // xyz: currentEyeProjectedMeters - previousEyeProjectedMeters, w: worldRadiusMeters.
    float4 eyeDeltaAndWorldRadiusMeters;
    // x: baseThicknessMeters, y: thicknessDepthScale, z: microBounceIntensity, w: maximumBounceLuminance.
    float4 thicknessAndBounceParameters;
    // x: fadeStartMeters, y: fadeEndMeters, z: minimumScreenRadiusPixels, w: maximumScreenRadiusHeightFraction.
    float4 fadeAndScreenRadiusParameters;
    // xy: minimum half-texel-inset texture coordinate inside previous active viewport, zw: maximum inset coordinate.
    float4 previousColorBoundsTextureCoordinate;
    // xy: previous active viewport origin coordinate in backing texture, zw: previous active viewport extent.
    float4 previousViewportOriginAndExtentCoordinate;
    // x: featureFlags (bit 0 = hierarchical depth active, bit 1 = previous color valid, bit 2 = micro-bounce enabled),
    // y: maximumHierarchicalDepthMipLevel, z: temporalFrameIndex, w: reserved.
    uint4 flagsAndHierarchyInfo;
};

// Matches C++ VisibilityBitmaskFilterUniforms (16 bytes, std140).
struct VisibilityBitmaskFilterUniforms {
    // x: relativeDepthThreshold, y: minimumDepthThresholdMeters, z: filterStrength [0..1], w: reserved.
    float4 bilateralParameters;
};

// Constructs a 32-bit cosine-weighted sector bitmask covering [sectorLow, sectorHigh] in [0, 1] without shift-by-32 UB.
uint buildVisibilitySectorBitmask(float sectorLow, float sectorHigh) {
    const uint startBit = uint(clamp(round(saturate(sectorLow) * 32.0), 0.0, 32.0));
    const uint endBit = uint(clamp(round(saturate(sectorHigh) * 32.0), 0.0, 32.0));
    if (endBit <= startBit) {
        return 0u;
    }
    const uint bitCount = endBit - startBit;
    const uint unshiftedMask = (bitCount >= 32u) ? 0xFFFFFFFFu : ((1u << bitCount) - 1u);
    return unshiftedMask << startBit;
}

// Evaluates the exact cosine-weighted sector bitmask interval [sectorLow, sectorHigh] in the slice plane using
// Therrien & Levesque (2023) front/back surface thickness WITHOUT any acos/sin/atan2 transcendental calls:
// since u(alpha) = 0.5 * sin(alpha) + 0.5 and sin(alpha) = hT / sqrt(hN^2 + hT^2) inside the upper hemisphere (hN > 0),
// projecting directly onto (projectedNormalUnit, sliceTangentUnit) yields exact cosine-weighted 1/32 sector bits.
uint evaluateThinOccluderSectorBitmask(float3 deltaFront, float3 projectedNormalUnit, float3 sliceTangentUnit,
                                       float backShiftNormal, float backShiftTangent,
                                       float clampSectorBelowHorizon) {
    const float frontNormalComponent = dot(deltaFront, projectedNormalUnit);
    if (frontNormalComponent <= 0.0) {
        return 0u;
    }
    const float frontTangentComponent = dot(deltaFront, sliceTangentUnit);
    const float frontInverseLength =
        rsqrt(max(frontNormalComponent * frontNormalComponent + frontTangentComponent * frontTangentComponent, 1.0e-12));
    const float frontSector = saturate(0.5 * (frontTangentComponent * frontInverseLength) + 0.5);

    const float backNormalComponent = frontNormalComponent - backShiftNormal;
    float backSector = clampSectorBelowHorizon;
    if (backNormalComponent > 0.0) {
        const float backTangentComponent = frontTangentComponent - backShiftTangent;
        const float backInverseLength =
            rsqrt(max(backNormalComponent * backNormalComponent + backTangentComponent * backTangentComponent, 1.0e-12));
        backSector = saturate(0.5 * (backTangentComponent * backInverseLength) + 0.5);
    }

    const float sectorLow = min(frontSector, backSector);
    const float sectorHigh = max(frontSector, backSector);
    if (sectorHigh <= sectorLow + 1.0e-5) {
        return 0u;
    }
    return buildVisibilitySectorBitmask(sectorLow, sectorHigh);
}

// Sanitizes and soft-compresses linear HDR radiance to eliminate NaN/Inf and prevent multi-bounce firefly amplification.
float3 sanitizeVisibilityMicroBounceRadiance(float3 rawRadianceRgb, float maximumBounceLuminance) {
    const float3 finiteRadiance = float3(
        (isnan(rawRadianceRgb.x) || isinf(rawRadianceRgb.x)) ? 0.0 : max(rawRadianceRgb.x, 0.0),
        (isnan(rawRadianceRgb.y) || isinf(rawRadianceRgb.y)) ? 0.0 : max(rawRadianceRgb.y, 0.0),
        (isnan(rawRadianceRgb.z) || isinf(rawRadianceRgb.z)) ? 0.0 : max(rawRadianceRgb.z, 0.0));
    const float luminance = dot(finiteRadiance, float3(0.2126, 0.7152, 0.0722));
    const float safeMaximumLuminance = max(maximumBounceLuminance, 0.25);
    if (luminance <= 1.0e-6) {
        return float3(0.0, 0.0, 0.0);
    }
    const float compressedLuminance = (luminance * safeMaximumLuminance) / (luminance + safeMaximumLuminance);
    return finiteRadiance * (compressedLuminance / luminance);
}
