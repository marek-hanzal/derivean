// Cohesive texel-snapped 4-cascade ortho CSM light matrix and nested domain (D0..D3) sub-grid caster
// builder with texel- and quantization-derived depth biases preventing shadow swimming, acne, and
// peter-panning across camera movement and surface anchor shifts (327 lines).
#include "world/fn/ShadowCascadeBuilder.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "voxel/constant/VoxelConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>

namespace derivean::render::world {

namespace {

// Orthographic cascade half-extents [m] covering D0..D3 nested surface domains (0.125 m voxels to 14.5 km mountains).
// World texel footprint at 2048x2048: {0.04297, 0.25391, 1.75781, 14.16016} m/texel.
constexpr std::array<float, kShadowCascadeCount> kCascadeHalfExtentsMeters = {44.0f, 260.0f, 1800.0f, 14500.0f};
// Camera view-range split distances [m] with 12% overlap crossfade in ContinuumSurface.frag.slang.
constexpr std::array<float, kShadowCascadeCount> kCascadeSplitsMeters = {36.0f, 220.0f, 1500.0f, 12800.0f};
// Light-axis vertical padding [m] enclosing tall upwind mountain ridges without clipping orthographic depth.
constexpr std::array<float, kShadowCascadeCount> kCascadeVerticalPaddingMeters = {800.0f, 1500.0f, 4000.0f, 8000.0f};

// Per-domain vertical elevation quantization steps [m] matching SurfaceShadowGpu.vert.slang:
// D0 uses exact 1/16 voxel vertical layer step (0.0078125 m); D1..D3 scale with coarse heightfield LODs.
constexpr std::array<float, 4> kDomainHeightQuantizationMeters = {
    static_cast<float>(engine::voxel::surfaceLayerStepMeters),
    0.0625f,
    0.125f,
    0.25f,
};

// Rotated 4-tap Poisson PCF filter scale [texels] matching ContinuumSurface.frag.slang (sample offsets
// (+-0.75, +-0.35) * 1.15 -> max radial footprint 0.9518 texels, leaving ~0.20 texels for nearest-texel
// quantization margin while grazing slopes are handled by the slope-scaled normal offset in the fragment shader).
constexpr float kShadowPcfDepthBiasTexelFactor = 1.15f;
// Domain 0 renders stepped 0.125 m cubic voxel columns while SurfaceShadowGpu.vert.slang rasterizes a
// 4-corner bilinearly averaged heightfield, introducing up to 0.35 * voxelSizeMeters (0.04375 m) vertical offset.
constexpr float kDomain0SteppedVoxelShadowMarginFactor = 0.35f;

// Derives the per-cascade light-space depth bias [m] from cascade texel geometry, vertical height
// quantization, and Domain 0 stepped-voxel discretization (no hand-tuned magic bias table):
//   C0 (w=0.0430 m, q=0.0078 m, voxel=0.125 m) -> 0.1010 m (2.35 texels)
//   C1 (w=0.2539 m, q=0.0625 m)                -> 0.3545 m (1.40 texels)
//   C2 (w=1.7578 m, q=0.1250 m)                -> 2.1465 m (1.22 texels)
//   C3 (w=14.160 m, q=0.2500 m)                -> 16.534 m (1.17 texels)
// Verified against zero self-shadow acne on flat sunlit plains and bounded cliff shadow attachment
// (< 1.0 m in C0 at 17.5 deg solar elevation) in SurfaceLightingAndShadowTests.cpp.
[[nodiscard]] float computeCascadeDepthBiasMeters(
    std::uint32_t cascadeIndex,
    float cascadeHalfExtentMeters,
    std::uint32_t shadowMapResolution
) noexcept {
    const float worldMetersPerShadowTexel =
        (2.0f * cascadeHalfExtentMeters) / static_cast<float>(shadowMapResolution);
    const float pcfAndTexelMarginMeters = kShadowPcfDepthBiasTexelFactor * worldMetersPerShadowTexel;
    const float verticalQuantizationMarginMeters = kDomainHeightQuantizationMeters[cascadeIndex];
    const float steppedVoxelMarginMeters =
        (cascadeIndex == 0U)
            ? (kDomain0SteppedVoxelShadowMarginFactor * static_cast<float>(engine::voxel::voxelSizeMeters))
            : 0.0f;
    return pcfAndTexelMarginMeters + verticalQuantizationMarginMeters + steppedVoxelMarginMeters;
}

glm::mat4 buildTexelSnappedOrthoLightMatrix(
    const glm::vec3& focusPositionMeters,
    double grainOriginEastMeters,
    double grainOriginNorthMeters,
    const glm::vec3& sunDirectionEnu,
    float halfExtentMeters,
    float verticalPaddingMeters,
    std::uint32_t textureResolution,
    float& outDepthRangeMeters
) noexcept {
    // Clamp grazing light slope so ortho shadows stay active down to discGate (-0.016) without infinite elongation.
    const glm::vec3 lightDir = glm::normalize(glm::vec3{
        sunDirectionEnu.x,
        std::max(sunDirectionEnu.y, 0.055f),
        sunDirectionEnu.z,
    });
    // Smoothly rotate up basis near zenith to avoid a 90-degree snap when sun passes overhead.
    const float tUp = std::clamp((std::abs(lightDir.y) - 0.85f) / 0.10f, 0.0f, 1.0f);
    const float sUp = tUp * tUp * (3.0f - 2.0f * tUp);
    const glm::vec3 upBasis = glm::normalize(glm::vec3{0.0f, 1.0f - sUp, sUp});

    const float lightDistance = halfExtentMeters * 2.0f + verticalPaddingMeters;
    const glm::mat4 lightView = glm::lookAtRH(
        focusPositionMeters + lightDir * lightDistance,
        focusPositionMeters,
        upBasis
    );

    // Snap the fixed planetary origin (-grainOriginEast, 0, +grainOriginNorth) in double precision to the
    // shadow texel grid so neither smooth walking nor surface anchor shifts cause shadow edge swimming.
    const double texelWorldMeters = (2.0 * static_cast<double>(halfExtentMeters)) / static_cast<double>(textureResolution);
    const double originLocalX = -grainOriginEastMeters;
    const double originLocalZ = grainOriginNorthMeters;
    const double lightSpaceX =
        static_cast<double>(lightView[0][0]) * originLocalX +
        static_cast<double>(lightView[2][0]) * originLocalZ +
        static_cast<double>(lightView[3][0]);
    const double lightSpaceY =
        static_cast<double>(lightView[0][1]) * originLocalX +
        static_cast<double>(lightView[2][1]) * originLocalZ +
        static_cast<double>(lightView[3][1]);
    const double snapX = std::floor(lightSpaceX / texelWorldMeters) * texelWorldMeters - lightSpaceX;
    const double snapY = std::floor(lightSpaceY / texelWorldMeters) * texelWorldMeters - lightSpaceY;

    const float zNear = 1.0f;
    const float zFar = lightDistance * 2.0f;
    outDepthRangeMeters = zFar - zNear;
    glm::mat4 projection = glm::orthoRH_ZO(
        -halfExtentMeters, halfExtentMeters,
        -halfExtentMeters, halfExtentMeters,
        zNear, zFar
    );
    projection[3][0] += static_cast<float>(snapX / static_cast<double>(halfExtentMeters));
    projection[3][1] += static_cast<float>(snapY / static_cast<double>(halfExtentMeters));
    return projection * lightView;
}

ShadowDomainDrawCommand buildDomainShadowDraw(
    std::uint32_t domainIndex,
    std::uint32_t cellStride,
    bool excludeFinerDomain,
    const glm::mat4& lightViewProj,
    const glm::vec3& focusPositionMeters,
    const glm::vec3& sunDirectionEnu,
    float cascadeHalfExtentMeters,
    float shadowCasterReachMeters,
    const glm::vec4& domainRemainderEastMeters,
    const glm::vec4& domainRemainderNorthMeters,
    float planetRadiusMeters,
    float planetReferenceFluidDepthMeters,
    std::uint32_t horizonSeamTriangleCount
) noexcept {
    ShadowDomainDrawCommand cmd{};
    const float spacing = engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
    const float halfSpan = 256.0f * spacing;
    const float remEast = domainRemainderEastMeters[domainIndex];
    const float remNorth = domainRemainderNorthMeters[domainIndex];

    // Shift search window slightly sunward so tall hills upwind of the camera cast shadows into the cascade box.
    const float sunBiasX = sunDirectionEnu.x * shadowCasterReachMeters * 0.5f;
    const float sunBiasN = -sunDirectionEnu.z * shadowCasterReachMeters * 0.5f;
    const float windowHalf = cascadeHalfExtentMeters + shadowCasterReachMeters * 0.5f + 2.0f * spacing * float(cellStride);
    const float minEastWorld = focusPositionMeters.x + sunBiasX - windowHalf;
    const float maxEastWorld = focusPositionMeters.x + sunBiasX + windowHalf;
    const float minNorthWorld = -focusPositionMeters.z + sunBiasN - windowHalf;
    const float maxNorthWorld = -focusPositionMeters.z + sunBiasN + windowHalf;

    // Corner grid indices span [0..512]; quad (qe, qn) spans corners [qe..qe+stride, qn..qn+stride].
    const auto toCornerCell = [&](float worldCoord, float rem) -> int {
        return static_cast<int>(std::floor((worldCoord + halfSpan + rem) / spacing));
    };
    const int rawMinE = std::clamp(toCornerCell(minEastWorld, remEast), 0, 512);
    const int rawMaxE = std::clamp(toCornerCell(maxEastWorld, remEast) + 1, 0, 512);
    const int rawMinN = std::clamp(toCornerCell(minNorthWorld, remNorth), 0, 512);
    const int rawMaxN = std::clamp(toCornerCell(maxNorthWorld, remNorth) + 1, 0, 512);

    const int stride = static_cast<int>(cellStride);
    const int alignedMinE = (rawMinE / stride) * stride;
    const int alignedMinN = (rawMinN / stride) * stride;
    const int alignedMaxE = std::min(512, ((rawMaxE + stride - 1) / stride) * stride);
    const int alignedMaxN = std::min(512, ((rawMaxN + stride - 1) / stride) * stride);

    if (alignedMaxE <= alignedMinE || alignedMaxN <= alignedMinN) {
        return cmd;
    }

    const std::uint32_t quadsE = static_cast<std::uint32_t>((alignedMaxE - alignedMinE) / stride);
    const std::uint32_t quadsN = static_cast<std::uint32_t>((alignedMaxN - alignedMinN) / stride);
    if (quadsE == 0U || quadsN == 0U) {
        return cmd;
    }

    cmd.uniforms.lightViewProjectionMatrix = lightViewProj;
    cmd.uniforms.domainParameters = glm::vec4{
        spacing,
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex],
        kDomainHeightQuantizationMeters[domainIndex],
        planetRadiusMeters,
    };
    cmd.uniforms.remainderAndSeamParams = glm::vec4{
        remEast,
        remNorth,
        planetReferenceFluidDepthMeters,
        256.0f * engine::gpu::gpuSurfaceDomainSpacingMeters[0],
    };
    if (excludeFinerDomain && domainIndex > 0U) {
        const std::uint32_t fineDomain = domainIndex - 1U;
        const float fineHalfSpan = 256.0f * engine::gpu::gpuSurfaceDomainSpacingMeters[fineDomain];
        const float fineRemE = domainRemainderEastMeters[fineDomain];
        const float fineRemN = domainRemainderNorthMeters[fineDomain];
        // Inset exclusion slightly by 1 coarse cell so straddling seam quads remain watertight without
        // poking through the finer domain interior.
        const float fineMinE = -fineHalfSpan - fineRemE + spacing;
        const float fineMaxE = fineHalfSpan - fineRemE - spacing;
        const float fineMinWorldS = -fineHalfSpan + fineRemN + spacing;
        const float fineMaxWorldS = fineHalfSpan + fineRemN - spacing;
        if (fineMaxE > fineMinE && fineMaxWorldS > fineMinWorldS) {
            cmd.uniforms.innerExclusionBounds = glm::vec4{fineMinE, fineMaxE, fineMinWorldS, fineMaxWorldS};
            cmd.uniforms.innerExclusionEnabled = 1U;
        }
    }
    cmd.uniforms.domainIndex = domainIndex;
    cmd.uniforms.cellStride = cellStride;
    cmd.uniforms.startEastCell = static_cast<std::uint32_t>(alignedMinE);
    cmd.uniforms.startNorthCell = static_cast<std::uint32_t>(alignedMinN);
    cmd.uniforms.quadCountEast = quadsE;
    cmd.uniforms.quadCountNorth = quadsN;
    cmd.uniforms.horizonSeamTriangleCount = (domainIndex == 3U) ? horizonSeamTriangleCount : 0U;
    cmd.vertexCount = quadsE * quadsN * 6U;
    return cmd;
}

} // namespace

ShadowCascadeDrawPlan buildShadowCascadeDrawPlan(
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& sunDirectionEnu,
    double grainOriginEastMeters,
    double grainOriginNorthMeters,
    const glm::vec4& domainRemainderEastMeters,
    const glm::vec4& domainRemainderNorthMeters,
    float planetRadiusMeters,
    float planetReferenceFluidDepthMeters,
    std::uint32_t horizonSeamTriangleCount
) noexcept {
    ShadowCascadeDrawPlan plan{};
    plan.fragmentUniforms.cascadeSplitsMeters = glm::vec4{
        kCascadeSplitsMeters[0],
        kCascadeSplitsMeters[1],
        kCascadeSplitsMeters[2],
        kCascadeSplitsMeters[3],
    };
    plan.fragmentUniforms.shadowParams = glm::vec4{
        1.0f / static_cast<float>(kShadowCascadeResolution),
        0.0f,
        0.0f,
        0.0f,
    };

    const float sunLen = glm::length(sunDirectionEnu);
    if (sunLen <= 1.0e-5f) {
        return plan;
    }
    const glm::vec3 sunUnit = sunDirectionEnu / sunLen;
    if (sunUnit.y <= -0.016f) {
        return plan;
    }

    plan.shadowsActive = true;
    plan.fragmentUniforms.shadowParams.z = 1.0f;

    // Extra sunward caster reach per cascade so tall ridges outside a cascade's inner domain still cast shadows into it.
    constexpr std::array<float, kShadowCascadeCount> kCasterReachMeters = {160.0f, 700.0f, 3600.0f, 4000.0f};
    constexpr std::array<std::uint32_t, kShadowCascadeCount> kPrimaryStrides = {1U, 1U, 1U, 1U};
    constexpr std::array<std::uint32_t, kShadowCascadeCount> kOuterStrides = {2U, 2U, 2U, 0U};

    for (std::uint32_t cascadeIndex = 0U; cascadeIndex < kShadowCascadeCount; ++cascadeIndex) {
        float depthRangeMeters = 1000.0f;
        const glm::mat4 lightViewProjectionMatrix = buildTexelSnappedOrthoLightMatrix(
            cameraPositionMeters,
            grainOriginEastMeters,
            grainOriginNorthMeters,
            sunUnit,
            kCascadeHalfExtentsMeters[cascadeIndex],
            kCascadeVerticalPaddingMeters[cascadeIndex],
            kShadowCascadeResolution,
            depthRangeMeters
        );
        const float depthBiasMeters = computeCascadeDepthBiasMeters(
            cascadeIndex, kCascadeHalfExtentsMeters[cascadeIndex], kShadowCascadeResolution
        );
        plan.fragmentUniforms.lightViewProjectionMatrices[cascadeIndex] = lightViewProjectionMatrix;
        plan.fragmentUniforms.cascadeDepthBiases[cascadeIndex] =
            depthBiasMeters / std::max(depthRangeMeters, 1.0f);

        std::uint32_t drawCount = 0U;
        const ShadowDomainDrawCommand primaryDraw = buildDomainShadowDraw(
            cascadeIndex,
            kPrimaryStrides[cascadeIndex],
            false,
            lightViewProjectionMatrix,
            cameraPositionMeters,
            sunUnit,
            kCascadeHalfExtentsMeters[cascadeIndex],
            kCasterReachMeters[cascadeIndex],
            domainRemainderEastMeters,
            domainRemainderNorthMeters,
            planetRadiusMeters,
            planetReferenceFluidDepthMeters,
            horizonSeamTriangleCount
        );
        if (primaryDraw.vertexCount > 0U) {
            plan.cascadeDraws[cascadeIndex][drawCount++] = primaryDraw;
        }

        if (cascadeIndex + 1U < kShadowCascadeCount && kOuterStrides[cascadeIndex] > 0U) {
            const ShadowDomainDrawCommand outerDraw = buildDomainShadowDraw(
                cascadeIndex + 1U,
                kOuterStrides[cascadeIndex],
                true,
                lightViewProjectionMatrix,
                cameraPositionMeters,
                sunUnit,
                kCascadeHalfExtentsMeters[cascadeIndex],
                kCasterReachMeters[cascadeIndex],
                domainRemainderEastMeters,
                domainRemainderNorthMeters,
                planetRadiusMeters,
                planetReferenceFluidDepthMeters,
                horizonSeamTriangleCount
            );
            if (outerDraw.vertexCount > 0U) {
                plan.cascadeDraws[cascadeIndex][drawCount++] = outerDraw;
            }
        }
        plan.cascadeDrawCounts[cascadeIndex] = drawCount;
    }
    return plan;
}

} // namespace derivean::render::world
