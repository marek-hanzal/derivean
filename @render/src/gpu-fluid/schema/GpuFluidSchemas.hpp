#pragma once

#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletSchemas.hpp"

#include <array>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletVertex (80 bytes = 5 x float4).
struct alignas(16) GpuFluidMeshletVertex {
    glm::vec4 chartPositionAndDepthMeters{0.0f};
    glm::vec4 chartNormalAndTemperatureKelvin{0.0f, 1.0f, 0.0f, 288.0f};
    glm::vec4 meltIcePresenceAndVelocity{0.0f};
    glm::vec4 opticalAbsorptionAndCrustSkin{0.0f};
    glm::vec4 oceanWaveStateAndDirectionChart{0.0f};
};

// Matches Slang GpuFluidMeshletDescriptor (48 bytes = 3 x 16B).
struct alignas(16) GpuFluidMeshletDescriptor {
    glm::vec4 projectedBoundingSphere{0.0f};
    glm::vec4 chartOriginEdgeAndRing{0.0f};
    glm::uvec4 fluidKindAndFlags{0U};
};

// Matches Slang GpuFluidMeshletBuildUniforms (512 bytes = 32 x 16B std140).
struct alignas(16) GpuFluidMeshletBuildUniforms {
    std::array<gpuMeshlets::GpuTerrainMeshletRingConfig, gpuFluidMeshletRingCount> rings{};
    glm::uvec4 dirtyRingMaskAndCounts{0U, gpuFluidMeshletTotalCount, gpuFluidMeshletRingCount, 0U};
    glm::vec4 planetRadiusAndReserved{6'371'000.0f, 0.0f, 0.0f, 0.0f};
};

// Matches Slang GpuFluidMeshletCullUniforms (304 bytes = 19 x 16B std140).
struct alignas(16) GpuFluidMeshletCullUniforms {
    glm::mat4 cullViewProjection{1.0f};
    glm::mat4 hiZViewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::uvec4 hiZDimensionsAndTargetKind{1U, 1U, 1U, gpuFluidKindTranslucent};
    glm::uvec4 bufferOffsetsAndCounts{gpuFluidMeshletTotalCount, 0U, 0U, 0U};
    glm::vec4 hiZViewportOriginAndScaleUv{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 hiZNearFarAndOptions{0.1f, 100000.0f, 0.0f, 0.0f};
};

// Matches Slang GpuFluidIndirectDrawUniforms (16 bytes, std140).
struct alignas(16) GpuFluidIndirectDrawUniforms {
    glm::uvec4 visibleBaseOffsetAndReserved{0U, 0U, 0U, 0U};
};

// Matches Slang ArchetypeTranslucentFluidPassUniforms (64 bytes, std140).
struct alignas(16) GpuTranslucentFluidPassUniforms {
    glm::vec4 viewportOriginAndInverseDepthSize{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 projectionNearFarAndOutputFlags{0.1f, 100000.0f, 0.0f, 0.0f};
    glm::vec4 cameraLookChartAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::uvec4 viewportSizeAndOffsets{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuFluidMeshletVertex) == 80U && alignof(GpuFluidMeshletVertex) == 16U);
static_assert(sizeof(GpuFluidMeshletDescriptor) == 48U && alignof(GpuFluidMeshletDescriptor) == 16U);
static_assert(sizeof(GpuFluidMeshletBuildUniforms) == 512U && alignof(GpuFluidMeshletBuildUniforms) == 16U);
static_assert(sizeof(GpuFluidMeshletCullUniforms) == 304U && alignof(GpuFluidMeshletCullUniforms) == 16U);
static_assert(sizeof(GpuFluidIndirectDrawUniforms) == 16U && alignof(GpuFluidIndirectDrawUniforms) == 16U);
static_assert(sizeof(GpuTranslucentFluidPassUniforms) == 64U && alignof(GpuTranslucentFluidPassUniforms) == 16U);

} // namespace derivean::render::gpuFluid
