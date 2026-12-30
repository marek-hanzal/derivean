#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct FibonacciHemisphereRaysStructureOfArrays {
    alignas(16) std::array<float, volumetricAmbientOcclusionRayCount> rayX{};
    alignas(16) std::array<float, volumetricAmbientOcclusionRayCount> rayY{};
    alignas(16) std::array<float, volumetricAmbientOcclusionRayCount> rayZ{};
};

[[nodiscard]] inline const FibonacciHemisphereRaysStructureOfArrays& readFibonacciHemisphereRaysFloat() noexcept {
    static const FibonacciHemisphereRaysStructureOfArrays table = [] {
        FibonacciHemisphereRaysStructureOfArrays rays{};
        constexpr double goldenAngleRadians = 2.39996322972865332;
        for (std::size_t rayIndex = 0U; rayIndex < volumetricAmbientOcclusionRayCount; ++rayIndex) {
            const double normalizedIndex =
                (static_cast<double>(rayIndex) + 0.5) / static_cast<double>(volumetricAmbientOcclusionRayCount);
            const double elevationZ = 0.14 + 0.82 * normalizedIndex;
            const double planarRadius = std::sqrt(std::max(0.0, 1.0 - elevationZ * elevationZ));
            const double azimuthRadians = static_cast<double>(rayIndex) * goldenAngleRadians;
            rays.rayX[rayIndex] = static_cast<float>(planarRadius * std::cos(azimuthRadians));
            rays.rayY[rayIndex] = static_cast<float>(planarRadius * std::sin(azimuthRadians));
            rays.rayZ[rayIndex] = static_cast<float>(elevationZ);
        }
        return rays;
    }();
    return table;
}

// Evaluates 12-ray Fibonacci hemisphere 3D volumetric ambient occlusion via 4-wide Google Highway SIMD trilinear
// lookups inside the already-sampled 18^3 signed-distance grid (3 vector iterations for 12 rays, zero extra SDF calls).
[[nodiscard]] inline float evaluateBakedVolumetricAmbientOcclusionFast(
    const float* cornerDistancesFloat, const dualContouring::DualContouringGridSpecification& specification,
    glm::vec3 positionChartMeters, glm::vec3 unitNormal) noexcept {
    static_assert(volumetricAmbientOcclusionRayCount % 4U == 0U);
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4U> quadFloatTag;
    const highway::FixedTag<std::int32_t, 4U> quadIntegerTag;

    const float voxelSpacingMeters = static_cast<float>(specification.cellSpacingMeters);
    const float inverseSpacing = 1.0f / voxelSpacingMeters;
    const float upperGridX = static_cast<float>(specification.cellCountX) - 1.0e-4f;
    const float upperGridY = static_cast<float>(specification.cellCountY) - 1.0e-4f;
    const float upperGridZ = static_cast<float>(specification.cellCountZ) - 1.0e-4f;
    const auto strideY = static_cast<std::int32_t>(specification.cellCountX + 1U);
    const auto strideZ = strideY * static_cast<std::int32_t>(specification.cellCountY + 1U);
    const glm::vec3 baseGridPosition = (positionChartMeters - glm::vec3(specification.originMeters)) * inverseSpacing;

    const glm::vec3 helperAxis =
        std::abs(unitNormal.y) < 0.9f ? glm::vec3{0.0f, 1.0f, 0.0f} : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 tangentFirst = glm::normalize(glm::cross(helperAxis, unitNormal));
    const glm::vec3 tangentSecond = glm::cross(unitNormal, tangentFirst);
    constexpr std::array<float, 2U> probeStepMultipliers{0.75f, 2.25f};
    const auto minimumClearanceVector = highway::Set(quadFloatTag, 0.12f * voxelSpacingMeters);
    const auto surfaceBiasVector = highway::Set(quadFloatTag, 0.04f * voxelSpacingMeters);
    const auto zeroVector = highway::Zero(quadFloatTag);
    const auto oneVector = highway::Set(quadFloatTag, 1.0f);
    const auto upperXVector = highway::Set(quadFloatTag, upperGridX);
    const auto upperYVector = highway::Set(quadFloatTag, upperGridY);
    const auto upperZVector = highway::Set(quadFloatTag, upperGridZ);
    const auto baseXVector = highway::Set(quadFloatTag, baseGridPosition.x);
    const auto baseYVector = highway::Set(quadFloatTag, baseGridPosition.y);
    const auto baseZVector = highway::Set(quadFloatTag, baseGridPosition.z);
    const auto strideYVector = highway::Set(quadIntegerTag, strideY);
    const auto strideZVector = highway::Set(quadIntegerTag, strideZ);

    const auto tangentFirstX = highway::Set(quadFloatTag, tangentFirst.x);
    const auto tangentFirstY = highway::Set(quadFloatTag, tangentFirst.y);
    const auto tangentFirstZ = highway::Set(quadFloatTag, tangentFirst.z);
    const auto tangentSecondX = highway::Set(quadFloatTag, tangentSecond.x);
    const auto tangentSecondY = highway::Set(quadFloatTag, tangentSecond.y);
    const auto tangentSecondZ = highway::Set(quadFloatTag, tangentSecond.z);
    const auto normalX = highway::Set(quadFloatTag, unitNormal.x);
    const auto normalY = highway::Set(quadFloatTag, unitNormal.y);
    const auto normalZ = highway::Set(quadFloatTag, unitNormal.z);

    auto visibilityAccumulatorVector = zeroVector;
    const auto& localRays = readFibonacciHemisphereRaysFloat();
    alignas(16) std::array<std::int32_t, 4U> laneOffsets{};
    alignas(16) std::array<float, 4U> corner000{};
    alignas(16) std::array<float, 4U> corner100{};
    alignas(16) std::array<float, 4U> corner010{};
    alignas(16) std::array<float, 4U> corner110{};
    alignas(16) std::array<float, 4U> corner001{};
    alignas(16) std::array<float, 4U> corner101{};
    alignas(16) std::array<float, 4U> corner011{};
    alignas(16) std::array<float, 4U> corner111{};

    for (std::size_t rayBase = 0U; rayBase < volumetricAmbientOcclusionRayCount; rayBase += 4U) {
        const auto localX = highway::Load(quadFloatTag, &localRays.rayX[rayBase]);
        const auto localY = highway::Load(quadFloatTag, &localRays.rayY[rayBase]);
        const auto localZ = highway::Load(quadFloatTag, &localRays.rayZ[rayBase]);
        const auto worldRayX = highway::MulAdd(localX, tangentFirstX,
                                               highway::MulAdd(localY, tangentSecondX, highway::Mul(localZ, normalX)));
        const auto worldRayY = highway::MulAdd(localX, tangentFirstY,
                                               highway::MulAdd(localY, tangentSecondY, highway::Mul(localZ, normalY)));
        const auto worldRayZ = highway::MulAdd(localX, tangentFirstZ,
                                               highway::MulAdd(localY, tangentSecondZ, highway::Mul(localZ, normalZ)));

        auto rayVisibility = oneVector;
        for (const float stepMultiplier : probeStepMultipliers) {
            const auto stepVector = highway::Set(quadFloatTag, stepMultiplier);
            const auto gridX =
                highway::Clamp(highway::MulAdd(stepVector, worldRayX, baseXVector), zeroVector, upperXVector);
            const auto gridY =
                highway::Clamp(highway::MulAdd(stepVector, worldRayY, baseYVector), zeroVector, upperYVector);
            const auto gridZ =
                highway::Clamp(highway::MulAdd(stepVector, worldRayZ, baseZVector), zeroVector, upperZVector);
            const auto floorX = highway::Floor(gridX);
            const auto floorY = highway::Floor(gridY);
            const auto floorZ = highway::Floor(gridZ);
            const auto fractionX = highway::Sub(gridX, floorX);
            const auto fractionY = highway::Sub(gridY, floorY);
            const auto fractionZ = highway::Sub(gridZ, floorZ);
            const auto indexX = highway::ConvertTo(quadIntegerTag, floorX);
            const auto indexY = highway::ConvertTo(quadIntegerTag, floorY);
            const auto indexZ = highway::ConvertTo(quadIntegerTag, floorZ);
            const auto baseIndexVector = highway::Add(highway::Mul(indexZ, strideZVector),
                                                      highway::Add(highway::Mul(indexY, strideYVector), indexX));
            highway::Store(baseIndexVector, quadIntegerTag, laneOffsets.data());

            for (std::size_t lane = 0U; lane < 4U; ++lane) {
                const float* values = cornerDistancesFloat + static_cast<std::size_t>(laneOffsets[lane]);
                corner000[lane] = values[0U];
                corner100[lane] = values[1U];
                corner010[lane] = values[strideY];
                corner110[lane] = values[strideY + 1];
                corner001[lane] = values[strideZ];
                corner101[lane] = values[strideZ + 1];
                corner011[lane] = values[strideZ + strideY];
                corner111[lane] = values[strideZ + strideY + 1];
            }

            const auto value000 = highway::Load(quadFloatTag, corner000.data());
            const auto value100 = highway::Load(quadFloatTag, corner100.data());
            const auto value010 = highway::Load(quadFloatTag, corner010.data());
            const auto value110 = highway::Load(quadFloatTag, corner110.data());
            const auto value001 = highway::Load(quadFloatTag, corner001.data());
            const auto value101 = highway::Load(quadFloatTag, corner101.data());
            const auto value011 = highway::Load(quadFloatTag, corner011.data());
            const auto value111 = highway::Load(quadFloatTag, corner111.data());

            const auto edge00 = highway::MulAdd(fractionX, highway::Sub(value100, value000), value000);
            const auto edge10 = highway::MulAdd(fractionX, highway::Sub(value110, value010), value010);
            const auto edge01 = highway::MulAdd(fractionX, highway::Sub(value101, value001), value001);
            const auto edge11 = highway::MulAdd(fractionX, highway::Sub(value111, value011), value011);
            const auto lowerFace = highway::MulAdd(fractionY, highway::Sub(edge10, edge00), edge00);
            const auto upperFace = highway::MulAdd(fractionY, highway::Sub(edge11, edge01), edge01);
            const auto sampledDistanceMeters =
                highway::MulAdd(fractionZ, highway::Sub(upperFace, lowerFace), lowerFace);

            const auto expectedClearanceMeters =
                highway::Max(highway::Mul(highway::Set(quadFloatTag, stepMultiplier * voxelSpacingMeters), localZ),
                             minimumClearanceVector);
            const auto stepClearance = highway::Clamp(
                highway::Div(highway::Add(sampledDistanceMeters, surfaceBiasVector), expectedClearanceMeters),
                zeroVector, oneVector);
            rayVisibility = highway::Min(rayVisibility, stepClearance);
        }
        visibilityAccumulatorVector = highway::Add(visibilityAccumulatorVector, rayVisibility);
    }

    const float visibilityAccumulator = highway::ReduceSum(quadFloatTag, visibilityAccumulatorVector);
    return std::clamp(visibilityAccumulator / static_cast<float>(volumetricAmbientOcclusionRayCount), 0.08f, 1.0f);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
