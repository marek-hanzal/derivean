#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"

#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

[[nodiscard]] std::uint32_t quantizeNormalizedChannel(float value, float maximumCode, std::uint32_t mask) noexcept {
    const float clamped = std::isfinite(value) ? std::clamp(value, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clamped * maximumCode)) & mask;
}

[[nodiscard]] bool isVolumetricCryosphereClass(std::uint8_t matterClass) noexcept {
    return matterClass == engine::surfaceVolumetricTerrain::volumetricMatterSnowFirn ||
           matterClass == engine::surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce;
}

[[nodiscard]] bool isVolumetricBedrockClass(std::uint8_t matterClass) noexcept {
    return matterClass <= engine::surfaceVolumetricTerrain::volumetricMatterEvaporiteSalt;
}

} // namespace

glm::vec2 encodeOctahedralChartUnitNormal(glm::vec3 unitNormal) noexcept {
    const float lengthSquared = glm::dot(unitNormal, unitNormal);
    const glm::vec3 normalized = (std::isfinite(lengthSquared) && lengthSquared > 1.0e-12f)
                                     ? (unitNormal / std::sqrt(lengthSquared))
                                     : glm::vec3{0.0f, 1.0f, 0.0f};
    const float absoluteSum = std::abs(normalized.x) + std::abs(normalized.y) + std::abs(normalized.z);
    const float inverseSum = absoluteSum > 1.0e-12f ? (1.0f / absoluteSum) : 1.0f;
    glm::vec2 projected{normalized.x * inverseSum, normalized.z * inverseSum};
    if (normalized.y < 0.0f) {
        const glm::vec2 quadrantSign{projected.x >= 0.0f ? 1.0f : -1.0f, projected.y >= 0.0f ? 1.0f : -1.0f};
        projected = glm::vec2{1.0f - std::abs(projected.y), 1.0f - std::abs(projected.x)} * quadrantSign;
    }
    return projected;
}

glm::vec3 decodeOctahedralChartUnitNormal(glm::vec2 encodedNormal) noexcept {
    glm::vec3 normal{encodedNormal.x, 1.0f - std::abs(encodedNormal.x) - std::abs(encodedNormal.y), encodedNormal.y};
    if (normal.y < 0.0f) {
        const glm::vec2 quadrantSign{normal.x >= 0.0f ? 1.0f : -1.0f, normal.z >= 0.0f ? 1.0f : -1.0f};
        const glm::vec2 unfolded = glm::vec2{1.0f - std::abs(normal.z), 1.0f - std::abs(normal.x)} * quadrantSign;
        normal.x = unfolded.x;
        normal.z = unfolded.y;
    }
    const float lengthSquared = glm::dot(normal, normal);
    return lengthSquared > 1.0e-12f ? (normal / std::sqrt(lengthSquared)) : glm::vec3{0.0f, 1.0f, 0.0f};
}

float packVolumetricTerrainMaterialWord(float bakedVolumetricOcclusion, std::uint8_t primaryMatterClass,
                                        std::uint8_t secondaryMatterClass, float secondaryMatterBlend,
                                        float stratigraphicBandPhase, float waterContactProximity) noexcept {
    const std::uint32_t occlusionCode =
        quantizeNormalizedChannel(bakedVolumetricOcclusion, 255.0f, volumetricOcclusionBitMask);
    const std::uint32_t primaryCode =
        static_cast<std::uint32_t>(std::min<std::uint8_t>(primaryMatterClass, 15U)) & volumetricFourBitChannelMask;
    const std::uint32_t secondaryCode =
        static_cast<std::uint32_t>(std::min<std::uint8_t>(secondaryMatterClass, 15U)) & volumetricFourBitChannelMask;
    const std::uint32_t blendCode =
        quantizeNormalizedChannel(secondaryMatterBlend, 15.0f, volumetricFourBitChannelMask);
    const std::uint32_t strataPhaseCode =
        quantizeNormalizedChannel(stratigraphicBandPhase, 15.0f, volumetricFourBitChannelMask);
    const std::uint32_t waterContactCode =
        quantizeNormalizedChannel(waterContactProximity, 15.0f, volumetricFourBitChannelMask);

    const std::uint32_t packedBits =
        volumetricMaterialSafeFloatExponentTagBits | (waterContactCode << volumetricWaterContactProximityBitShift) |
        (strataPhaseCode << volumetricStratigraphicPhaseBitShift) | (blendCode << volumetricSecondaryBlendBitShift) |
        (secondaryCode << volumetricSecondaryMatterBitShift) | (primaryCode << volumetricPrimaryMatterBitShift) |
        occlusionCode;
    return std::bit_cast<float>(packedBits);
}

VolumetricTerrainGpuVertex packVolumetricTerrainGpuVertex(
    const engine::surfaceVolumetricTerrain::VolumetricTerrainVertex& sourceVertex) noexcept {
    const float clampedSecondaryBlend = std::isfinite(sourceVertex.secondaryMatterBlend)
                                            ? std::clamp(sourceVertex.secondaryMatterBlend, 0.0f, 1.0f)
                                            : 0.0f;
    const float primaryWeight = 1.0f - clampedSecondaryBlend;
    const float snowCover =
        (isVolumetricCryosphereClass(sourceVertex.primaryMatterClass) ? primaryWeight : 0.0f) +
        (isVolumetricCryosphereClass(sourceVertex.secondaryMatterClass) ? clampedSecondaryBlend : 0.0f);
    const float exposedBedrock =
        (isVolumetricBedrockClass(sourceVertex.primaryMatterClass) ? primaryWeight : 0.0f) +
        (isVolumetricBedrockClass(sourceVertex.secondaryMatterClass) ? clampedSecondaryBlend : 0.0f);

    const engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{
        .roughness = sourceVertex.roughness,
        .wetness = sourceVertex.wetness,
        .exposedBedrockStrata = exposedBedrock,
        .snowIceCover = snowCover,
        .mineralGrainScale = 0.5f,
    };

    const float packedMaterialWord = packVolumetricTerrainMaterialWord(
        sourceVertex.bakedVolumetricOcclusion, sourceVertex.primaryMatterClass, sourceVertex.secondaryMatterClass,
        clampedSecondaryBlend, sourceVertex.stratigraphicBandPhase, 0.0f);
    const glm::vec2 encodedNormal = encodeOctahedralChartUnitNormal(sourceVertex.unitNormal);
    const float packedTemperatureWord = packSurfaceTemperatureAndAttributesToSafeFloat(
        sourceVertex.surfaceTemperatureKelvin, opticalProperties, sourceVertex.authoritativeMoltenPlate);
    const float packedAlbedoWord = packSurfaceMatteAlbedoToSafeFloat(sourceVertex.linearAlbedoRgb, 0.0f, snowCover);

    const float stratigraphicHeightOffsetMeters = std::isfinite(sourceVertex.stratigraphicHeightOffsetMeters)
                                                      ? sourceVertex.stratigraphicHeightOffsetMeters
                                                      : 0.0f;
    const float fractureProximity =
        std::isfinite(sourceVertex.fractureProximity) ? std::clamp(sourceVertex.fractureProximity, 0.0f, 1.0f) : 0.0f;
    const float layerHardness =
        std::isfinite(sourceVertex.layerHardness) ? std::clamp(sourceVertex.layerHardness, 0.0f, 1.0f) : 0.5f;
    const float mantleCoverWeight =
        std::isfinite(sourceVertex.mantleCoverWeight) ? std::clamp(sourceVertex.mantleCoverWeight, 0.0f, 1.0f) : 0.0f;

    return VolumetricTerrainGpuVertex{
        .positionChartAndPackedMaterial = {sourceVertex.positionChartMeters.x, sourceVertex.positionChartMeters.y,
                                           sourceVertex.positionChartMeters.z, packedMaterialWord},
        .octahedralNormalAndThermalAlbedo = {encodedNormal.x, encodedNormal.y, packedTemperatureWord, packedAlbedoWord},
        .stratigraphicAndFractureAttributes = {stratigraphicHeightOffsetMeters, fractureProximity, layerHardness,
                                               mantleCoverWeight},
    };
}

UnpackedVolumetricTerrainGpuVertex unpackVolumetricTerrainGpuVertex(
    const VolumetricTerrainGpuVertex& packedVertex) noexcept {
    const std::uint32_t materialBits = std::bit_cast<std::uint32_t>(packedVertex.positionChartAndPackedMaterial.w);
    const float packedTemperatureWord = packedVertex.octahedralNormalAndThermalAlbedo.z;
    const float packedAlbedoWord = packedVertex.octahedralNormalAndThermalAlbedo.w;
    const auto opticalProperties = unpackSurfaceOpticalAttributesFromTemperatureWord(
        packedTemperatureWord, unpackSurfaceSnowIceCoverFromSafeFloat(packedAlbedoWord));

    return UnpackedVolumetricTerrainGpuVertex{
        .positionChartMeters = {packedVertex.positionChartAndPackedMaterial.x,
                                packedVertex.positionChartAndPackedMaterial.y,
                                packedVertex.positionChartAndPackedMaterial.z},
        .unitNormal = decodeOctahedralChartUnitNormal(
            {packedVertex.octahedralNormalAndThermalAlbedo.x, packedVertex.octahedralNormalAndThermalAlbedo.y}),
        .linearAlbedoRgb = unpackSurfaceMatteAlbedoFromSafeFloat(packedAlbedoWord),
        .surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvinFromSafeFloat(packedTemperatureWord),
        .bakedVolumetricOcclusion = static_cast<float>(materialBits & volumetricOcclusionBitMask) * (1.0f / 255.0f),
        .roughness = opticalProperties.roughness,
        .wetness = opticalProperties.wetness,
        .stratigraphicBandPhase =
            static_cast<float>((materialBits >> volumetricStratigraphicPhaseBitShift) & volumetricFourBitChannelMask) *
            (1.0f / 15.0f),
        .stratigraphicHeightOffsetMeters = packedVertex.stratigraphicAndFractureAttributes.x,
        .fractureProximity = packedVertex.stratigraphicAndFractureAttributes.y,
        .layerHardness = packedVertex.stratigraphicAndFractureAttributes.z,
        .mantleCoverWeight = packedVertex.stratigraphicAndFractureAttributes.w,
        .primaryMatterClass =
            static_cast<std::uint8_t>((materialBits >> volumetricPrimaryMatterBitShift) & volumetricFourBitChannelMask),
        .secondaryMatterClass = static_cast<std::uint8_t>((materialBits >> volumetricSecondaryMatterBitShift) &
                                                          volumetricFourBitChannelMask),
        .secondaryMatterBlend =
            static_cast<float>((materialBits >> volumetricSecondaryBlendBitShift) & volumetricFourBitChannelMask) *
            (1.0f / 15.0f),
        .authoritativeMoltenPlate = unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(packedTemperatureWord),
    };
}

bool packVolumetricTerrainBrickMesh(const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& brickMesh,
                                    std::vector<VolumetricTerrainGpuVertex>& verticesOut,
                                    std::vector<std::uint16_t>& indicesOut, std::uint32_t& triangleIndexCountOut) {
    verticesOut.clear();
    indicesOut.clear();
    triangleIndexCountOut = 0U;
    if (!brickMesh.valid || brickMesh.empty || brickMesh.vertices.empty() || brickMesh.triangleIndices.empty()) {
        return false;
    }
    if (brickMesh.vertices.size() > static_cast<std::size_t>(volumetricMaximumVerticesPerBrick)) {
        return false;
    }

    const auto vertexCount = static_cast<std::uint32_t>(brickMesh.vertices.size());
    verticesOut.reserve(brickMesh.vertices.size());
    for (const auto& sourceVertex : brickMesh.vertices) {
        verticesOut.push_back(packVolumetricTerrainGpuVertex(sourceVertex));
    }

    const std::size_t rawIndexCount = brickMesh.triangleIndices.size();
    const std::size_t paddedIndexCount = (rawIndexCount + 1U) & ~std::size_t{1U};
    indicesOut.reserve(paddedIndexCount);
    for (const std::uint32_t sourceIndex : brickMesh.triangleIndices) {
        if (sourceIndex >= vertexCount) {
            verticesOut.clear();
            indicesOut.clear();
            return false;
        }
        indicesOut.push_back(static_cast<std::uint16_t>(sourceIndex));
    }
    // Pad odd 16-bit index lists to an even count so every Metal/DX12 partial buffer copy is 4-byte aligned.
    if ((indicesOut.size() & 1U) != 0U) {
        indicesOut.push_back(0U);
    }
    triangleIndexCountOut = static_cast<std::uint32_t>(rawIndexCount);
    return true;
}

} // namespace derivean::render::world
