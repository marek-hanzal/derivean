#include "surface-detail-textures/fn/BakeSurfaceDetailLayerMips.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/ComputeSurfaceDetailNormalsAndOcclusion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

[[nodiscard]] std::uint8_t quantizeUnitChannel(float unitValue) noexcept {
    const float safeUnitValue = std::isfinite(unitValue) ? unitValue : 0.0f;
    const float clamped = std::clamp(safeUnitValue, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::clamp(static_cast<int>(std::lround(clamped * 255.0f)), 0, 255));
}

void packTexelLevelToRgba8(std::span<const BakedSurfaceDetailTexel> texels,
                           std::vector<std::uint8_t>& normalHeightCavityOut,
                           std::vector<std::uint8_t>& materialDetailOut) {
    const std::size_t byteCount = texels.size() * surfaceDetailTextureChannelsPerTexel;
    normalHeightCavityOut.resize(byteCount);
    materialDetailOut.resize(byteCount);
    for (std::size_t index = 0U; index < texels.size(); ++index) {
        const BakedSurfaceDetailTexel& texel = texels[index];
        const std::size_t byteOffset = index * surfaceDetailTextureChannelsPerTexel;
        normalHeightCavityOut[byteOffset + 0U] = quantizeUnitChannel(texel.normalX * 0.5f + 0.5f);
        normalHeightCavityOut[byteOffset + 1U] = quantizeUnitChannel(texel.normalY * 0.5f + 0.5f);
        normalHeightCavityOut[byteOffset + 2U] = quantizeUnitChannel(texel.height);
        normalHeightCavityOut[byteOffset + 3U] = quantizeUnitChannel(texel.cavityOcclusion);

        materialDetailOut[byteOffset + 0U] = quantizeUnitChannel(texel.albedoModulation);
        materialDetailOut[byteOffset + 1U] = quantizeUnitChannel(texel.roughnessOffset);
        materialDetailOut[byteOffset + 2U] = quantizeUnitChannel(texel.toksvigVariance);
        materialDetailOut[byteOffset + 3U] = quantizeUnitChannel(texel.edgeWear);
    }
}

[[nodiscard]] std::vector<BakedSurfaceDetailTexel> downsampleToksvigMipLevel(
    std::span<const BakedSurfaceDetailTexel> sourceTexels, std::uint32_t sourceWidth, std::uint32_t sourceHeight) {
    const std::uint32_t targetWidth = std::max(sourceWidth >> 1U, 1U);
    const std::uint32_t targetHeight = std::max(sourceHeight >> 1U, 1U);
    std::vector<BakedSurfaceDetailTexel> targetTexels(static_cast<std::size_t>(targetWidth) * targetHeight);

    for (std::uint32_t targetRow = 0U; targetRow < targetHeight; ++targetRow) {
        const std::uint32_t sourceRowZero = std::min(targetRow * 2U, sourceHeight - 1U);
        const std::uint32_t sourceRowOne = std::min(sourceRowZero + 1U, sourceHeight - 1U);
        for (std::uint32_t targetColumn = 0U; targetColumn < targetWidth; ++targetColumn) {
            const std::uint32_t sourceColumnZero = std::min(targetColumn * 2U, sourceWidth - 1U);
            const std::uint32_t sourceColumnOne = std::min(sourceColumnZero + 1U, sourceWidth - 1U);
            const std::array<const BakedSurfaceDetailTexel*, 4U> children{
                &sourceTexels[static_cast<std::size_t>(sourceRowZero) * sourceWidth + sourceColumnZero],
                &sourceTexels[static_cast<std::size_t>(sourceRowZero) * sourceWidth + sourceColumnOne],
                &sourceTexels[static_cast<std::size_t>(sourceRowOne) * sourceWidth + sourceColumnZero],
                &sourceTexels[static_cast<std::size_t>(sourceRowOne) * sourceWidth + sourceColumnOne],
            };

            float averageNormalX = 0.0f;
            float averageNormalY = 0.0f;
            float averageNormalZ = 0.0f;
            float averageHeight = 0.0f;
            float averageOcclusion = 0.0f;
            float averageAlbedo = 0.0f;
            float averageRoughness = 0.0f;
            float averageChildVariance = 0.0f;
            float averageEdgeWear = 0.0f;
            for (const BakedSurfaceDetailTexel* child : children) {
                averageNormalX += child->normalX;
                averageNormalY += child->normalY;
                averageNormalZ += child->normalZ;
                averageHeight += child->height;
                averageOcclusion += child->cavityOcclusion;
                averageAlbedo += child->albedoModulation;
                averageRoughness += child->roughnessOffset;
                averageChildVariance += child->toksvigVariance;
                averageEdgeWear += child->edgeWear;
            }
            averageNormalX *= 0.25f;
            averageNormalY *= 0.25f;
            averageNormalZ *= 0.25f;

            const float averageNormalLength = std::sqrt(
                averageNormalX * averageNormalX + averageNormalY * averageNormalY + averageNormalZ * averageNormalZ);
            const float incrementalVariance =
                std::clamp((1.0f - averageNormalLength) / std::max(averageNormalLength, 0.05f), 0.0f, 1.0f);

            BakedSurfaceDetailTexel combined{};
            if (averageNormalLength > 1.0e-5f) {
                const float inverseLength = 1.0f / averageNormalLength;
                combined.normalX = averageNormalX * inverseLength;
                combined.normalY = averageNormalY * inverseLength;
                combined.normalZ = averageNormalZ * inverseLength;
            }
            combined.height = averageHeight * 0.25f;
            combined.cavityOcclusion = averageOcclusion * 0.25f;
            combined.albedoModulation = averageAlbedo * 0.25f;
            combined.roughnessOffset = averageRoughness * 0.25f;
            combined.toksvigVariance = std::clamp(averageChildVariance * 0.25f + incrementalVariance, 0.0f, 1.0f);
            combined.edgeWear = averageEdgeWear * 0.25f;
            targetTexels[static_cast<std::size_t>(targetRow) * targetWidth + targetColumn] = combined;
        }
    }
    return targetTexels;
}

} // namespace

void bakeSurfaceDetailLayerMips(const SurfaceDetailHeightField& field, std::uint32_t widthTexels,
                                std::uint32_t heightTexels, std::uint32_t mipLevelCount,
                                std::span<std::vector<std::uint8_t>> normalHeightCavitySlicesOut,
                                std::span<std::vector<std::uint8_t>> materialDetailSlicesOut) {
    std::vector<BakedSurfaceDetailTexel> currentLevel =
        computeSurfaceDetailBaseTexels(field, widthTexels, heightTexels);
    if (currentLevel.empty()) {
        return;
    }

    std::uint32_t levelWidth = widthTexels;
    std::uint32_t levelHeight = heightTexels;
    for (std::uint32_t mipLevel = 0U; mipLevel < mipLevelCount; ++mipLevel) {
        packTexelLevelToRgba8(currentLevel, normalHeightCavitySlicesOut[mipLevel], materialDetailSlicesOut[mipLevel]);
        if (mipLevel + 1U < mipLevelCount) {
            currentLevel = downsampleToksvigMipLevel(currentLevel, levelWidth, levelHeight);
            levelWidth = std::max(levelWidth >> 1U, 1U);
            levelHeight = std::max(levelHeight >> 1U, 1U);
        }
    }
}

} // namespace derivean::render::world
