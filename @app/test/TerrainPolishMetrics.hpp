// Cohesive analysis metrics (297 lines) for TerrainPolishGpuTests: 4-phase vertical 3D undercut terrace ledge
// cavity detection, Rest Areas tile contrast variance, Height-Blend/curvature population, surfel root-to-tip
// substrate continuity, and exact Band A (Channel 6) <-> Band B (Channel 1) boundary seam continuity.
#pragma once

#include "TerrainPolishTestHelpers.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline UndercutTerraceLedgeMetrics analyzeUndercutTerraceLedgeField(
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& field) noexcept {
    UndercutTerraceLedgeMetrics metrics{};
    if (!field.isReady()) {
        return metrics;
    }
    const double spacingMeters = field.voxelSpacingMeters;
    for (std::uint32_t indexZ = 1U; indexZ + 1U < field.samplesZ; ++indexZ) {
        for (std::uint32_t indexX = 1U; indexX + 1U < field.samplesX; ++indexX) {
            int phase = 0; // 0: bed(<0), 1: cavity(>0), 2: solid ledge(<0), 3: air above(>0)
            std::uint32_t cavityVoxels = 0U;
            std::uint32_t ledgeVoxels = 0U;
            double columnMaximumCavitySignedDistanceMeters = 0.0;
            double columnMinimumLedgeSignedDistanceMeters = 0.0;
            for (std::uint32_t indexY = 1U; indexY + 1U < field.samplesY; ++indexY) {
                const double signedDistanceMeters =
                    static_cast<double>(field.sampleGridCornerMeters(indexX, indexY, indexZ));
                if (std::abs(signedDistanceMeters) < 1.5) {
                    const double gradientX =
                        (static_cast<double>(field.sampleGridCornerMeters(indexX + 1U, indexY, indexZ)) -
                         static_cast<double>(field.sampleGridCornerMeters(indexX - 1U, indexY, indexZ))) /
                        (2.0 * spacingMeters);
                    const double gradientY =
                        (static_cast<double>(field.sampleGridCornerMeters(indexX, indexY + 1U, indexZ)) -
                         static_cast<double>(field.sampleGridCornerMeters(indexX, indexY - 1U, indexZ))) /
                        (2.0 * spacingMeters);
                    const double gradientZ =
                        (static_cast<double>(field.sampleGridCornerMeters(indexX, indexY, indexZ + 1U)) -
                         static_cast<double>(field.sampleGridCornerMeters(indexX, indexY, indexZ - 1U))) /
                        (2.0 * spacingMeters);
                    metrics.maximumGradientMagnitude =
                        std::max(metrics.maximumGradientMagnitude,
                                 std::sqrt(gradientX * gradientX + gradientY * gradientY + gradientZ * gradientZ));
                }
                if (phase == 0) {
                    if (signedDistanceMeters < -0.05) {
                        phase = 1;
                    }
                } else if (phase == 1) {
                    if (signedDistanceMeters > 0.05) {
                        ++cavityVoxels;
                        columnMaximumCavitySignedDistanceMeters =
                            std::max(columnMaximumCavitySignedDistanceMeters, signedDistanceMeters);
                    } else if (cavityVoxels >= 2U && signedDistanceMeters < -0.05) {
                        phase = 2;
                        ++ledgeVoxels;
                        columnMinimumLedgeSignedDistanceMeters = signedDistanceMeters;
                    }
                } else if (phase == 2) {
                    if (signedDistanceMeters < -0.05) {
                        ++ledgeVoxels;
                        columnMinimumLedgeSignedDistanceMeters =
                            std::min(columnMinimumLedgeSignedDistanceMeters, signedDistanceMeters);
                    } else if (ledgeVoxels >= 1U && signedDistanceMeters > 0.05) {
                        phase = 3;
                    }
                }
            }
            if (phase == 3 && cavityVoxels >= 2U && ledgeVoxels >= 2U) {
                ++metrics.undercutColumnCount;
                metrics.maximumCavityHeightMeters =
                    std::max(metrics.maximumCavityHeightMeters, static_cast<double>(cavityVoxels) * spacingMeters);
                metrics.maximumSolidLedgeThicknessMeters = std::max(metrics.maximumSolidLedgeThicknessMeters,
                                                                    static_cast<double>(ledgeVoxels) * spacingMeters);
                metrics.maximumCavitySignedDistanceMeters =
                    std::max(metrics.maximumCavitySignedDistanceMeters, columnMaximumCavitySignedDistanceMeters);
                metrics.minimumLedgeSignedDistanceMeters =
                    std::min(metrics.minimumLedgeSignedDistanceMeters, columnMinimumLedgeSignedDistanceMeters);
            }
        }
    }
    return metrics;
}

[[nodiscard]] inline double readSurfacePixelLuminance(const SDL_Surface& surface, int xCoordinate,
                                                      int yCoordinate) noexcept {
    const auto* row = static_cast<const std::uint8_t*>(surface.pixels) + yCoordinate * surface.pitch;
    const int offset = xCoordinate * 3;
    return 0.2126 * static_cast<double>(row[offset + 0]) + 0.7152 * static_cast<double>(row[offset + 1]) +
           0.0722 * static_cast<double>(row[offset + 2]);
}

[[nodiscard]] inline HeightBlendAndRestAreaMetrics analyzeHeightBlendAndRestAreas(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    std::uint32_t widthPixels, std::uint32_t heightPixels) {
    HeightBlendAndRestAreaMetrics metrics{};
    for (const auto& pixel : resolvedSamples) {
        const std::uint32_t channel = unpackResolvedChannelIdentifier(pixel);
        if (channel != 6U && channel != 1U) {
            continue;
        }
        const std::uint32_t primaryClass = pixel.word1[2] & 0x1FU;
        const std::uint32_t secondaryClass = (pixel.word1[2] >> 5U) & 0x1FU;
        const std::uint32_t secondaryBlend = (pixel.word1[2] >> 10U) & 0x3FU;
        if (primaryClass != secondaryClass && secondaryBlend >= 3U && secondaryBlend <= 60U) {
            ++metrics.activeHeightBlendPixelCount;
        }
        const float curvature = engine::surfaceExplorer::decodeBinary16ToFloat(
            static_cast<std::uint16_t>((pixel.word1[1] >> 16U) & 0xFFFFU));
        if (curvature > 0.08f) {
            ++metrics.convexCurvaturePixelCount;
        } else if (curvature < -0.08f) {
            ++metrics.concaveCurvaturePixelCount;
        }
    }

    std::vector<double> tileDetailEnergies;
    constexpr int tileSize = 32;
    for (int tileY = static_cast<int>(heightPixels / 3U); tileY + tileSize < static_cast<int>(heightPixels);
         tileY += tileSize) {
        for (int tileX = 0; tileX + tileSize < static_cast<int>(widthPixels); tileX += tileSize) {
            double gradientSum = 0.0;
            std::uint32_t terrainSamples = 0U;
            for (int yCoordinate = tileY + 1; yCoordinate < tileY + tileSize - 1; ++yCoordinate) {
                for (int xCoordinate = tileX + 1; xCoordinate < tileX + tileSize - 1; ++xCoordinate) {
                    const std::size_t index =
                        static_cast<std::size_t>(yCoordinate) * widthPixels + static_cast<std::size_t>(xCoordinate);
                    if (unpackResolvedChannelIdentifier(resolvedSamples[index]) != 6U) {
                        continue;
                    }
                    const double center = readSurfacePixelLuminance(surface, xCoordinate, yCoordinate);
                    const double right = readSurfacePixelLuminance(surface, xCoordinate + 1, yCoordinate);
                    const double down = readSurfacePixelLuminance(surface, xCoordinate, yCoordinate + 1);
                    gradientSum += std::abs(right - center) + std::abs(down - center);
                    ++terrainSamples;
                }
            }
            if (terrainSamples >= 256U) {
                tileDetailEnergies.push_back(gradientSum / static_cast<double>(terrainSamples));
            }
        }
    }
    if (tileDetailEnergies.size() >= 8U) {
        std::sort(tileDetailEnergies.begin(), tileDetailEnergies.end());
        metrics.calmTileDetailP20 = tileDetailEnergies[tileDetailEnergies.size() / 5U];
        metrics.roughTileDetailP80 = tileDetailEnergies[(tileDetailEnergies.size() * 4U) / 5U];
        metrics.restAreaModulationRatio = metrics.roughTileDetailP80 / std::max(metrics.calmTileDetailP20, 1.0e-3);
    }
    return metrics;
}

[[nodiscard]] inline SurfelRootContinuityMetrics analyzeSurfelRootContinuity(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    SurfelRootContinuityMetrics metrics{};
    double rootDotSum = 0.0;
    double tipDotSum = 0.0;
    double rootAlbedoDeltaSum = 0.0;
    double tipAlbedoDeltaSum = 0.0;
    for (std::uint32_t yCoordinate = 1U; yCoordinate + 1U < heightPixels; ++yCoordinate) {
        for (std::uint32_t xCoordinate = 1U; xCoordinate + 1U < widthPixels; ++xCoordinate) {
            const std::size_t index =
                static_cast<std::size_t>(yCoordinate) * widthPixels + static_cast<std::size_t>(xCoordinate);
            const auto& surfelPixel = resolvedSamples[index];
            if (unpackResolvedChannelIdentifier(surfelPixel) != 7U) {
                continue;
            }
            const std::size_t neighborOffsets[4]{index - 1U, index + 1U, index - widthPixels, index + widthPixels};
            for (const std::size_t neighborIndex : neighborOffsets) {
                if (unpackResolvedChannelIdentifier(resolvedSamples[neighborIndex]) != 6U) {
                    continue;
                }
                const float heightFraction = static_cast<float>((surfelPixel.word0[2] >> 8U) & 0xFFU) / 255.0f;
                const glm::vec3 surfelNormal = unpackOctahedralNormalWord(surfelPixel.word0[0]);
                const glm::vec3 terrainNormal = unpackOctahedralNormalWord(resolvedSamples[neighborIndex].word0[0]);
                const glm::vec3 surfelAlbedo = unpackGamma2AlbedoWord(surfelPixel.word0[1]);
                const glm::vec3 terrainAlbedo = unpackGamma2AlbedoWord(resolvedSamples[neighborIndex].word0[1]);
                const double normalDot = static_cast<double>(glm::dot(surfelNormal, terrainNormal));
                const double albedoDelta = static_cast<double>(std::abs(surfelAlbedo.r - terrainAlbedo.r) +
                                                               std::abs(surfelAlbedo.g - terrainAlbedo.g) +
                                                               std::abs(surfelAlbedo.b - terrainAlbedo.b)) /
                                           3.0;
                if (heightFraction < 0.35f) {
                    rootDotSum += normalDot;
                    rootAlbedoDeltaSum += albedoDelta;
                    ++metrics.rootAdjacentPixelCount;
                } else if (heightFraction > 0.65f) {
                    tipDotSum += normalDot;
                    tipAlbedoDeltaSum += albedoDelta;
                    ++metrics.tipAdjacentPixelCount;
                }
                break;
            }
        }
    }
    if (metrics.rootAdjacentPixelCount > 0U) {
        metrics.rootMeanNormalDotTerrain = rootDotSum / static_cast<double>(metrics.rootAdjacentPixelCount);
        metrics.rootMeanAlbedoDeltaTerrain = rootAlbedoDeltaSum / static_cast<double>(metrics.rootAdjacentPixelCount);
    }
    if (metrics.tipAdjacentPixelCount > 0U) {
        metrics.tipMeanNormalDotTerrain = tipDotSum / static_cast<double>(metrics.tipAdjacentPixelCount);
        metrics.tipMeanAlbedoDeltaTerrain = tipAlbedoDeltaSum / static_cast<double>(metrics.tipAdjacentPixelCount);
    }
    bool allLowerTilesNonBlack = true;
    for (int tileY = surface.h / 2; tileY + 16 <= surface.h; tileY += 16) {
        for (int tileX = 0; tileX + 16 <= surface.w; tileX += 16) {
            const PatchColorStatistics patch = measureSurfacePatchColor(surface, tileX, tileY, 16, 16);
            if (!std::isfinite(patch.meanLuminance) || patch.meanLuminance < 1.0) {
                allLowerTilesNonBlack = false;
            }
        }
    }
    metrics.zeroBlackTilesInLowerHalf = allLowerTilesNonBlack;
    return metrics;
}

[[nodiscard]] inline BandABHandoffSeamMetrics analyzeBandABHandoffSeam(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    const std::vector<float>& deviceDepths, std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    BandABHandoffSeamMetrics metrics{};
    double normalDotSum = 0.0;
    double albedoDeltaSum = 0.0;
    double seamLuminanceDeltaSum = 0.0;
    double interiorLuminanceDeltaSum = 0.0;
    std::uint32_t interiorPairCount = 0U;
    const bool hasDepths = deviceDepths.size() == resolvedSamples.size();
    for (std::uint32_t yCoordinate = 1U; yCoordinate + 1U < heightPixels; ++yCoordinate) {
        for (std::uint32_t xCoordinate = 1U; xCoordinate + 1U < widthPixels; ++xCoordinate) {
            const std::size_t index =
                static_cast<std::size_t>(yCoordinate) * widthPixels + static_cast<std::size_t>(xCoordinate);
            const std::uint32_t channelHere = unpackResolvedChannelIdentifier(resolvedSamples[index]);
            if (channelHere != 6U && channelHere != 1U) {
                continue;
            }
            const std::size_t rightIndex = index + 1U;
            const std::size_t downIndex = index + widthPixels;
            const std::pair<std::size_t, std::pair<int, int>> pairs[2]{
                {rightIndex, {static_cast<int>(xCoordinate + 1U), static_cast<int>(yCoordinate)}},
                {downIndex, {static_cast<int>(xCoordinate), static_cast<int>(yCoordinate + 1U)}},
            };
            const double luminanceHere =
                readSurfacePixelLuminance(surface, static_cast<int>(xCoordinate), static_cast<int>(yCoordinate));
            for (const auto& [neighborIndex, neighborCoordinates] : pairs) {
                const std::uint32_t channelNeighbor = unpackResolvedChannelIdentifier(resolvedSamples[neighborIndex]);
                if (channelNeighbor != 6U && channelNeighbor != 1U) {
                    continue;
                }
                if (hasDepths) {
                    const float depthA = deviceDepths[index];
                    const float depthB = deviceDepths[neighborIndex];
                    // Exclude occlusion silhouettes where a foreground Band A cliff overlaps a distant Band B peak.
                    if (depthA <= 1.0e-7f || depthB <= 1.0e-7f ||
                        std::abs(depthA - depthB) > std::max(depthA, depthB) * 0.04f) {
                        continue;
                    }
                }
                const double luminanceDelta =
                    std::abs(luminanceHere -
                             readSurfacePixelLuminance(surface, neighborCoordinates.first, neighborCoordinates.second));
                if (channelHere != channelNeighbor) {
                    const glm::vec3 normalA = unpackOctahedralNormalWord(resolvedSamples[index].word0[0]);
                    const glm::vec3 normalB = unpackOctahedralNormalWord(resolvedSamples[neighborIndex].word0[0]);
                    const glm::vec3 albedoA = unpackGamma2AlbedoWord(resolvedSamples[index].word0[1]);
                    const glm::vec3 albedoB = unpackGamma2AlbedoWord(resolvedSamples[neighborIndex].word0[1]);
                    normalDotSum += static_cast<double>(glm::dot(normalA, normalB));
                    albedoDeltaSum +=
                        static_cast<double>(std::abs(albedoA.r - albedoB.r) + std::abs(albedoA.g - albedoB.g) +
                                            std::abs(albedoA.b - albedoB.b)) /
                        3.0;
                    seamLuminanceDeltaSum += luminanceDelta;
                    ++metrics.seamBoundaryPairCount;
                } else if ((xCoordinate & 3U) == 0U && (yCoordinate & 3U) == 0U) {
                    interiorLuminanceDeltaSum += luminanceDelta;
                    ++interiorPairCount;
                }
            }
        }
    }
    if (metrics.seamBoundaryPairCount > 0U) {
        metrics.meanNormalDotAcrossSeam = normalDotSum / static_cast<double>(metrics.seamBoundaryPairCount);
        metrics.meanLinearAlbedoDeltaAcrossSeam = albedoDeltaSum / static_cast<double>(metrics.seamBoundaryPairCount);
        metrics.meanImageLuminanceDeltaAcrossSeam =
            seamLuminanceDeltaSum / static_cast<double>(metrics.seamBoundaryPairCount);
    }
    if (interiorPairCount > 0U) {
        metrics.meanInteriorImageLuminanceDelta = interiorLuminanceDeltaSum / static_cast<double>(interiorPairCount);
    }
    return metrics;
}

} // namespace derivean::application::test
