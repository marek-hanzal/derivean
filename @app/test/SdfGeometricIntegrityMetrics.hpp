// GPU geometric integrity metrics for Issue #650: 2D visibility-channel floating sky-island connected-component
// detector, close-range black/moire overhang surface audit, and 3D collision-field Lipschitz gradient verification.
#pragma once

#include "TerrainPolishMetrics.hpp"
#include "TerrainPolishTestHelpers.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

struct FloatingSkyIslandMetrics {
    std::uint32_t floatingIslandComponentCount = 0U;
    std::uint32_t floatingIslandPixelCount = 0U;
    std::uint32_t largestFloatingIslandPixelCount = 0U;
    std::uint32_t totalSolidPixelCount = 0U;
    std::uint32_t totalSkyPixelCount = 0U;
};

struct CloseRangeSurfaceIntegrityMetrics {
    std::uint32_t solidChannelSixPixelCount = 0U;
    std::uint32_t exactZeroBlackPixelCount = 0U;
    std::uint32_t exactZeroBlackRockPixelCount = 0U;
    std::uint32_t nearBlackPixelCount = 0U;
    std::uint32_t highContrastMoireSpikeCount = 0U;
    double minimumSolidLuminance = 255.0;
    double meanSolidLuminance = 0.0;
};

struct CollisionFieldLipschitzMetrics {
    std::uint32_t nearSurfaceNodeCount = 0U;
    double maximumGradientMagnitude = 0.0;
    double percentile99GradientMagnitude = 0.0;
    std::uint32_t gradientAboveLimitCount = 0U;
};

// Detects any 4-connected non-sky solid region in the visibility buffer that is completely surrounded by sky
// (touching none of the four viewport borders -> guaranteed floating 3D SDF island or detached rock dot).
[[nodiscard]] inline FloatingSkyIslandMetrics analyzeFloatingSkyIslands(
    const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples, const std::vector<float>& deviceDepths,
    std::uint32_t widthPixels, std::uint32_t heightPixels) {
    FloatingSkyIslandMetrics metrics{};
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    if (resolvedSamples.size() != pixelCount || deviceDepths.size() != pixelCount || widthPixels == 0U ||
        heightPixels == 0U) {
        return metrics;
    }

    std::vector<std::uint8_t> isSolid(pixelCount, 0U);
    for (std::size_t index = 0U; index < pixelCount; ++index) {
        const std::uint32_t channel = unpackResolvedChannelIdentifier(resolvedSamples[index]);
        const bool solidPixel = (channel != 0U) && (deviceDepths[index] > 1.0e-7f);
        if (solidPixel) {
            isSolid[index] = 1U;
            ++metrics.totalSolidPixelCount;
        } else {
            ++metrics.totalSkyPixelCount;
        }
    }

    std::vector<std::uint8_t> visited(pixelCount, 0U);
    std::vector<std::uint32_t> queue;
    queue.reserve(4096U);
    for (std::uint32_t startY = 0U; startY < heightPixels; ++startY) {
        for (std::uint32_t startX = 0U; startX < widthPixels; ++startX) {
            const std::uint32_t startIndex = startY * widthPixels + startX;
            if (isSolid[startIndex] == 0U || visited[startIndex] != 0U) {
                continue;
            }
            visited[startIndex] = 1U;
            queue.clear();
            queue.push_back(startIndex);
            bool touchesViewportBorder = false;
            std::size_t readCursor = 0U;
            while (readCursor < queue.size()) {
                const std::uint32_t current = queue[readCursor++];
                const std::uint32_t coordinateX = current % widthPixels;
                const std::uint32_t coordinateY = current / widthPixels;
                if (coordinateX == 0U || coordinateX + 1U == widthPixels || coordinateY == 0U ||
                    coordinateY + 1U == heightPixels) {
                    touchesViewportBorder = true;
                }
                if (coordinateX > 0U) {
                    const std::uint32_t neighbor = current - 1U;
                    if (isSolid[neighbor] != 0U && visited[neighbor] == 0U) {
                        visited[neighbor] = 1U;
                        queue.push_back(neighbor);
                    }
                }
                if (coordinateX + 1U < widthPixels) {
                    const std::uint32_t neighbor = current + 1U;
                    if (isSolid[neighbor] != 0U && visited[neighbor] == 0U) {
                        visited[neighbor] = 1U;
                        queue.push_back(neighbor);
                    }
                }
                if (coordinateY > 0U) {
                    const std::uint32_t neighbor = current - widthPixels;
                    if (isSolid[neighbor] != 0U && visited[neighbor] == 0U) {
                        visited[neighbor] = 1U;
                        queue.push_back(neighbor);
                    }
                }
                if (coordinateY + 1U < heightPixels) {
                    const std::uint32_t neighbor = current + widthPixels;
                    if (isSolid[neighbor] != 0U && visited[neighbor] == 0U) {
                        visited[neighbor] = 1U;
                        queue.push_back(neighbor);
                    }
                }
            }
            if (!touchesViewportBorder) {
                const auto componentPixels = static_cast<std::uint32_t>(queue.size());
                ++metrics.floatingIslandComponentCount;
                metrics.floatingIslandPixelCount += componentPixels;
                metrics.largestFloatingIslandPixelCount =
                    std::max(metrics.largestFloatingIslandPixelCount, componentPixels);
            }
        }
    }
    return metrics;
}

[[nodiscard]] inline CloseRangeSurfaceIntegrityMetrics analyzeCloseRangeSurfaceIntegrity(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    const std::vector<float>& deviceDepths, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    CloseRangeSurfaceIntegrityMetrics metrics{};
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    if (resolvedSamples.size() != pixelCount || deviceDepths.size() != pixelCount) {
        return metrics;
    }

    double luminanceSum = 0.0;
    for (std::uint32_t coordinateY = 1U; coordinateY + 1U < heightPixels; ++coordinateY) {
        const auto* row =
            static_cast<const std::uint8_t*>(surface.pixels) + static_cast<int>(coordinateY) * surface.pitch;
        for (std::uint32_t coordinateX = 1U; coordinateX + 1U < widthPixels; ++coordinateX) {
            const std::size_t index =
                static_cast<std::size_t>(coordinateY) * widthPixels + static_cast<std::size_t>(coordinateX);
            if (unpackResolvedChannelIdentifier(resolvedSamples[index]) != 6U || deviceDepths[index] <= 1.0e-7f) {
                continue;
            }
            ++metrics.solidChannelSixPixelCount;
            const std::uint8_t red = row[coordinateX * 3U + 0U];
            const std::uint8_t green = row[coordinateX * 3U + 1U];
            const std::uint8_t blue = row[coordinateX * 3U + 2U];
            const double luminance = 0.2126 * static_cast<double>(red) + 0.7152 * static_cast<double>(green) +
                                     0.0722 * static_cast<double>(blue);
            luminanceSum += luminance;
            metrics.minimumSolidLuminance = std::min(metrics.minimumSolidLuminance, luminance);
            if (red == 0U && green == 0U && blue == 0U) {
                ++metrics.exactZeroBlackPixelCount;
                const glm::vec3 albedo = unpackGamma2AlbedoWord(resolvedSamples[index].word0[1]);
                if (albedo.r > 0.12f) {
                    ++metrics.exactZeroBlackRockPixelCount;
                }
            }
            if (luminance < 2.0) {
                ++metrics.nearBlackPixelCount;
            }
            const double leftLuminance =
                readSurfacePixelLuminance(surface, static_cast<int>(coordinateX) - 1, static_cast<int>(coordinateY));
            const double rightLuminance =
                readSurfacePixelLuminance(surface, static_cast<int>(coordinateX) + 1, static_cast<int>(coordinateY));
            const double upLuminance =
                readSurfacePixelLuminance(surface, static_cast<int>(coordinateX), static_cast<int>(coordinateY) - 1);
            const double downLuminance =
                readSurfacePixelLuminance(surface, static_cast<int>(coordinateX), static_cast<int>(coordinateY) + 1);
            const float depthCenter = deviceDepths[index];
            const float depthLeft = deviceDepths[index - 1U];
            const float depthRight = deviceDepths[index + 1U];
            const float depthUp = deviceDepths[index - widthPixels];
            const float depthDown = deviceDepths[index + widthPixels];
            const float maximumNeighborDepthDelta =
                std::max({std::abs(depthCenter - depthLeft), std::abs(depthCenter - depthRight),
                          std::abs(depthCenter - depthUp), std::abs(depthCenter - depthDown)});
            const bool continuousSurface = maximumNeighborDepthDelta < depthCenter * 0.02f;
            const bool bracketedDarkSpike =
                (leftLuminance > 8.0 && rightLuminance > 8.0) || (upLuminance > 8.0 && downLuminance > 8.0);
            const glm::vec3 sampleAlbedo = unpackGamma2AlbedoWord(resolvedSamples[index].word0[1]);
            if (continuousSurface && sampleAlbedo.r > 0.12f && luminance < 0.5 && bracketedDarkSpike) {
                ++metrics.highContrastMoireSpikeCount;
            }
        }
    }
    if (metrics.solidChannelSixPixelCount > 0U) {
        metrics.meanSolidLuminance = luminanceSum / static_cast<double>(metrics.solidChannelSixPixelCount);
    }
    return metrics;
}

[[nodiscard]] inline CollisionFieldLipschitzMetrics analyzeCollisionFieldLipschitz(
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& field, double gradientLimit = 1.65) {
    CollisionFieldLipschitzMetrics metrics{};
    if (!field.isReady()) {
        return metrics;
    }
    const double spacingMeters = field.voxelSpacingMeters;
    std::vector<double> magnitudes;
    magnitudes.reserve(8192U);
    for (std::uint32_t indexZ = 1U; indexZ + 1U < field.samplesZ; ++indexZ) {
        for (std::uint32_t indexY = 1U; indexY + 1U < field.samplesY; ++indexY) {
            for (std::uint32_t indexX = 1U; indexX + 1U < field.samplesX; ++indexX) {
                const double center = static_cast<double>(field.sampleGridCornerMeters(indexX, indexY, indexZ));
                if (std::abs(center) >= 1.5) {
                    continue;
                }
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
                const double magnitude =
                    std::sqrt(gradientX * gradientX + gradientY * gradientY + gradientZ * gradientZ);
                magnitudes.push_back(magnitude);
                metrics.maximumGradientMagnitude = std::max(metrics.maximumGradientMagnitude, magnitude);
                if (magnitude > gradientLimit) {
                    ++metrics.gradientAboveLimitCount;
                }
            }
        }
    }
    metrics.nearSurfaceNodeCount = static_cast<std::uint32_t>(magnitudes.size());
    if (!magnitudes.empty()) {
        std::sort(magnitudes.begin(), magnitudes.end());
        metrics.percentile99GradientMagnitude = magnitudes[(magnitudes.size() * 99U) / 100U];
    }
    return metrics;
}

} // namespace derivean::application::test
