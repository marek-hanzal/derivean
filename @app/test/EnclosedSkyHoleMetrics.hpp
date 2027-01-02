#pragma once

#include "TerrainPolishTestHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::application::test {

struct EnclosedSkyHoleMetrics {
    std::uint32_t enclosedSkyPixelCount = 0U;
    std::uint32_t sameSurfaceEnclosedSkyPixelCount = 0U;
    std::uint32_t depthPositiveWithoutChannelCount = 0U;
};

[[nodiscard]] inline EnclosedSkyHoleMetrics measureEnclosedSkyHoles(
    const std::vector<ResolvedSurfaceReadbackPixel>& samples, const std::vector<float>& depthValues,
    std::uint32_t widthPixels, std::uint32_t heightPixels) {
    EnclosedSkyHoleMetrics metrics{};
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    if (widthPixels == 0U || heightPixels == 0U || samples.size() != pixelCount || depthValues.size() != pixelCount) {
        metrics.enclosedSkyPixelCount = 1U;
        metrics.sameSurfaceEnclosedSkyPixelCount = 1U;
        return metrics;
    }
    std::vector<std::uint8_t> skyMask(pixelCount, 0U);
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        const bool depthIsZero = !(depthValues[pixelIndex] > 0.0f);
        const std::uint32_t resolvedChannel = unpackResolvedChannelIdentifier(samples[pixelIndex]);
        if (!depthIsZero && resolvedChannel == 0U) {
            ++metrics.depthPositiveWithoutChannelCount;
        }
        if (depthIsZero || resolvedChannel == 0U) {
            skyMask[pixelIndex] = 1U;
        }
    }
    std::vector<std::uint8_t> borderReachableSky(pixelCount, 0U);
    std::vector<std::uint32_t> floodQueue;
    floodQueue.reserve(pixelCount / 2U);
    for (std::uint32_t coordinateX = 0U; coordinateX < widthPixels; ++coordinateX) {
        if (skyMask[coordinateX] != 0U) {
            borderReachableSky[coordinateX] = 1U;
            floodQueue.push_back(coordinateX);
        }
    }
    for (std::size_t queueHead = 0U; queueHead < floodQueue.size(); ++queueHead) {
        const std::uint32_t currentIndex = floodQueue[queueHead];
        const std::uint32_t coordinateX = currentIndex % widthPixels;
        const std::uint32_t coordinateY = currentIndex / widthPixels;
        const auto enqueueNeighbor = [&](std::uint32_t neighborX, std::uint32_t neighborY) {
            const std::uint32_t neighborIndex = neighborY * widthPixels + neighborX;
            if (skyMask[neighborIndex] != 0U && borderReachableSky[neighborIndex] == 0U) {
                borderReachableSky[neighborIndex] = 1U;
                floodQueue.push_back(neighborIndex);
            }
        };
        if (coordinateX > 0U) {
            enqueueNeighbor(coordinateX - 1U, coordinateY);
        }
        if (coordinateX + 1U < widthPixels) {
            enqueueNeighbor(coordinateX + 1U, coordinateY);
        }
        if (coordinateY > 0U) {
            enqueueNeighbor(coordinateX, coordinateY - 1U);
        }
        if (coordinateY + 1U < heightPixels) {
            enqueueNeighbor(coordinateX, coordinateY + 1U);
        }
    }
    // Classify each enclosed sky component: true cliff tunneling or seam cracks have all perimeter terrain neighbors at
    // similar depth (max/min reverse-Z depth <= 2x), whereas a genuine 3D parallax sky keyhole spans >2x depth jump.
    std::vector<std::uint8_t> visitedEnclosed(pixelCount, 0U);
    std::vector<std::uint32_t> componentQueue;
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        if (skyMask[pixelIndex] == 0U || borderReachableSky[pixelIndex] != 0U || visitedEnclosed[pixelIndex] != 0U) {
            continue;
        }
        componentQueue.clear();
        visitedEnclosed[pixelIndex] = 1U;
        componentQueue.push_back(static_cast<std::uint32_t>(pixelIndex));
        float minimumBoundaryDepth = std::numeric_limits<float>::max();
        float maximumBoundaryDepth = 0.0f;
        for (std::size_t queueHead = 0U; queueHead < componentQueue.size(); ++queueHead) {
            const std::uint32_t currentIndex = componentQueue[queueHead];
            const std::uint32_t coordinateX = currentIndex % widthPixels;
            const std::uint32_t coordinateY = currentIndex / widthPixels;
            const auto inspectNeighbor = [&](std::uint32_t neighborX, std::uint32_t neighborY) {
                const std::uint32_t neighborIndex = neighborY * widthPixels + neighborX;
                if (skyMask[neighborIndex] != 0U) {
                    if (borderReachableSky[neighborIndex] == 0U && visitedEnclosed[neighborIndex] == 0U) {
                        visitedEnclosed[neighborIndex] = 1U;
                        componentQueue.push_back(neighborIndex);
                    }
                } else {
                    const float boundaryDepth = depthValues[neighborIndex];
                    if (boundaryDepth > 0.0f) {
                        minimumBoundaryDepth = std::min(minimumBoundaryDepth, boundaryDepth);
                        maximumBoundaryDepth = std::max(maximumBoundaryDepth, boundaryDepth);
                    }
                }
            };
            if (coordinateX > 0U) {
                inspectNeighbor(coordinateX - 1U, coordinateY);
            }
            if (coordinateX + 1U < widthPixels) {
                inspectNeighbor(coordinateX + 1U, coordinateY);
            }
            if (coordinateY > 0U) {
                inspectNeighbor(coordinateX, coordinateY - 1U);
            }
            if (coordinateY + 1U < heightPixels) {
                inspectNeighbor(coordinateX, coordinateY + 1U);
            }
        }
        const auto componentSize = static_cast<std::uint32_t>(componentQueue.size());
        metrics.enclosedSkyPixelCount += componentSize;
        if (!(minimumBoundaryDepth < std::numeric_limits<float>::max() &&
              maximumBoundaryDepth > minimumBoundaryDepth * 2.0f)) {
            metrics.sameSurfaceEnclosedSkyPixelCount += componentSize;
        }
    }
    return metrics;
}

} // namespace derivean::application::test
