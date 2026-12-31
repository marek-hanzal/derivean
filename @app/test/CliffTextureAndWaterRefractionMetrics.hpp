// Metric analyzers for Issue #654 GPU regression checks: separates steep cliff/boulder flanks from flat meadows to
// quantify green vertical-stripe / Dalmatian blotch suppression and detects single-row/column water edge smear.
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

struct CliffAndBoulderChromaMetrics {
    std::uint32_t steepRockPixelCount = 0U;
    std::uint32_t flatGroundPixelCount = 0U;
    double steepGreenDominantFraction = 1.0;
    double flatGreenDominantFraction = 0.0;
    double steepDarkBlotchFraction = 1.0;
    double steepMeanRed = 0.0;
    double steepMeanGreen = 0.0;
    double steepMeanLuminance = 0.0;
    double steepLuminanceStandardDeviation = 0.0;
    double steepMeanFineGradient = 0.0;
};

struct WaterEdgeRefractionMetrics {
    double bottomSmearFraction = 1.0;
    double sideSmearFraction = 1.0;
    double bottomMaximumSeamSpike = 255.0;
    double sideMaximumSeamSpike = 255.0;
};

[[nodiscard]] inline CliffAndBoulderChromaMetrics analyzeCliffAndBoulderChroma(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    const std::vector<float>& deviceDepths, std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    CliffAndBoulderChromaMetrics metrics{};
    const std::size_t expectedPixels = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    if (resolvedSamples.size() != expectedPixels || deviceDepths.size() != expectedPixels) {
        return metrics;
    }

    std::uint32_t steepGreenCount = 0U;
    std::uint32_t flatGreenCount = 0U;
    double steepLuminanceSum = 0.0;
    double steepLuminanceSquaredSum = 0.0;
    double steepFineGradientSum = 0.0;
    std::uint32_t steepGradientPairCount = 0U;
    std::vector<double> steepLuminances;
    steepLuminances.reserve(expectedPixels / 4U);

    for (std::uint32_t row = 1U; row + 1U < heightPixels; ++row) {
        const auto* pixelRow = static_cast<const std::uint8_t*>(surface.pixels) + static_cast<int>(row) * surface.pitch;
        for (std::uint32_t column = 1U; column + 1U < widthPixels; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * widthPixels + column;
            const std::uint32_t channel = unpackResolvedChannelIdentifier(resolvedSamples[index]);
            if ((channel != 1U && channel != 6U) || deviceDepths[index] <= 1.0e-7f) {
                continue;
            }
            // ResolvedSurfaceSample normals are packed in local chart space (+Y = radial up).
            const float upwardCosine = unpackOctahedralNormalWord(resolvedSamples[index].word0[0]).y;
            const double red = static_cast<double>(pixelRow[column * 3U + 0U]);
            const double green = static_cast<double>(pixelRow[column * 3U + 1U]);
            const double blue = static_cast<double>(pixelRow[column * 3U + 2U]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            const bool greenDominant = (green > red * 1.06) && (green > blue * 1.15) && (green > 28.0);

            if (upwardCosine < 0.72f) {
                ++metrics.steepRockPixelCount;
                metrics.steepMeanRed += red;
                metrics.steepMeanGreen += green;
                steepLuminanceSum += luminance;
                steepLuminanceSquaredSum += luminance * luminance;
                steepLuminances.push_back(luminance);
                steepGreenCount += greenDominant ? 1U : 0U;
                const float centerDepth = deviceDepths[index];
                if (std::abs(deviceDepths[index + 1U] - centerDepth) <= centerDepth * 0.03f &&
                    std::abs(deviceDepths[index + widthPixels] - centerDepth) <= centerDepth * 0.03f) {
                    const double rightLuminance =
                        readSurfacePixelLuminance(surface, static_cast<int>(column + 1U), static_cast<int>(row));
                    const double downLuminance =
                        readSurfacePixelLuminance(surface, static_cast<int>(column), static_cast<int>(row + 1U));
                    steepFineGradientSum += std::abs(rightLuminance - luminance) + std::abs(downLuminance - luminance);
                    ++steepGradientPairCount;
                }
            } else if (upwardCosine > 0.94f) {
                ++metrics.flatGroundPixelCount;
                flatGreenCount += greenDominant ? 1U : 0U;
            }
        }
    }

    if (metrics.steepRockPixelCount > 0U) {
        const double denominator = static_cast<double>(metrics.steepRockPixelCount);
        metrics.steepMeanRed /= denominator;
        metrics.steepMeanGreen /= denominator;
        metrics.steepMeanLuminance = steepLuminanceSum / denominator;
        metrics.steepLuminanceStandardDeviation = std::sqrt(std::max(
            0.0, steepLuminanceSquaredSum / denominator - metrics.steepMeanLuminance * metrics.steepMeanLuminance));
        metrics.steepGreenDominantFraction = static_cast<double>(steepGreenCount) / denominator;
        metrics.steepMeanFineGradient =
            steepGradientPairCount > 0U ? (steepFineGradientSum / static_cast<double>(steepGradientPairCount)) : 0.0;
        std::uint32_t darkBlotchCount = 0U;
        const double darkCutoff = metrics.steepMeanLuminance * 0.30;
        for (const double sampleLuminance : steepLuminances) {
            darkBlotchCount += (metrics.steepMeanLuminance > 45.0 && sampleLuminance < darkCutoff) ? 1U : 0U;
        }
        metrics.steepDarkBlotchFraction = static_cast<double>(darkBlotchCount) / denominator;
    }
    if (metrics.flatGroundPixelCount > 0U) {
        metrics.flatGreenDominantFraction =
            static_cast<double>(flatGreenCount) / static_cast<double>(metrics.flatGroundPixelCount);
    }
    return metrics;
}

[[nodiscard]] inline WaterEdgeRefractionMetrics analyzeWaterScreenEdgeRefraction(const SDL_Surface& surface) noexcept {
    WaterEdgeRefractionMetrics metrics{};
    const int width = surface.w;
    const int height = surface.h;
    if (width < 64 || height < 64) {
        return metrics;
    }

    const int stripMargin = std::max(16, std::min(width, height) / 8);
    const auto analyzeBorderAxis = [&](int outerStart, int outerEnd, int innerStart, int innerEnd, bool horizontalRows,
                                       std::uint32_t& collapsedPairsInOut, std::uint32_t& totalPairsInOut,
                                       double& maximumSpikeInOut) {
        std::vector<double> lineMeans;
        lineMeans.reserve(static_cast<std::size_t>(outerEnd - outerStart));
        const double innerSpan = static_cast<double>(innerEnd - innerStart);
        for (int outer = outerStart; outer < outerEnd; ++outer) {
            double luminanceSum = 0.0;
            double pairDeltaSum = 0.0;
            for (int inner = innerStart; inner < innerEnd; ++inner) {
                const int pixelX = horizontalRows ? inner : outer;
                const int pixelY = horizontalRows ? outer : inner;
                const double currentLuminance = readSurfacePixelLuminance(surface, pixelX, pixelY);
                const double nextLuminance = readSurfacePixelLuminance(surface, horizontalRows ? pixelX : (pixelX + 1),
                                                                       horizontalRows ? (pixelY + 1) : pixelY);
                luminanceSum += currentLuminance;
                pairDeltaSum += std::abs(nextLuminance - currentLuminance);
            }
            lineMeans.push_back(luminanceSum / innerSpan);
            if (outer + 1 < outerEnd) {
                ++totalPairsInOut;
                collapsedPairsInOut += ((pairDeltaSum / innerSpan) < 0.12) ? 1U : 0U;
            }
        }
        for (std::size_t index = 2U; index + 2U < lineMeans.size(); ++index) {
            const double neighbor = 0.5 * (lineMeans[index - 2U] + lineMeans[index + 2U]);
            maximumSpikeInOut = std::max(maximumSpikeInOut, std::abs(lineMeans[index] - neighbor));
        }
    };

    std::uint32_t bottomCollapsed = 0U, bottomTotal = 0U;
    metrics.bottomMaximumSeamSpike = 0.0;
    analyzeBorderAxis(height - stripMargin - 2, height - 2, width / 5, (width * 4) / 5, true, bottomCollapsed,
                      bottomTotal, metrics.bottomMaximumSeamSpike);
    metrics.bottomSmearFraction =
        bottomTotal > 0U ? (static_cast<double>(bottomCollapsed) / static_cast<double>(bottomTotal)) : 1.0;

    std::uint32_t sideCollapsed = 0U, sideTotal = 0U;
    metrics.sideMaximumSeamSpike = 0.0;
    analyzeBorderAxis(2, 2 + stripMargin, (height * 55) / 100, height - 6, false, sideCollapsed, sideTotal,
                      metrics.sideMaximumSeamSpike);
    analyzeBorderAxis(width - stripMargin - 2, width - 2, (height * 55) / 100, height - 6, false, sideCollapsed,
                      sideTotal, metrics.sideMaximumSeamSpike);
    metrics.sideSmearFraction =
        sideTotal > 0U ? (static_cast<double>(sideCollapsed) / static_cast<double>(sideTotal)) : 1.0;
    return metrics;
}

} // namespace derivean::application::test
