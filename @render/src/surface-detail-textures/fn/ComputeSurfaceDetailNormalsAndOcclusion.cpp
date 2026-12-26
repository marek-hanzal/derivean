#include "surface-detail-textures/fn/ComputeSurfaceDetailNormalsAndOcclusion.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>

namespace derivean::render::world {
namespace {

struct HorizonDirectionStep {
    int offsetX = 0;
    int offsetY = 0;
    float inverseDistance = 1.0f;
};

[[nodiscard]] std::vector<float> normalizeReliefHeights(const SurfaceDetailHeightField& field) {
    const std::size_t texelCount = field.heightValues.size();
    std::vector<float> normalized(texelCount, 0.0f);
    if (field.preserveAbsoluteHeightRange) {
        for (std::size_t index = 0U; index < texelCount; ++index) {
            normalized[index] = std::clamp(field.heightValues[index], 0.0f, 1.0f);
        }
        return normalized;
    }

    auto [minimumIterator, maximumIterator] = std::minmax_element(field.heightValues.begin(), field.heightValues.end());
    const float minimumValue = *minimumIterator;
    const float maximumValue = *maximumIterator;
    const float fullSpan = std::max(maximumValue - minimumValue, 1.0e-5f);

    constexpr std::size_t histogramBinCount = 256U;
    std::array<std::uint32_t, histogramBinCount> histogram{};
    const float inverseSpan = static_cast<float>(histogramBinCount - 1U) / fullSpan;
    for (float heightSample : field.heightValues) {
        const std::size_t binIndex =
            std::min(static_cast<std::size_t>((heightSample - minimumValue) * inverseSpan), histogramBinCount - 1U);
        ++histogram[binIndex];
    }

    const std::uint32_t lowThreshold = static_cast<std::uint32_t>(texelCount / 333U);
    const std::uint32_t highThreshold = static_cast<std::uint32_t>(texelCount) - lowThreshold;
    std::uint32_t cumulativeCount = 0U;
    std::size_t lowBin = 0U;
    std::size_t highBin = histogramBinCount - 1U;
    bool foundLowBin = false;
    for (std::size_t binIndex = 0U; binIndex < histogramBinCount; ++binIndex) {
        cumulativeCount += histogram[binIndex];
        if (!foundLowBin && cumulativeCount >= lowThreshold) {
            lowBin = binIndex;
            foundLowBin = true;
        }
        if (cumulativeCount >= highThreshold) {
            highBin = binIndex;
            break;
        }
    }

    const float binScale = fullSpan / static_cast<float>(histogramBinCount - 1U);
    const float lowValue = minimumValue + static_cast<float>(lowBin) * binScale;
    const float highValue = minimumValue + static_cast<float>(highBin) * binScale;
    const float inversePercentileSpan = 1.0f / std::max(highValue - lowValue, 1.0e-5f);
    for (std::size_t index = 0U; index < texelCount; ++index) {
        normalized[index] = std::clamp((field.heightValues[index] - lowValue) * inversePercentileSpan, 0.0f, 1.0f);
    }
    return normalized;
}

[[nodiscard]] float computeMeanValue(std::span<const float> values) noexcept {
    double sum = 0.0;
    for (float sample : values) {
        sum += static_cast<double>(sample);
    }
    return static_cast<float>(sum / static_cast<double>(std::max<std::size_t>(values.size(), 1U)));
}

[[nodiscard]] std::array<std::array<HorizonDirectionStep, 10U>, 8U> buildHorizonDirectionTable() noexcept {
    constexpr std::array<std::array<int, 2U>, 8U> compassDirections{{
        {1, 0},
        {-1, 0},
        {0, 1},
        {0, -1},
        {1, 1},
        {-1, -1},
        {1, -1},
        {-1, 1},
    }};
    constexpr std::array<int, 10U> sampleRadii{1, 2, 3, 4, 6, 8, 11, 15, 20, 26};
    std::array<std::array<HorizonDirectionStep, 10U>, 8U> table{};
    for (std::size_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
        const int unitX = compassDirections[directionIndex][0U];
        const int unitY = compassDirections[directionIndex][1U];
        const float stepLengthScale = (unitX != 0 && unitY != 0) ? 1.41421356f : 1.0f;
        for (std::size_t radiusIndex = 0U; radiusIndex < 10U; ++radiusIndex) {
            const int radius = sampleRadii[radiusIndex];
            table[directionIndex][radiusIndex] = HorizonDirectionStep{
                unitX * radius,
                unitY * radius,
                1.0f / (static_cast<float>(radius) * stepLengthScale),
            };
        }
    }
    return table;
}

} // namespace

std::vector<BakedSurfaceDetailTexel> computeSurfaceDetailBaseTexels(const SurfaceDetailHeightField& field,
                                                                    std::uint32_t widthTexels,
                                                                    std::uint32_t heightTexels) {
    const std::vector<float> normalizedHeights = normalizeReliefHeights(field);
    const float albedoMeanBias = computeMeanValue(field.albedoModulationValues) - surfaceDetailNeutralModulation;
    const auto horizonTable = buildHorizonDirectionTable();
    constexpr std::array<float, 8U> directionUnitX{1.0f,        -1.0f,        0.0f,        0.0f,
                                                   0.70710678f, -0.70710678f, 0.70710678f, -0.70710678f};
    constexpr std::array<float, 8U> directionUnitY{0.0f,        0.0f,         1.0f,         -1.0f,
                                                   0.70710678f, -0.70710678f, -0.70710678f, 0.70710678f};

    const std::uint32_t maskX = widthTexels - 1U;
    const std::uint32_t maskY = heightTexels - 1U;
    std::vector<BakedSurfaceDetailTexel> baseTexels(static_cast<std::size_t>(widthTexels) * heightTexels);

    const auto sampleHeightAt = [&](int sampleX, int sampleY) noexcept {
        const std::uint32_t wrappedX = static_cast<std::uint32_t>(sampleX) & maskX;
        const std::uint32_t wrappedY = static_cast<std::uint32_t>(sampleY) & maskY;
        return normalizedHeights[static_cast<std::size_t>(wrappedY) * widthTexels + wrappedX];
    };

    for (std::uint32_t rowY = 0U; rowY < heightTexels; ++rowY) {
        const int integerY = static_cast<int>(rowY);
        for (std::uint32_t columnX = 0U; columnX < widthTexels; ++columnX) {
            const int integerX = static_cast<int>(columnX);
            const std::size_t texelIndex = static_cast<std::size_t>(rowY) * widthTexels + columnX;
            const float centerHeight = normalizedHeights[texelIndex];

            const float topLeft = sampleHeightAt(integerX - 1, integerY - 1);
            const float topMiddle = sampleHeightAt(integerX, integerY - 1);
            const float topRight = sampleHeightAt(integerX + 1, integerY - 1);
            const float middleLeft = sampleHeightAt(integerX - 1, integerY);
            const float middleRight = sampleHeightAt(integerX + 1, integerY);
            const float bottomLeft = sampleHeightAt(integerX - 1, integerY + 1);
            const float bottomMiddle = sampleHeightAt(integerX, integerY + 1);
            const float bottomRight = sampleHeightAt(integerX + 1, integerY + 1);

            const float derivativeX = ((3.0f * topRight + 10.0f * middleRight + 3.0f * bottomRight) -
                                       (3.0f * topLeft + 10.0f * middleLeft + 3.0f * bottomLeft)) *
                                      (1.0f / 32.0f);
            const float derivativeY = ((3.0f * bottomLeft + 10.0f * bottomMiddle + 3.0f * bottomRight) -
                                       (3.0f * topLeft + 10.0f * topMiddle + 3.0f * topRight)) *
                                      (1.0f / 32.0f);

            const float scaledSlopeX = -derivativeX * field.normalReliefSlopeScale;
            const float scaledSlopeY = -derivativeY * field.normalReliefSlopeScale;
            const float inverseNormalLength =
                1.0f / std::sqrt(scaledSlopeX * scaledSlopeX + scaledSlopeY * scaledSlopeY + 1.0f);

            const float meanRingOne =
                (topLeft + topMiddle + topRight + middleLeft + middleRight + bottomLeft + bottomMiddle + bottomRight) *
                0.125f;
            const float meanRingThree =
                (sampleHeightAt(integerX - 3, integerY) + sampleHeightAt(integerX + 3, integerY) +
                 sampleHeightAt(integerX, integerY - 3) + sampleHeightAt(integerX, integerY + 3) +
                 sampleHeightAt(integerX - 2, integerY - 2) + sampleHeightAt(integerX + 2, integerY - 2) +
                 sampleHeightAt(integerX - 2, integerY + 2) + sampleHeightAt(integerX + 2, integerY + 2)) *
                0.125f;
            const float convexity = (centerHeight - meanRingOne) * 0.58f + (centerHeight - meanRingThree) * 0.42f;
            const float ridgeGate = smoothstepRange(-0.012f, 0.012f, convexity);
            const float edgeWear = std::clamp(std::max(0.0f, convexity) * field.curvatureEdgeWearScale +
                                                  field.extraEdgeWearValues[texelIndex] * ridgeGate,
                                              0.0f, 1.0f);

            float visibilitySum = 0.0f;
            for (std::size_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
                const float rawTangentSlope =
                    (derivativeX * directionUnitX[directionIndex] + derivativeY * directionUnitY[directionIndex]) *
                    field.horizonHeightScaleTexels;
                const float dampedTangentSlope = std::clamp(rawTangentSlope * 0.50f, -1.6f, 1.6f);
                float maximumHorizonSlope = dampedTangentSlope;
                for (const HorizonDirectionStep& step : horizonTable[directionIndex]) {
                    const float neighborHeight = sampleHeightAt(integerX + step.offsetX, integerY + step.offsetY);
                    const float candidateSlope =
                        (neighborHeight - centerHeight) * field.horizonHeightScaleTexels * step.inverseDistance;
                    maximumHorizonSlope = std::max(maximumHorizonSlope, candidateSlope);
                }
                const float excessSlope = std::max(0.0f, maximumHorizonSlope - dampedTangentSlope);
                const float denominator = (1.0f + maximumHorizonSlope * maximumHorizonSlope) *
                                          (1.0f + dampedTangentSlope * dampedTangentSlope);
                visibilitySum += 1.0f - (excessSlope * excessSlope) / denominator;
            }
            const float combinedOcclusion = visibilitySum * 0.125f * field.extraCreviceOcclusionValues[texelIndex];

            BakedSurfaceDetailTexel texel{};
            texel.normalX = scaledSlopeX * inverseNormalLength;
            texel.normalY = scaledSlopeY * inverseNormalLength;
            texel.normalZ = inverseNormalLength;
            texel.height = centerHeight;
            texel.cavityOcclusion =
                std::clamp(combinedOcclusion, surfaceDetailCavityOcclusionMinimum, surfaceDetailCavityOcclusionMaximum);
            texel.albedoModulation = std::clamp(field.albedoModulationValues[texelIndex] - albedoMeanBias, 0.0f, 1.0f);
            texel.roughnessOffset = std::clamp(field.roughnessOffsetValues[texelIndex], 0.0f, 1.0f);
            texel.toksvigVariance = 0.0f;
            texel.edgeWear = edgeWear;
            baseTexels[texelIndex] = texel;
        }
    }
    return baseTexels;
}

} // namespace derivean::render::world
