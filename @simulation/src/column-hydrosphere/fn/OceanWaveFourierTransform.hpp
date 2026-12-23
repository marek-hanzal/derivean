#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <utility>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t oceanWaveGridResolution = 64U;
inline constexpr std::size_t oceanWaveGridMask = oceanWaveGridResolution - 1U;
inline constexpr std::size_t oceanWaveGridCellCount = oceanWaveGridResolution * oceanWaveGridResolution;
inline constexpr std::size_t oceanWaveScaleCount = 2U;

struct OceanWaveComplexSample {
    float realPart = 0.0f;
    float imaginaryPart = 0.0f;
};

using OceanWaveComplexGrid = std::array<OceanWaveComplexSample, oceanWaveGridCellCount>;

struct OceanWaveRadixTwoTables {
    std::array<std::uint8_t, oceanWaveGridResolution> bitReversedIndices{};
    std::array<OceanWaveComplexSample, oceanWaveGridResolution> stageTwiddleFactors{};
};

[[nodiscard]] inline const OceanWaveRadixTwoTables& getOceanWaveRadixTwoTables() noexcept {
    static const OceanWaveRadixTwoTables tables = []() {
        OceanWaveRadixTwoTables built{};
        for (std::size_t index = 0U; index < oceanWaveGridResolution; ++index) {
            std::size_t reversed = 0U;
            std::size_t shifted = index;
            for (std::size_t bitIndex = 0U; bitIndex < 6U; ++bitIndex) {
                reversed = (reversed << 1U) | (shifted & 1U);
                shifted >>= 1U;
            }
            built.bitReversedIndices[index] = static_cast<std::uint8_t>(reversed);
        }
        // Positive +2*pi*j/stageLength exponent implements the inverse discrete Fourier transform e^{+i k . x}.
        for (std::size_t halfStageLength = 1U; halfStageLength < oceanWaveGridResolution; halfStageLength <<= 1U) {
            const double angleStep = std::numbers::pi / static_cast<double>(halfStageLength);
            for (std::size_t butterflyOffset = 0U; butterflyOffset < halfStageLength; ++butterflyOffset) {
                const double angleRadians = angleStep * static_cast<double>(butterflyOffset);
                built.stageTwiddleFactors[halfStageLength + butterflyOffset] = OceanWaveComplexSample{
                    static_cast<float>(std::cos(angleRadians)),
                    static_cast<float>(std::sin(angleRadians)),
                };
            }
        }
        return built;
    }();
    return tables;
}

inline void transformSingleRowInverseFastFourier64(OceanWaveComplexSample* rowPointer,
                                                   const OceanWaveRadixTwoTables& tables) noexcept {
    for (std::size_t index = 0U; index < oceanWaveGridResolution; ++index) {
        const std::size_t reversedIndex = static_cast<std::size_t>(tables.bitReversedIndices[index]);
        if (index < reversedIndex) {
            std::swap(rowPointer[index], rowPointer[reversedIndex]);
        }
    }

    for (std::size_t halfStageLength = 1U; halfStageLength < oceanWaveGridResolution; halfStageLength <<= 1U) {
        const std::size_t stageLength = halfStageLength << 1U;
        const OceanWaveComplexSample* twiddleBase = tables.stageTwiddleFactors.data() + halfStageLength;
        for (std::size_t blockStart = 0U; blockStart < oceanWaveGridResolution; blockStart += stageLength) {
            for (std::size_t butterflyOffset = 0U; butterflyOffset < halfStageLength; ++butterflyOffset) {
                const OceanWaveComplexSample twiddle = twiddleBase[butterflyOffset];
                const std::size_t lowerIndex = blockStart + butterflyOffset;
                const std::size_t upperIndex = lowerIndex + halfStageLength;
                const OceanWaveComplexSample lowerValue = rowPointer[lowerIndex];
                const OceanWaveComplexSample upperValue = rowPointer[upperIndex];
                const float productReal =
                    upperValue.realPart * twiddle.realPart - upperValue.imaginaryPart * twiddle.imaginaryPart;
                const float productImaginary =
                    upperValue.realPart * twiddle.imaginaryPart + upperValue.imaginaryPart * twiddle.realPart;
                rowPointer[lowerIndex] = OceanWaveComplexSample{
                    lowerValue.realPart + productReal,
                    lowerValue.imaginaryPart + productImaginary,
                };
                rowPointer[upperIndex] = OceanWaveComplexSample{
                    lowerValue.realPart - productReal,
                    lowerValue.imaginaryPart - productImaginary,
                };
            }
        }
    }
}

// Evaluates the unnormalized two-dimensional inverse discrete Fourier transform on a 64x64 grid:
//   input[modeHorizontal * 64 + modeVertical] -> output[spatialVertical * 64 + spatialHorizontal].
inline void computeInverseFastFourierTransformTwoDimensional64(OceanWaveComplexGrid& complexGrid) noexcept {
    const OceanWaveRadixTwoTables& tables = getOceanWaveRadixTwoTables();
    for (std::size_t rowIndex = 0U; rowIndex < oceanWaveGridResolution; ++rowIndex) {
        transformSingleRowInverseFastFourier64(complexGrid.data() + rowIndex * oceanWaveGridResolution, tables);
    }
    for (std::size_t rowIndex = 0U; rowIndex < oceanWaveGridResolution; ++rowIndex) {
        for (std::size_t columnIndex = rowIndex + 1U; columnIndex < oceanWaveGridResolution; ++columnIndex) {
            std::swap(complexGrid[rowIndex * oceanWaveGridResolution + columnIndex],
                      complexGrid[columnIndex * oceanWaveGridResolution + rowIndex]);
        }
    }
    for (std::size_t rowIndex = 0U; rowIndex < oceanWaveGridResolution; ++rowIndex) {
        transformSingleRowInverseFastFourier64(complexGrid.data() + rowIndex * oceanWaveGridResolution, tables);
    }
}

[[nodiscard]] inline std::array<float, 4U> evaluateCatmullRomWeights(float fractionalPosition) noexcept {
    const float squared = fractionalPosition * fractionalPosition;
    const float cubed = squared * fractionalPosition;
    return std::array<float, 4U>{
        0.5f * (-fractionalPosition + 2.0f * squared - cubed),
        0.5f * (2.0f - 5.0f * squared + 3.0f * cubed),
        0.5f * (fractionalPosition + 4.0f * squared - 3.0f * cubed),
        0.5f * (-squared + cubed),
    };
}

[[nodiscard]] inline OceanWaveComplexSample interpolateCatmullRomRow(const OceanWaveComplexSample* rowPointer,
                                                                     const std::array<std::size_t, 4U>& columnIndices,
                                                                     const std::array<float, 4U>& weights) noexcept {
    const OceanWaveComplexSample sampleZero = rowPointer[columnIndices[0U]];
    const OceanWaveComplexSample sampleOne = rowPointer[columnIndices[1U]];
    const OceanWaveComplexSample sampleTwo = rowPointer[columnIndices[2U]];
    const OceanWaveComplexSample sampleThree = rowPointer[columnIndices[3U]];
    return OceanWaveComplexSample{
        weights[0U] * sampleZero.realPart + weights[1U] * sampleOne.realPart + weights[2U] * sampleTwo.realPart +
            weights[3U] * sampleThree.realPart,
        weights[0U] * sampleZero.imaginaryPart + weights[1U] * sampleOne.imaginaryPart +
            weights[2U] * sampleTwo.imaginaryPart + weights[3U] * sampleThree.imaginaryPart,
    };
}

// C^1-smooth periodic two-dimensional Catmull-Rom bicubic sampler eliminating bilinear normal creases across grid
// lines.
[[nodiscard]] inline OceanWaveComplexSample samplePeriodicCatmullRomComplexGrid(const OceanWaveComplexGrid& complexGrid,
                                                                                double horizontalCoordinateMeters,
                                                                                double verticalCoordinateMeters,
                                                                                double patchLengthMeters) noexcept {
    const double inversePatchLength = 1.0 / patchLengthMeters;
    const double normalizedHorizontal = horizontalCoordinateMeters * inversePatchLength;
    const double normalizedVertical = verticalCoordinateMeters * inversePatchLength;
    const double rawWrappedHorizontal = normalizedHorizontal - std::floor(normalizedHorizontal);
    const double rawWrappedVertical = normalizedVertical - std::floor(normalizedVertical);
    const double wrappedHorizontal = rawWrappedHorizontal >= 1.0 ? 0.0 : rawWrappedHorizontal;
    const double wrappedVertical = rawWrappedVertical >= 1.0 ? 0.0 : rawWrappedVertical;
    const double scaledHorizontal = wrappedHorizontal * static_cast<double>(oceanWaveGridResolution);
    const double scaledVertical = wrappedVertical * static_cast<double>(oceanWaveGridResolution);
    const std::size_t baseHorizontalIndex = static_cast<std::size_t>(scaledHorizontal);
    const std::size_t baseVerticalIndex = static_cast<std::size_t>(scaledVertical);
    const float horizontalFraction = static_cast<float>(scaledHorizontal - static_cast<double>(baseHorizontalIndex));
    const float verticalFraction = static_cast<float>(scaledVertical - static_cast<double>(baseVerticalIndex));

    const std::array<float, 4U> horizontalWeights = evaluateCatmullRomWeights(horizontalFraction);
    const std::array<float, 4U> verticalWeights = evaluateCatmullRomWeights(verticalFraction);
    const std::array<std::size_t, 4U> columnIndices{
        (baseHorizontalIndex + oceanWaveGridResolution - 1U) & oceanWaveGridMask,
        baseHorizontalIndex & oceanWaveGridMask,
        (baseHorizontalIndex + 1U) & oceanWaveGridMask,
        (baseHorizontalIndex + 2U) & oceanWaveGridMask,
    };

    const OceanWaveComplexSample* basePointer = complexGrid.data();
    const OceanWaveComplexSample rowZero = interpolateCatmullRomRow(
        basePointer +
            ((baseVerticalIndex + oceanWaveGridResolution - 1U) & oceanWaveGridMask) * oceanWaveGridResolution,
        columnIndices, horizontalWeights);
    const OceanWaveComplexSample rowOne =
        interpolateCatmullRomRow(basePointer + (baseVerticalIndex & oceanWaveGridMask) * oceanWaveGridResolution,
                                 columnIndices, horizontalWeights);
    const OceanWaveComplexSample rowTwo =
        interpolateCatmullRomRow(basePointer + ((baseVerticalIndex + 1U) & oceanWaveGridMask) * oceanWaveGridResolution,
                                 columnIndices, horizontalWeights);
    const OceanWaveComplexSample rowThree =
        interpolateCatmullRomRow(basePointer + ((baseVerticalIndex + 2U) & oceanWaveGridMask) * oceanWaveGridResolution,
                                 columnIndices, horizontalWeights);
    return OceanWaveComplexSample{
        verticalWeights[0U] * rowZero.realPart + verticalWeights[1U] * rowOne.realPart +
            verticalWeights[2U] * rowTwo.realPart + verticalWeights[3U] * rowThree.realPart,
        verticalWeights[0U] * rowZero.imaginaryPart + verticalWeights[1U] * rowOne.imaginaryPart +
            verticalWeights[2U] * rowTwo.imaginaryPart + verticalWeights[3U] * rowThree.imaginaryPart,
    };
}

} // namespace derivean::simulation::columnHydrosphere::detail
