#pragma once

#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "math/fn/Smoothstep.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t oceanWaveThreadLocalPointerCacheCapacity = 8U;
inline constexpr std::size_t oceanWaveSharedPatchCacheCapacity = 64U;
inline constexpr std::size_t oceanWaveSharedModalSpectrumCacheCapacity = 32U;
inline constexpr std::size_t oceanWaveSharedSeedBasisCacheCapacity = 4U;
inline constexpr int windAngleQuantizationBinCount = 72;
inline constexpr double logarithmicPeakWavenumberBinWidth = 0.06;

struct QuantizedBinBlend {
    std::array<std::int32_t, 2U> binIndices{};
    std::array<double, 2U> blendWeights{};
    std::size_t activeCount = 0U;
};

[[nodiscard]] inline QuantizedBinBlend computeSmoothQuantizedBinBlend(double continuousCoordinate,
                                                                      int periodicBinCount) noexcept {
    const double floorCoordinate = std::floor(continuousCoordinate);
    const double fraction = continuousCoordinate - floorCoordinate;
    const auto wrapIndex = [periodicBinCount](std::int32_t rawIndex) noexcept -> std::int32_t {
        if (periodicBinCount <= 0) {
            return rawIndex;
        }
        const std::int32_t modulo = rawIndex % periodicBinCount;
        return modulo < 0 ? (modulo + periodicBinCount) : modulo;
    };
    const std::int32_t lowerBin = wrapIndex(static_cast<std::int32_t>(floorCoordinate));
    const std::int32_t upperBin = wrapIndex(static_cast<std::int32_t>(floorCoordinate) + 1);
    const double upperWeight = math::evaluateSmoothStep(0.35, 0.65, fraction);
    if (upperWeight <= 0.0) {
        return QuantizedBinBlend{{lowerBin, lowerBin}, {1.0, 0.0}, 1U};
    }
    if (upperWeight >= 1.0) {
        return QuantizedBinBlend{{upperBin, upperBin}, {1.0, 0.0}, 1U};
    }
    return QuantizedBinBlend{{lowerBin, upperBin}, {1.0 - upperWeight, upperWeight}, 2U};
}

struct OceanWavePatchCacheKey {
    std::uint64_t planetSeed = 0U;
    double scaledElapsedTimeRootMeters = 0.0;
    std::int32_t peakWavenumberBin = 0;
    std::int32_t windAngleBin = 0;
    std::uint8_t faceIndex = 0U;

    [[nodiscard]] bool operator==(const OceanWavePatchCacheKey&) const noexcept = default;
};

struct OceanWaveModalSpectrumKey {
    std::uint64_t planetSeed = 0U;
    std::int32_t peakWavenumberBin = 0;
    std::int32_t windAngleBin = 0;
    std::uint8_t faceIndex = 0U;

    [[nodiscard]] bool operator==(const OceanWaveModalSpectrumKey&) const noexcept = default;
};

struct OceanWaveActiveModalEntry {
    std::uint16_t gridFlatIndex = 0U;
    float rootWavenumber = 0.0f;
    double baseReal = 0.0;
    double baseImaginary = 0.0;
};

struct OceanWavePreparedModalSpectrum {
    std::array<std::vector<OceanWaveActiveModalEntry>, oceanWaveScaleCount> activeModes{};
    std::array<float, oceanWaveScaleCount> normalizationScales{};
    std::array<bool, oceanWaveScaleCount> scalePopulated{};
};

struct OceanWaveSynthesizedPatch {
    std::array<OceanWaveComplexGrid, oceanWaveScaleCount> spatialAnalyticGrids{};
    std::array<bool, oceanWaveScaleCount> scalePopulated{};
};

struct OceanWaveThreadLocalPatchEntry {
    bool valid = false;
    std::uint64_t accessStamp = 0U;
    OceanWavePatchCacheKey key{};
    std::shared_ptr<const OceanWaveSynthesizedPatch> patch{};
};

} // namespace derivean::simulation::columnHydrosphere::detail
