#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"

#include "column-hydrosphere/fn/OceanWaveSpectralBasis.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectrumTileBuilder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>
#include <span>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

inline constexpr std::size_t oceanWavePatchCacheCapacity = 16U;
inline constexpr int windAngleQuantizationBinCount = 72;
inline constexpr double logPeakWavenumberBinWidth = 0.06;

struct QuantizedBinBlend {
    std::array<std::int32_t, 2U> binIndices{};
    std::array<double, 2U> blendWeights{};
    std::size_t activeCount = 0U;
};

[[nodiscard]] QuantizedBinBlend computeSmoothQuantizedBinBlend(double continuousCoordinate,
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

struct OceanWaveSynthesizedPatch {
    std::array<OceanWaveComplexGrid, oceanWaveScaleCount> spatialAnalyticGrids{};
    std::array<bool, oceanWaveScaleCount> scalePopulated{};
};

struct OceanWavePatchCacheEntry {
    bool valid = false;
    std::uint64_t accessStamp = 0U;
    OceanWavePatchCacheKey key{};
    OceanWaveSynthesizedPatch patch{};
};

} // namespace

struct OceanWaveThreadLocalWorkspace {
    PreparedOceanWaveSeedBasis seedBasis{};
    double cachedPeakWavenumber = -1.0;
    QuantizedBinBlend cachedPeakBlend{};
    std::uint64_t accessCounter = 0U;
    std::size_t lastUsedSlot = 0U;
    std::array<OceanWavePatchCacheEntry, oceanWavePatchCacheCapacity> patchEntries{};
};

namespace {

[[nodiscard]] const OceanWaveSynthesizedPatch& acquireCachedOceanWavePatch(OceanWaveThreadLocalWorkspace& workspace,
                                                                           const OceanWavePatchCacheKey& key) noexcept {
    OceanWavePatchCacheEntry& hotEntry = workspace.patchEntries[workspace.lastUsedSlot];
    if (hotEntry.valid && hotEntry.key == key) {
        hotEntry.accessStamp = ++workspace.accessCounter;
        return hotEntry.patch;
    }

    std::size_t victimSlot = 0U;
    std::uint64_t oldestStamp = UINT64_MAX;
    for (std::size_t slotIndex = 0U; slotIndex < oceanWavePatchCacheCapacity; ++slotIndex) {
        OceanWavePatchCacheEntry& entry = workspace.patchEntries[slotIndex];
        if (entry.valid && entry.key == key) {
            entry.accessStamp = ++workspace.accessCounter;
            workspace.lastUsedSlot = slotIndex;
            return entry.patch;
        }
        if (!entry.valid) {
            victimSlot = slotIndex;
            oldestStamp = 0U;
        } else if (entry.accessStamp < oldestStamp) {
            oldestStamp = entry.accessStamp;
            victimSlot = slotIndex;
        }
    }

    OceanWavePatchCacheEntry& target = workspace.patchEntries[victimSlot];
    const OceanWaveScaleGeometryTables& geometry = getOceanWaveScaleGeometryTables();
    const double quantizedPeakWavenumber =
        std::exp(static_cast<double>(key.peakWavenumberBin) * logPeakWavenumberBinWidth);
    const double inverseRootPeakWavenumber = 1.0 / std::sqrt(quantizedPeakWavenumber);
    const double quantizedWindAngleRadians =
        (2.0 * std::numbers::pi) *
        (static_cast<double>(key.windAngleBin) / static_cast<double>(windAngleQuantizationBinCount));
    const double windCosine = std::cos(quantizedWindAngleRadians);
    const double windSine = std::sin(quantizedWindAngleRadians);
    const std::size_t faceIndex = static_cast<std::size_t>(key.faceIndex);

    for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
        const std::size_t modeCount = geometry.activeModeCounts[scaleIndex];
        synthesizeSingleOceanWaveScaleGrid(
            std::span<const OceanWaveSpectralModeGeometry>(geometry.activeModes[scaleIndex].data(), modeCount),
            std::span<const OceanWaveComplexSample>(
                workspace.seedBasis.complexGaussianDraws[faceIndex][scaleIndex].data(), modeCount),
            inverseRootPeakWavenumber, windCosine, windSine, key.scaledElapsedTimeRootMeters,
            target.patch.spatialAnalyticGrids[scaleIndex], target.patch.scalePopulated[scaleIndex]);
    }
    target.valid = true;
    target.key = key;
    target.accessStamp = ++workspace.accessCounter;
    workspace.lastUsedSlot = victimSlot;
    return target.patch;
}

} // namespace

OceanWaveThreadLocalWorkspace& acquireThreadLocalOceanWaveWorkspace() noexcept {
    thread_local OceanWaveThreadLocalWorkspace* fastWorkspacePointer = nullptr;
    if (fastWorkspacePointer != nullptr) {
        return *fastWorkspacePointer;
    }
    thread_local std::unique_ptr<OceanWaveThreadLocalWorkspace> ownedWorkspace;
    ownedWorkspace = std::make_unique<OceanWaveThreadLocalWorkspace>();
    fastWorkspacePointer = ownedWorkspace.get();
    return *fastWorkspacePointer;
}

double evaluateHasselmannDirectionalSpreadingExponent(double frequencyRatio) noexcept {
    return computeHasselmannDirectionalSpreadingExponent(frequencyRatio);
}

double evaluateCosineSpreadingNormalization(double spreadingExponent) noexcept {
    return computeCosineSpreadingNormalization(spreadingExponent);
}

OceanWaveTwoScaleAnalyticSample evaluateTwoScaleDirectionalOceanWaveField(
    OceanWaveThreadLocalWorkspace& workspace, std::uint64_t planetSeed, const OceanWaveCubeFaceEvaluationSet& faceSet,
    double peakWavenumberRadiansPerMeter, double scaledElapsedTimeRootMeters, bool sampleSwellScale,
    bool sampleChopScale) noexcept {
    OceanWaveTwoScaleAnalyticSample result{};
    if (faceSet.activeFaceCount == 0U || (!sampleSwellScale && !sampleChopScale)) {
        return result;
    }
    ensurePreparedOceanWaveSeedBasis(workspace.seedBasis, planetSeed);
    if (workspace.cachedPeakWavenumber != peakWavenumberRadiansPerMeter) {
        workspace.cachedPeakWavenumber = peakWavenumberRadiansPerMeter;
        workspace.cachedPeakBlend = computeSmoothQuantizedBinBlend(
            std::log(std::max(peakWavenumberRadiansPerMeter, 1.0e-6)) / logPeakWavenumberBinWidth, 0);
    }
    const QuantizedBinBlend& peakBlend = workspace.cachedPeakBlend;
    constexpr double inverseWindAngleBinWidth =
        static_cast<double>(windAngleQuantizationBinCount) / (2.0 * std::numbers::pi);

    for (std::size_t faceSlot = 0U; faceSlot < faceSet.activeFaceCount; ++faceSlot) {
        const OceanWaveCubeFaceProjection& projection = faceSet.faces[faceSlot];
        const QuantizedBinBlend windBlend = computeSmoothQuantizedBinBlend(
            projection.windAngleRadians * inverseWindAngleBinWidth, windAngleQuantizationBinCount);
        for (std::size_t peakSlot = 0U; peakSlot < peakBlend.activeCount; ++peakSlot) {
            for (std::size_t windSlot = 0U; windSlot < windBlend.activeCount; ++windSlot) {
                const double combinedWeight =
                    projection.blendWeight * peakBlend.blendWeights[peakSlot] * windBlend.blendWeights[windSlot];
                const OceanWavePatchCacheKey cacheKey{
                    .planetSeed = planetSeed,
                    .scaledElapsedTimeRootMeters = scaledElapsedTimeRootMeters,
                    .peakWavenumberBin = peakBlend.binIndices[peakSlot],
                    .windAngleBin = windBlend.binIndices[windSlot],
                    .faceIndex = static_cast<std::uint8_t>(projection.faceIndex),
                };
                const OceanWaveSynthesizedPatch& patch = acquireCachedOceanWavePatch(workspace, cacheKey);
                if (sampleSwellScale && patch.scalePopulated[0U]) {
                    const OceanWaveComplexSample swellSample = samplePeriodicCatmullRomComplexGrid(
                        patch.spatialAnalyticGrids[0U], projection.horizontalCoordinateMeters,
                        projection.verticalCoordinateMeters, oceanWavePatchLengthsMeters[0U]);
                    result.swellElevationNormalized += combinedWeight * static_cast<double>(swellSample.realPart);
                    result.swellHilbertNormalized += combinedWeight * static_cast<double>(swellSample.imaginaryPart);
                }
                if (sampleChopScale && patch.scalePopulated[1U]) {
                    const OceanWaveComplexSample chopSample = samplePeriodicCatmullRomComplexGrid(
                        patch.spatialAnalyticGrids[1U], projection.horizontalCoordinateMeters,
                        projection.verticalCoordinateMeters, oceanWavePatchLengthsMeters[1U]);
                    result.chopElevationNormalized += combinedWeight * static_cast<double>(chopSample.realPart);
                    result.chopHilbertNormalized += combinedWeight * static_cast<double>(chopSample.imaginaryPart);
                }
            }
        }
    }
    return result;
}

} // namespace derivean::simulation::columnHydrosphere::detail
