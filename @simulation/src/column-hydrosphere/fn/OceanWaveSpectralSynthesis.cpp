#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"

#include "column-hydrosphere/fn/OceanWavePatchCacheInternal.hpp"
#include "column-hydrosphere/fn/OceanWaveSharedPatchCache.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectrumTileBuilder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

struct OceanWaveThreadLocalWorkspace {
    double cachedPeakWavenumber = -1.0;
    QuantizedBinBlend cachedPeakBlend{};
    std::uint64_t accessCounter = 0U;
    std::size_t lastUsedSlot = 0U;
    std::array<OceanWaveThreadLocalPatchEntry, oceanWaveThreadLocalPointerCacheCapacity> patchEntries{};
};

namespace {

[[nodiscard]] const OceanWaveSynthesizedPatch& acquireCachedOceanWavePatch(OceanWaveThreadLocalWorkspace& workspace,
                                                                           const OceanWavePatchCacheKey& key) noexcept {
    OceanWaveThreadLocalPatchEntry& hotEntry = workspace.patchEntries[workspace.lastUsedSlot];
    if (hotEntry.valid && hotEntry.key == key) {
        hotEntry.accessStamp = ++workspace.accessCounter;
        return *hotEntry.patch;
    }

    std::size_t victimSlot = 0U;
    std::uint64_t oldestStamp = std::numeric_limits<std::uint64_t>::max();
    for (std::size_t slotIndex = 0U; slotIndex < oceanWaveThreadLocalPointerCacheCapacity; ++slotIndex) {
        OceanWaveThreadLocalPatchEntry& entry = workspace.patchEntries[slotIndex];
        if (entry.valid && entry.key == key) {
            entry.accessStamp = ++workspace.accessCounter;
            workspace.lastUsedSlot = slotIndex;
            return *entry.patch;
        }
        if (!entry.valid) {
            victimSlot = slotIndex;
            oldestStamp = 0U;
        } else if (entry.accessStamp < oldestStamp) {
            oldestStamp = entry.accessStamp;
            victimSlot = slotIndex;
        }
    }

    OceanWaveThreadLocalPatchEntry& target = workspace.patchEntries[victimSlot];
    target.patch = acquireSharedOceanWaveSynthesizedPatch(key);
    target.valid = true;
    target.key = key;
    target.accessStamp = ++workspace.accessCounter;
    workspace.lastUsedSlot = victimSlot;
    return *target.patch;
}

template <typename PatchVisitor>
void visitBlendedOceanWaveFacePatches(OceanWaveThreadLocalWorkspace& workspace, std::uint64_t planetSeed,
                                      std::uint8_t faceIndex, double faceBlendWeight, double windAngleRadians,
                                      double peakWavenumberRadiansPerMeter, double scaledElapsedTimeRootMeters,
                                      PatchVisitor&& patchVisitor) noexcept {
    if (workspace.cachedPeakWavenumber != peakWavenumberRadiansPerMeter) {
        workspace.cachedPeakWavenumber = peakWavenumberRadiansPerMeter;
        workspace.cachedPeakBlend = computeSmoothQuantizedBinBlend(
            std::log(std::max(peakWavenumberRadiansPerMeter, 1.0e-6)) / logarithmicPeakWavenumberBinWidth, 0);
    }
    const QuantizedBinBlend& peakBlend = workspace.cachedPeakBlend;
    constexpr double inverseWindAngleBinWidth =
        static_cast<double>(windAngleQuantizationBinCount) / (2.0 * std::numbers::pi);
    const QuantizedBinBlend windBlend =
        computeSmoothQuantizedBinBlend(windAngleRadians * inverseWindAngleBinWidth, windAngleQuantizationBinCount);
    for (std::size_t peakSlot = 0U; peakSlot < peakBlend.activeCount; ++peakSlot) {
        for (std::size_t windSlot = 0U; windSlot < windBlend.activeCount; ++windSlot) {
            const double combinedWeight =
                faceBlendWeight * peakBlend.blendWeights[peakSlot] * windBlend.blendWeights[windSlot];
            const OceanWavePatchCacheKey cacheKey{
                .planetSeed = planetSeed,
                .scaledElapsedTimeRootMeters = scaledElapsedTimeRootMeters,
                .peakWavenumberBin = peakBlend.binIndices[peakSlot],
                .windAngleBin = windBlend.binIndices[windSlot],
                .faceIndex = faceIndex,
            };
            patchVisitor(acquireCachedOceanWavePatch(workspace, cacheKey), combinedWeight);
        }
    }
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
    for (std::size_t faceSlot = 0U; faceSlot < faceSet.activeFaceCount; ++faceSlot) {
        const OceanWaveCubeFaceProjection& projection = faceSet.faces[faceSlot];
        visitBlendedOceanWaveFacePatches(
            workspace, planetSeed, static_cast<std::uint8_t>(projection.faceIndex), projection.blendWeight,
            projection.windAngleRadians, peakWavenumberRadiansPerMeter, scaledElapsedTimeRootMeters,
            [&](const OceanWaveSynthesizedPatch& patch, double combinedWeight) noexcept {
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
            });
    }
    return result;
}

void synthesizeBlendedOceanWaveFaceGrids(OceanWaveThreadLocalWorkspace& workspace, std::uint64_t planetSeed,
                                         std::uint8_t faceIndex, double windAngleRadians,
                                         double peakWavenumberRadiansPerMeter, double scaledElapsedTimeRootMeters,
                                         bool includeSwellScale, bool includeChopScale,
                                         OceanWaveTwoScaleBlendedGrids& gridsOut) noexcept {
    gridsOut.scalePopulated = {false, false};
    if (faceIndex >= oceanWaveCubeFaceCount || (!includeSwellScale && !includeChopScale)) {
        return;
    }
    const std::array<bool, oceanWaveScaleCount> scaleRequested{includeSwellScale, includeChopScale};
    std::array<std::array<double, oceanWaveGridCellCount>, oceanWaveScaleCount> accumulatedReal{};
    std::array<std::array<double, oceanWaveGridCellCount>, oceanWaveScaleCount> accumulatedImaginary{};
    visitBlendedOceanWaveFacePatches(
        workspace, planetSeed, faceIndex, 1.0, windAngleRadians, peakWavenumberRadiansPerMeter,
        scaledElapsedTimeRootMeters, [&](const OceanWaveSynthesizedPatch& patch, double combinedWeight) noexcept {
            for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
                if (!scaleRequested[scaleIndex] || !patch.scalePopulated[scaleIndex]) {
                    continue;
                }
                gridsOut.scalePopulated[scaleIndex] = true;
                const OceanWaveComplexGrid& sourceGrid = patch.spatialAnalyticGrids[scaleIndex];
                auto& realAccumulator = accumulatedReal[scaleIndex];
                auto& imaginaryAccumulator = accumulatedImaginary[scaleIndex];
                for (std::size_t cellIndex = 0U; cellIndex < oceanWaveGridCellCount; ++cellIndex) {
                    realAccumulator[cellIndex] += combinedWeight * static_cast<double>(sourceGrid[cellIndex].realPart);
                    imaginaryAccumulator[cellIndex] +=
                        combinedWeight * static_cast<double>(sourceGrid[cellIndex].imaginaryPart);
                }
            }
        });
    for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
        if (!gridsOut.scalePopulated[scaleIndex]) {
            continue;
        }
        OceanWaveComplexGrid& destinationGrid = gridsOut.spatialAnalyticGrids[scaleIndex];
        for (std::size_t cellIndex = 0U; cellIndex < oceanWaveGridCellCount; ++cellIndex) {
            destinationGrid[cellIndex] = OceanWaveComplexSample{
                static_cast<float>(accumulatedReal[scaleIndex][cellIndex]),
                static_cast<float>(accumulatedImaginary[scaleIndex][cellIndex]),
            };
        }
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
