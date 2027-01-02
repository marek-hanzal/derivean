#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include "surface-flow-patch/fn/InspectSeamFluxHistoryPage.hpp"

#include <cstddef>
#include <cstdint>
#include <format>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::validateAppendViewBatch(
    std::span<const SurfaceFlowSeamFluxView> fluxViews) const {
    const std::uint64_t committedLast = lastCanonicalSubstep();
    std::uint64_t simulatedLast = committedLast;
    std::uint64_t simulatedLogicalCount = logicalSubstepCount_;

    for (std::size_t viewIndex = 0U; viewIndex < fluxViews.size(); ++viewIndex) {
        const SurfaceFlowSeamFluxView& fluxView = fluxViews[viewIndex];
        if (fluxView.canonicalSubstepIndex == 0U || fluxView.edgeSlotCount == 0U) {
            return std::unexpected("Surface-flow seam flux view requires positive substep and edgeSlotCount");
        }
        bool effectiveExplicitZero = fluxView.isExplicitZero;
        if (!effectiveExplicitZero) {
            const auto allZero = validateSeamFluxArrayDimensionsAndValues(
                fluxView.canonicalSubstepIndex, fluxView.edgeSlotCount, fluxView.edgeVolumeFluxesCubicMeters,
                fluxView.edgeMassFluxesKilograms, fluxView.edgeBulkEnthalpyFluxesJoules,
                fluxView.edgeSkinEnthalpyFluxesJoules, "");
            if (!allZero) {
                return std::unexpected(allZero.error());
            }
            effectiveExplicitZero = *allZero;
        }

        if (!empty() && fluxView.canonicalSubstepIndex <= committedLast) {
            if (effectiveExplicitZero) {
                if (auto verified = verifyExistingZeroInterval(fluxView.canonicalSubstepIndex,
                                                               fluxView.canonicalSubstepIndex, fluxView.edgeSlotCount);
                    !verified) {
                    return verified;
                }
                continue;
            }
            const SurfaceFlowSeamFluxView existing = findSubstep(fluxView.canonicalSubstepIndex);
            if (existing.valid()) {
                if (areSeamFluxViewsEqual(existing, fluxView)) {
                    continue;
                }
                return std::unexpected(std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                                   fluxView.canonicalSubstepIndex));
            }
            return std::unexpected(std::format(
                "Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                fluxView.canonicalSubstepIndex, committedLast));
        }

        if (fluxView.canonicalSubstepIndex <= simulatedLast) {
            bool matchedEarlierInBatch = false;
            for (std::size_t earlierIndex = 0U; earlierIndex < viewIndex; ++earlierIndex) {
                const SurfaceFlowSeamFluxView& earlierView = fluxViews[earlierIndex];
                if (earlierView.canonicalSubstepIndex != fluxView.canonicalSubstepIndex) {
                    continue;
                }
                matchedEarlierInBatch = true;
                SurfaceFlowSeamFluxView normalizedEarlier = earlierView;
                if (!normalizedEarlier.isExplicitZero) {
                    bool earlierAllZero = true;
                    static_cast<void>(checkSeamFluxValuesFiniteAndDetectAllZero(
                        normalizedEarlier.edgeVolumeFluxesCubicMeters, earlierAllZero));
                    static_cast<void>(checkSeamFluxValuesFiniteAndDetectAllZero(
                        normalizedEarlier.edgeMassFluxesKilograms, earlierAllZero));
                    static_cast<void>(checkSeamFluxValuesFiniteAndDetectAllZero(
                        normalizedEarlier.edgeBulkEnthalpyFluxesJoules, earlierAllZero));
                    static_cast<void>(checkSeamFluxValuesFiniteAndDetectAllZero(
                        normalizedEarlier.edgeSkinEnthalpyFluxesJoules, earlierAllZero));
                    normalizedEarlier.isExplicitZero = earlierAllZero;
                }
                SurfaceFlowSeamFluxView normalizedCurrent = fluxView;
                normalizedCurrent.isExplicitZero = effectiveExplicitZero;
                if (!areSeamFluxViewsEqual(normalizedEarlier, normalizedCurrent)) {
                    return std::unexpected(
                        std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                    fluxView.canonicalSubstepIndex));
                }
                break;
            }
            if (!matchedEarlierInBatch) {
                return std::unexpected(std::format(
                    "Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                    fluxView.canonicalSubstepIndex, simulatedLast));
            }
            continue;
        }

        simulatedLast = fluxView.canonicalSubstepIndex;
        ++simulatedLogicalCount;
        if (simulatedLogicalCount > maximumRecordCount_) {
            return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
        }
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
