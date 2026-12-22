#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include "surface-flow-patch/fn/InspectSeamFluxHistoryPage.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <span>
#include <string_view>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] bool checkFiniteAndDetectAllZero(std::span<const double> values, bool& allZeroInOut) noexcept {
    for (const double value : values) {
        if (!std::isfinite(value)) {
            return false;
        }
        if (value != 0.0) {
            allZeroInOut = false;
        }
    }
    return true;
}

[[nodiscard]] std::expected<bool, std::string> validateSeamFluxArrays(
    std::uint64_t canonicalSubstepIndex, std::size_t expectedSlotCount, std::span<const double> volumeFluxes,
    std::span<const double> massFluxes, std::span<const double> bulkEnthalpyFluxes,
    std::span<const double> skinEnthalpyFluxes, std::string_view labelSuffix) {
    if (expectedSlotCount == 0U || volumeFluxes.size() != expectedSlotCount || massFluxes.size() != expectedSlotCount ||
        bulkEnthalpyFluxes.size() != expectedSlotCount || skinEnthalpyFluxes.size() != expectedSlotCount) {
        return std::unexpected(std::format("Malformed surface-flow seam flux{} arrays at canonical substep {}",
                                           labelSuffix, canonicalSubstepIndex));
    }
    bool allZero = true;
    if (!checkFiniteAndDetectAllZero(volumeFluxes, allZero) || !checkFiniteAndDetectAllZero(massFluxes, allZero) ||
        !checkFiniteAndDetectAllZero(bulkEnthalpyFluxes, allZero) ||
        !checkFiniteAndDetectAllZero(skinEnthalpyFluxes, allZero)) {
        return std::unexpected(std::format("Non-finite surface-flow seam flux{} value at canonical substep {}",
                                           labelSuffix, canonicalSubstepIndex));
    }
    return allZero;
}

} // namespace

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendChecked(const SurfaceFlowSeamFluxRecord& record) {
    if (record.canonicalSubstepIndex == 0U) {
        return std::unexpected("Surface-flow seam flux record requires positive canonicalSubstepIndex");
    }
    if (record.isExplicitZero) {
        const std::uint32_t slotCount = record.edgeSlotCount > 0U
                                            ? record.edgeSlotCount
                                            : static_cast<std::uint32_t>(record.edgeVolumeFluxesCubicMeters.size());
        if (slotCount == 0U) {
            return std::unexpected("Explicit-zero surface-flow seam flux record requires positive edgeSlotCount");
        }
        bool allZero = true;
        for (const auto& array : {std::span<const double>(record.edgeVolumeFluxesCubicMeters),
                                  std::span<const double>(record.edgeMassFluxesKilograms),
                                  std::span<const double>(record.edgeBulkEnthalpyFluxesJoules),
                                  std::span<const double>(record.edgeSkinEnthalpyFluxesJoules)}) {
            if (!array.empty() && (array.size() != slotCount || !checkFiniteAndDetectAllZero(array, allZero))) {
                return std::unexpected("Invalid payload on explicit-zero surface-flow seam flux record");
            }
        }
        if (!allZero) {
            return std::unexpected("Nonzero payload tagged as explicit-zero surface-flow seam flux record");
        }
        return appendZeroIntervalChecked(record.canonicalSubstepIndex, record.canonicalSubstepIndex, slotCount);
    }

    const std::size_t slotCount = record.edgeVolumeFluxesCubicMeters.size();
    if (record.edgeSlotCount > 0U && record.edgeSlotCount != slotCount) {
        return std::unexpected(std::format("Malformed surface-flow seam flux record arrays at canonical substep {}",
                                           record.canonicalSubstepIndex));
    }
    const auto allZero = validateSeamFluxArrays(
        record.canonicalSubstepIndex, slotCount, record.edgeVolumeFluxesCubicMeters, record.edgeMassFluxesKilograms,
        record.edgeBulkEnthalpyFluxesJoules, record.edgeSkinEnthalpyFluxesJoules, " record");
    if (!allZero) {
        return std::unexpected(allZero.error());
    }
    if (*allZero) {
        return appendZeroIntervalChecked(record.canonicalSubstepIndex, record.canonicalSubstepIndex,
                                         static_cast<std::uint32_t>(slotCount));
    }
    return appendViewChecked(SurfaceFlowSeamFluxView{
        .canonicalSubstepIndex = record.canonicalSubstepIndex,
        .edgeSlotCount = static_cast<std::uint32_t>(slotCount),
        .isExplicitZero = false,
        .edgeVolumeFluxesCubicMeters = record.edgeVolumeFluxesCubicMeters,
        .edgeMassFluxesKilograms = record.edgeMassFluxesKilograms,
        .edgeBulkEnthalpyFluxesJoules = record.edgeBulkEnthalpyFluxesJoules,
        .edgeSkinEnthalpyFluxesJoules = record.edgeSkinEnthalpyFluxesJoules,
    });
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendViewChecked(
    const SurfaceFlowSeamFluxView& fluxView) {
    if (fluxView.canonicalSubstepIndex == 0U || fluxView.edgeSlotCount == 0U) {
        return std::unexpected("Surface-flow seam flux view requires positive substep and edgeSlotCount");
    }
    if (fluxView.isExplicitZero) {
        return appendZeroIntervalChecked(fluxView.canonicalSubstepIndex, fluxView.canonicalSubstepIndex,
                                         fluxView.edgeSlotCount);
    }
    const std::size_t slotCount = fluxView.edgeSlotCount;
    const auto allZero =
        validateSeamFluxArrays(fluxView.canonicalSubstepIndex, slotCount, fluxView.edgeVolumeFluxesCubicMeters,
                               fluxView.edgeMassFluxesKilograms, fluxView.edgeBulkEnthalpyFluxesJoules,
                               fluxView.edgeSkinEnthalpyFluxesJoules, "");
    if (!allZero) {
        return std::unexpected(allZero.error());
    }
    if (*allZero) {
        return appendZeroIntervalChecked(fluxView.canonicalSubstepIndex, fluxView.canonicalSubstepIndex,
                                         fluxView.edgeSlotCount);
    }

    const std::uint64_t currentLast = lastCanonicalSubstep();
    if (!empty() && fluxView.canonicalSubstepIndex <= currentLast) {
        const SurfaceFlowSeamFluxView existing = findSubstep(fluxView.canonicalSubstepIndex);
        if (existing.valid()) {
            if (areSeamFluxViewsEqual(existing, fluxView)) {
                return {};
            }
            return std::unexpected(std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                               fluxView.canonicalSubstepIndex));
        }
        return std::unexpected(
            std::format("Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                        fluxView.canonicalSubstepIndex, currentLast));
    }

    if (logicalSubstepCount_ + 1U > maximumRecordCount_) {
        return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
    }

    SeamFluxHistoryPage& tailPage = ensureWritableTailPage();
    const auto payloadOffset = static_cast<std::uint32_t>(tailPage.payloadDoubles.size());
    tailPage.payloadDoubles.reserve(tailPage.payloadDoubles.size() + 4U * slotCount);
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeVolumeFluxesCubicMeters.begin(),
                                   fluxView.edgeVolumeFluxesCubicMeters.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeMassFluxesKilograms.begin(),
                                   fluxView.edgeMassFluxesKilograms.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeBulkEnthalpyFluxesJoules.begin(),
                                   fluxView.edgeBulkEnthalpyFluxesJoules.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeSkinEnthalpyFluxesJoules.begin(),
                                   fluxView.edgeSkinEnthalpyFluxesJoules.end());
    if (tailPage.entries.empty()) {
        tailPage.firstCanonicalSubstepIndex = fluxView.canonicalSubstepIndex;
    }
    tailPage.entries.push_back(SeamFluxHistoryEntry{
        .firstCanonicalSubstepIndex = fluxView.canonicalSubstepIndex,
        .lastCanonicalSubstepIndex = fluxView.canonicalSubstepIndex,
        .edgeSlotCount = fluxView.edgeSlotCount,
        .payloadDoubleOffset = payloadOffset,
        .isExplicitZero = false,
    });
    tailPage.lastCanonicalSubstepIndex = fluxView.canonicalSubstepIndex;
    ++tailPage.logicalSubstepCount;
    ++logicalSubstepCount_;
    sealActiveTailPageIfFull();
    return {};
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendZeroIntervalChecked(
    std::uint64_t firstCanonicalSubstepIndex, std::uint64_t lastCanonicalSubstepIndex, std::uint32_t edgeSlotCount) {
    if (firstCanonicalSubstepIndex == 0U || lastCanonicalSubstepIndex < firstCanonicalSubstepIndex ||
        edgeSlotCount == 0U) {
        return std::unexpected("Invalid explicit-zero surface-flow seam interval");
    }
    const std::uint64_t currentLast = lastCanonicalSubstep();
    if (!empty() && firstCanonicalSubstepIndex <= currentLast) {
        const std::uint64_t overlapEnd = std::min(lastCanonicalSubstepIndex, currentLast);
        if (auto verified = verifyExistingZeroInterval(firstCanonicalSubstepIndex, overlapEnd, edgeSlotCount);
            !verified) {
            return verified;
        }
        if (lastCanonicalSubstepIndex <= currentLast) {
            return {};
        }
        firstCanonicalSubstepIndex = currentLast + 1U;
    }

    const std::uint64_t addedCount = lastCanonicalSubstepIndex - firstCanonicalSubstepIndex + 1U;
    if (logicalSubstepCount_ + addedCount > maximumRecordCount_) {
        return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
    }

    // Coalesce contiguous explicit-zero runs in the exclusive writable tail page (never mutating sealed pages or
    // bridging interior gaps).
    if (activeTailPage_ && !activeTailPage_->entries.empty()) {
        SeamFluxHistoryEntry& tailEntry = activeTailPage_->entries.back();
        if (tailEntry.isExplicitZero && tailEntry.edgeSlotCount == edgeSlotCount &&
            tailEntry.lastCanonicalSubstepIndex + 1U == firstCanonicalSubstepIndex) {
            tailEntry.lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
            activeTailPage_->lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
            activeTailPage_->logicalSubstepCount += addedCount;
            logicalSubstepCount_ += addedCount;
            return {};
        }
    }

    SeamFluxHistoryPage& tailPage = ensureWritableTailPage();
    if (tailPage.entries.empty()) {
        tailPage.firstCanonicalSubstepIndex = firstCanonicalSubstepIndex;
    }
    tailPage.entries.push_back(SeamFluxHistoryEntry{
        .firstCanonicalSubstepIndex = firstCanonicalSubstepIndex,
        .lastCanonicalSubstepIndex = lastCanonicalSubstepIndex,
        .edgeSlotCount = edgeSlotCount,
        .payloadDoubleOffset = 0U,
        .isExplicitZero = true,
    });
    tailPage.lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
    tailPage.logicalSubstepCount += addedCount;
    logicalSubstepCount_ += addedCount;
    sealActiveTailPageIfFull();
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
