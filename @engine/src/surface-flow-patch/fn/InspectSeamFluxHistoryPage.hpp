#pragma once

#include "surface-flow-patch/schema/SeamFluxHistoryPage.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <string_view>

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline bool checkSeamFluxValuesFiniteAndDetectAllZero(std::span<const double> values,
                                                                    bool& allZeroInOut) noexcept {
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

[[nodiscard]] inline std::expected<bool, std::string> validateSeamFluxArrayDimensionsAndValues(
    std::uint64_t canonicalSubstepIndex, std::size_t expectedSlotCount, std::span<const double> volumeFluxes,
    std::span<const double> massFluxes, std::span<const double> bulkEnthalpyFluxes,
    std::span<const double> skinEnthalpyFluxes, std::string_view labelSuffix) {
    if (expectedSlotCount == 0U || volumeFluxes.size() != expectedSlotCount || massFluxes.size() != expectedSlotCount ||
        bulkEnthalpyFluxes.size() != expectedSlotCount || skinEnthalpyFluxes.size() != expectedSlotCount) {
        return std::unexpected(std::format("Malformed surface-flow seam flux{} arrays at canonical substep {}",
                                           labelSuffix, canonicalSubstepIndex));
    }
    bool allZero = true;
    if (!checkSeamFluxValuesFiniteAndDetectAllZero(volumeFluxes, allZero) ||
        !checkSeamFluxValuesFiniteAndDetectAllZero(massFluxes, allZero) ||
        !checkSeamFluxValuesFiniteAndDetectAllZero(bulkEnthalpyFluxes, allZero) ||
        !checkSeamFluxValuesFiniteAndDetectAllZero(skinEnthalpyFluxes, allZero)) {
        return std::unexpected(std::format("Non-finite surface-flow seam flux{} value at canonical substep {}",
                                           labelSuffix, canonicalSubstepIndex));
    }
    return allZero;
}

[[nodiscard]] inline bool areSeamFluxViewsEqual(const SurfaceFlowSeamFluxView& left,
                                                const SurfaceFlowSeamFluxView& right) noexcept {
    if (left.canonicalSubstepIndex != right.canonicalSubstepIndex || left.edgeSlotCount != right.edgeSlotCount ||
        left.isExplicitZero != right.isExplicitZero) {
        return false;
    }
    if (left.isExplicitZero) {
        return true;
    }
    return std::ranges::equal(left.edgeVolumeFluxesCubicMeters, right.edgeVolumeFluxesCubicMeters) &&
           std::ranges::equal(left.edgeMassFluxesKilograms, right.edgeMassFluxesKilograms) &&
           std::ranges::equal(left.edgeBulkEnthalpyFluxesJoules, right.edgeBulkEnthalpyFluxesJoules) &&
           std::ranges::equal(left.edgeSkinEnthalpyFluxesJoules, right.edgeSkinEnthalpyFluxesJoules);
}

[[nodiscard]] inline std::size_t findSeamFluxEntryIndexInPage(const SeamFluxHistoryPage& page,
                                                              std::uint64_t canonicalSubstepIndex) noexcept {
    std::size_t low = 0U;
    std::size_t high = page.entries.size();
    while (low < high) {
        const std::size_t middle = low + (high - low) / 2U;
        if (page.entries[middle].lastCanonicalSubstepIndex < canonicalSubstepIndex) {
            low = middle + 1U;
        } else {
            high = middle;
        }
    }
    return low;
}

} // namespace derivean::engine::surfaceFlowPatch
