#pragma once

#include "ui/planet/fn/Elements.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline double quantizeOverlayPixels(double value) noexcept {
    return std::round(value * 2.0) * 0.5;
}

[[nodiscard]] inline std::string formatGeographicCoordinatesLabel(double latitudeDegrees, double longitudeDegrees) {
    return std::format("{:.1f}°{} {:.1f}°{}", std::abs(latitudeDegrees), latitudeDegrees >= 0.0 ? "N" : "S",
                       std::abs(longitudeDegrees), longitudeDegrees >= 0.0 ? "E" : "W");
}

[[nodiscard]] inline std::optional<std::size_t> parseUnsignedIndexSuffix(std::string_view value,
                                                                         std::string_view prefix) noexcept {
    if (!value.starts_with(prefix)) {
        return std::nullopt;
    }
    const std::string_view tail = value.substr(prefix.size());
    if (tail.empty()) {
        return std::nullopt;
    }
    std::size_t parsedIndex = 0U;
    const auto [endPointer, errorCode] = std::from_chars(tail.data(), tail.data() + tail.size(), parsedIndex);
    if (errorCode != std::errc{} || endPointer != tail.data() + tail.size()) {
        return std::nullopt;
    }
    return parsedIndex;
}

inline void positionFloatingPopover(Rml::ElementDocument& document, std::string_view elementIdentifier,
                                    double anchorHorizontalPixels, double anchorVerticalPixels,
                                    double horizontalOffsetPixels, double verticalOffsetPixels,
                                    double popoverWidthPixels, double estimatedHeightPixels, double stageWidthLogical,
                                    double stageHeightLogical) {
    double popoverLeft = anchorHorizontalPixels + horizontalOffsetPixels;
    if (popoverLeft + popoverWidthPixels > stageWidthLogical - 12.0) {
        popoverLeft = anchorHorizontalPixels - horizontalOffsetPixels - popoverWidthPixels;
    }
    popoverLeft = std::clamp(popoverLeft, 12.0, std::max(12.0, stageWidthLogical - popoverWidthPixels - 12.0));
    const double popoverTop = std::clamp(anchorVerticalPixels - verticalOffsetPixels, 44.0,
                                         std::max(44.0, stageHeightLogical - estimatedHeightPixels - 12.0));

    auto& popoverElement = element(document, std::string{elementIdentifier});
    popoverElement.SetProperty("left", std::format("{:.1f}dp", quantizeOverlayPixels(popoverLeft)));
    popoverElement.SetProperty("top", std::format("{:.1f}dp", quantizeOverlayPixels(popoverTop)));
}

} // namespace derivean::application::ui
