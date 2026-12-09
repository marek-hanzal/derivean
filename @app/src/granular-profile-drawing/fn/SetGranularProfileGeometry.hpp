#pragma once

#include <RmlUi/Core/ElementDocument.h>

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

[[nodiscard]] inline bool setGranularFillHeight(
    Rml::ElementDocument& document, const char* identifier, double heightMeters, double plotSpanMeters) {
    auto* fill = document.GetElementById(identifier);
    if (fill == nullptr) {
        return false;
    }
    char height[32];
    std::snprintf(height, sizeof(height), "%.5f%%", 100.0 * heightMeters / plotSpanMeters);
    return fill->SetProperty("height", height);
}

[[nodiscard]] inline bool setGranularSurfaceLine(Rml::ElementDocument& document, const char* identifier,
    double leftHeightMeters, double rightHeightMeters, double centerSpacingMeters, double plotSpanMeters) {
    auto* line = document.GetElementById(identifier);
    if (line == nullptr) {
        return false;
    }
    // Both plot axes share the same scale. The line begins at the center of its left cell.
    const double heightDifference = leftHeightMeters - rightHeightMeters;
    const double lineLength = std::hypot(centerSpacingMeters, heightDifference);
    const double rotationDegrees = std::atan2(heightDifference, centerSpacingMeters) * (180.0 / std::numbers::pi);
    char width[32];
    char height[32];
    char rotation[32];
    std::snprintf(width, sizeof(width), "%.5f%%", 100.0 * lineLength / plotSpanMeters);
    std::snprintf(height, sizeof(height), "%.5f%%", 100.0 * leftHeightMeters / plotSpanMeters);
    std::snprintf(rotation, sizeof(rotation), "rotate(%.5fdeg)", rotationDegrees);
    return line->SetProperty("width", width) && line->SetProperty("bottom", height) && line->SetProperty("transform", rotation);
}

} // namespace derivean::application::ui
