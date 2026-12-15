#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::engine::planetPointOfInterest {

enum class PointOfInterestCategory : std::uint8_t {
    Volcano = 0U,
    Fault = 1U,
    Peak = 2U,
    Basin = 3U,
    Anomaly = 4U,
};

inline constexpr std::size_t pointOfInterestCategoryCount = 5U;

inline constexpr std::array<PointOfInterestCategory, pointOfInterestCategoryCount> orderedPointOfInterestCategories{{
    PointOfInterestCategory::Volcano,
    PointOfInterestCategory::Fault,
    PointOfInterestCategory::Peak,
    PointOfInterestCategory::Basin,
    PointOfInterestCategory::Anomaly,
}};

[[nodiscard]] constexpr std::size_t pointOfInterestCategoryIndex(PointOfInterestCategory category) noexcept {
    return static_cast<std::size_t>(category);
}

[[nodiscard]] constexpr std::uint8_t pointOfInterestCategoryPriority(PointOfInterestCategory category) noexcept {
    return static_cast<std::uint8_t>(category);
}

[[nodiscard]] constexpr std::string_view pointOfInterestCategoryKey(PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return "volcano";
    case PointOfInterestCategory::Fault:
        return "fault";
    case PointOfInterestCategory::Peak:
        return "peak";
    case PointOfInterestCategory::Basin:
        return "basin";
    case PointOfInterestCategory::Anomaly:
        return "anomaly";
    }
    return "peak";
}

[[nodiscard]] constexpr std::string_view pointOfInterestCategoryLabel(PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return "Volcanoes & Hotspots";
    case PointOfInterestCategory::Fault:
        return "Faults";
    case PointOfInterestCategory::Peak:
        return "Peaks";
    case PointOfInterestCategory::Basin:
        return "Basins & Rifts";
    case PointOfInterestCategory::Anomaly:
        return "Anomalies";
    }
    return "Peaks";
}

[[nodiscard]] constexpr std::string_view pointOfInterestCategorySingularLabel(
    PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return "Volcano";
    case PointOfInterestCategory::Fault:
        return "Fault";
    case PointOfInterestCategory::Peak:
        return "Peak";
    case PointOfInterestCategory::Basin:
        return "Basin";
    case PointOfInterestCategory::Anomaly:
        return "Anomaly";
    }
    return "Peak";
}

[[nodiscard]] constexpr std::string_view pointOfInterestCategoryBadgeGlyph(PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return "V";
    case PointOfInterestCategory::Fault:
        return "F";
    case PointOfInterestCategory::Peak:
        return "P";
    case PointOfInterestCategory::Basin:
        return "B";
    case PointOfInterestCategory::Anomaly:
        return "A";
    }
    return "P";
}

[[nodiscard]] constexpr std::optional<PointOfInterestCategory> pointOfInterestCategoryFromKey(
    std::string_view key) noexcept {
    for (const PointOfInterestCategory category : orderedPointOfInterestCategories) {
        if (pointOfInterestCategoryKey(category) == key) {
            return category;
        }
    }
    return std::nullopt;
}

} // namespace derivean::engine::planetPointOfInterest
