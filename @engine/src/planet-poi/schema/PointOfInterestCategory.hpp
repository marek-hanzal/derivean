#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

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

[[nodiscard]] constexpr stringIdentifier::StringIdentifier pointOfInterestCategoryStringIdentifier(
    PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return stringIdentifier::makeCompileTimeStringIdentifier("volcano");
    case PointOfInterestCategory::Fault:
        return stringIdentifier::makeCompileTimeStringIdentifier("fault");
    case PointOfInterestCategory::Peak:
        return stringIdentifier::makeCompileTimeStringIdentifier("peak");
    case PointOfInterestCategory::Basin:
        return stringIdentifier::makeCompileTimeStringIdentifier("basin");
    case PointOfInterestCategory::Anomaly:
        return stringIdentifier::makeCompileTimeStringIdentifier("anomaly");
    }
    return stringIdentifier::makeCompileTimeStringIdentifier("peak");
}

[[nodiscard]] constexpr std::optional<PointOfInterestCategory> pointOfInterestCategoryFromStringIdentifier(
    stringIdentifier::StringIdentifier identifier) noexcept {
    switch (identifier.value) {
    case stringIdentifier::makeCompileTimeStringIdentifier("volcano").value:
        return PointOfInterestCategory::Volcano;
    case stringIdentifier::makeCompileTimeStringIdentifier("fault").value:
        return PointOfInterestCategory::Fault;
    case stringIdentifier::makeCompileTimeStringIdentifier("peak").value:
        return PointOfInterestCategory::Peak;
    case stringIdentifier::makeCompileTimeStringIdentifier("basin").value:
        return PointOfInterestCategory::Basin;
    case stringIdentifier::makeCompileTimeStringIdentifier("anomaly").value:
        return PointOfInterestCategory::Anomaly;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<PointOfInterestCategory> pointOfInterestCategoryFromKey(
    std::string_view key) noexcept {
    const auto matched = pointOfInterestCategoryFromStringIdentifier(stringIdentifier::hashStringIdentifier(key));
    if (matched.has_value() && pointOfInterestCategoryKey(*matched) == key) {
        return matched;
    }
    return std::nullopt;
}

static_assert(stringIdentifier::verifyUniqueStringIdentifierTable(orderedPointOfInterestCategories,
                                                                  pointOfInterestCategoryStringIdentifier,
                                                                  pointOfInterestCategoryKey));

} // namespace derivean::engine::planetPointOfInterest
