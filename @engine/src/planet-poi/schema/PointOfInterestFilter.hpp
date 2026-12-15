#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"

#include <array>

namespace derivean::engine::planetPointOfInterest {

struct PointOfInterestFilter {
    std::array<bool, pointOfInterestCategoryCount> enabledCategories{{true, true, true, true, true}};

    [[nodiscard]] constexpr bool isEnabled(PointOfInterestCategory category) const noexcept {
        return enabledCategories[pointOfInterestCategoryIndex(category)];
    }

    constexpr void setEnabled(PointOfInterestCategory category, bool enabled) noexcept {
        enabledCategories[pointOfInterestCategoryIndex(category)] = enabled;
    }

    bool operator==(const PointOfInterestFilter&) const noexcept = default;
};

} // namespace derivean::engine::planetPointOfInterest
