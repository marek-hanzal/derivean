#pragma once
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/Configuration.hpp"

namespace derivean::engine::planetRun {
using CommandResult = std::expected<void, std::string>;

[[nodiscard]] inline CommandResult checkConfiguration(Configuration configuration) {
    if (const auto age = ageYears(configuration.targetStep, configuration.stepCount); !age) {
        return std::unexpected(age.error());
    }
    // Supported desktop presets. The physical grid and the number of main steps are independent.
    if (configuration.surfaceRefinements >= initialPointCounts.size()) {
        return std::unexpected("Unsupported surface refinement. Choose 0, 1 or 2");
    }
    if (!(configuration.mixingAmplitude >= 0 && configuration.mixingAmplitude <= 1)) {
        return std::unexpected("Mixing amplitude must be in [0,1]");
    }
    return {};
}
} // namespace derivean::engine::planetRun
