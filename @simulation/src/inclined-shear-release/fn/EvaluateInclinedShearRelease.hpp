#pragma once

#include "inclined-shear-release/schema/InclinedShearConfiguration.hpp"
#include "inclined-shear-release/schema/InclinedShearResponse.hpp"

#include <optional>

namespace derivean::simulation::inclinedShearRelease {

// Release a supported mass from an initially undeformed layer and follow its first downslope excursion.
[[nodiscard]] std::optional<InclinedShearResponse> evaluateInclinedShearRelease(
    InclinedShearConfiguration configuration, double elapsedSeconds) noexcept;

} // namespace derivean::simulation::inclinedShearRelease
