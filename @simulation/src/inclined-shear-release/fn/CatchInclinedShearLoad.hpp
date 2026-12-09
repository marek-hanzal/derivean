#pragma once

#include "inclined-shear-release/schema/InclinedShearConfiguration.hpp"
#include "inclined-shear-release/schema/InclinedShearResponse.hpp"

#include <optional>

namespace derivean::simulation::inclinedShearRelease {

// Catch the mass at its current position and recover the layer's elastic work by unloading it to zero force.
[[nodiscard]] std::optional<InclinedShearResponse> catchInclinedShearLoad(
    InclinedShearConfiguration configuration, InclinedShearResponse released) noexcept;

} // namespace derivean::simulation::inclinedShearRelease
