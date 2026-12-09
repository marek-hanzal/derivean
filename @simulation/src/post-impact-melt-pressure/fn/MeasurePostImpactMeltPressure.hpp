#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-melt-connection/schema/PostImpactMeltPassage.hpp"
#include "post-impact-melt-pressure/schema/PostImpactMeltPressure.hpp"

#include <array>
#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactMeltPressure> measurePostImpactMeltPressure(
    std::array<std::span<const mixtureRadialCooling::MixtureCoolingShell>, 2> columns,
    const PostImpactMeltPassage& passage, double surfaceEdgeLengthMeters);

} // namespace derivean::simulation::postImpact
