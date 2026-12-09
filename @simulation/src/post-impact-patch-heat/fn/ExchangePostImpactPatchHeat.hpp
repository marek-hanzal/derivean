#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-patch-heat/schema/PatchFaceHeat.hpp"

#include <array>
#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

// The patch is invariant under square rotations and reflections. Each
// span is one radial profile shared by the members of its symmetry class.
[[nodiscard]] std::optional<PatchFaceHeat> exchangePostImpactPatchHeat(
    const mixtureCooling::MixtureEnthalpyTable& table, std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::array<std::span<mixtureRadialCooling::CompactMixtureCoolingShell>, 3> columns,
    double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
