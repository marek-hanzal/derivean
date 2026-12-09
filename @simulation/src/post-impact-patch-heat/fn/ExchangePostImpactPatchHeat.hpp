#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-patch-heat/schema/PatchFaceHeat.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

// The patch is invariant under square rotations and reflections. Each
// span is one radial profile shared by the members of its symmetry class.
[[nodiscard]] std::optional<PatchFaceHeat> exchangePostImpactPatchHeat(
    const mixtureCooling::MixtureEnthalpyTable& table, std::span<mixtureRadialCooling::MixtureCoolingShell> center,
    std::span<mixtureRadialCooling::MixtureCoolingShell> sides, std::span<mixtureRadialCooling::MixtureCoolingShell> corners,
    double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
