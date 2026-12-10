#pragma once

#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] bool maySplitPostImpactConvection(const PostImpactCoolingSetup& setup, double startAgeSeconds,
                                                double adaptiveStepSeconds) noexcept;

// A rejected trial is discarded by the planet before any column is published.
[[nodiscard]] std::optional<double> advancePostImpactColumnCooling(
    const PostImpactCoolingSetup& setup, std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::span<mixtureRadialCooling::CompactMixtureCoolingShell> trial,
    std::span<mixtureRadialCooling::MixtureCoolingIteration> iteration, std::span<const double> referenceEnthalpies,
    double stepSeconds, double absorbedPowerWattsPerSquareMeter, bool allowSplit, bool& usedSplit) noexcept;

[[nodiscard]] std::optional<double> advancePostImpactColumnCooling(
    const PostImpactCoolingSetup& setup, std::span<mixtureRadialCooling::MixtureCoolingShell> trial,
    std::span<mixtureRadialCooling::MixtureCoolingIteration> iteration, double emissivity, double stepSeconds,
    bool allowSplit, bool& usedSplit) noexcept;

} // namespace derivean::simulation::postImpact
