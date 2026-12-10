#pragma once

#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingReading.hpp"
#include "post-impact-planet/schema/PostImpactPlanetSession.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::span<const mixtureRadialCooling::MixtureCoolingShell> readRegionalCoolingShells(
    const PostImpactPlanetSession& session, std::size_t region) noexcept;
[[nodiscard]] std::optional<time::SimulationClock> nextPostImpactMeltCoolingCheckpoint(
    const PostImpactPlanetSession& session) noexcept;
[[nodiscard]] bool couplePostImpactMeltCooling(PostImpactPlanetSession& session, RegionalCoolingFrame& frame,
                                               const std::optional<PostImpactCoveredMeltLayer>& initialLayer);
[[nodiscard]] PostImpactMeltCoolingReading readPostImpactMeltCooling(const PostImpactPlanetSession& session,
                                                                     const RegionalCoolingFrame& frame) noexcept;

} // namespace derivean::simulation::postImpact
