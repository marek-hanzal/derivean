#pragma once

#include "cooling-schedule/schema/CoolingStepCursor.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingIteration.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"
#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingEvent.hpp"
#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingPlan.hpp"
#include "post-impact-planet-heat/schema/PlanetHeatAdjacency.hpp"
#include "post-impact-planet/schema/RegionalCoolingFrame.hpp"

#include "post-impact-planet-initial-state/schema/PostImpactPlanetOrigin.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactPlanetSession {
    PostImpactCoolingSetup setup;
    PlanetHeatAdjacency adjacency;
    std::array<double, postImpactPlanetRegionCount> insolation;
    // With a seed, each column has its own immutable enthalpy datum.
    std::array<std::vector<double>, postImpactPlanetRegionCount> initialEnthalpy;
    CoolingStepCursor cursor;
    RegionalCoolingFrame confirmed;
    RegionalCoolingFrame trial;
    std::vector<std::vector<mixtureRadialCooling::MixtureCoolingIteration>> scratch;
    std::vector<mixtureRadialCooling::MixtureCoolingShell> readingShells;
    // The projected surface reports changes relative to this initialized volume.
    std::array<double, postImpactPlanetRegionCount> initialLidVolumeChangeCubicMetersPerSquareMeter{};
    PostImpactPlanetOrigin origin{};
    bool holdPrimaryLidContact = false;
    std::optional<PostImpactMeltCoolingPlan> meltCoolingPlan = std::nullopt;
    std::optional<PostImpactMeltCoolingEvent> meltCoolingEvent = std::nullopt;
};

} // namespace derivean::simulation::postImpact
