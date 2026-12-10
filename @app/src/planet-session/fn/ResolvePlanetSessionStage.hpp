#pragma once

#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"

namespace derivean::application {

[[nodiscard]] constexpr PlanetSessionStage resolvePlanetSessionStage(PlanetLaunchMode launchMode,
                                                                     bool generationComplete, bool hasLanded,
                                                                     bool navigationOpened) noexcept {
    if (launchMode == PlanetLaunchMode::GenerationInspector) {
        return navigationOpened ? PlanetSessionStage::GenerationInspector : PlanetSessionStage::LivePlay;
    }
    if (hasLanded) {
        return navigationOpened ? PlanetSessionStage::WorldMap : PlanetSessionStage::LivePlay;
    }
    return generationComplete ? PlanetSessionStage::ChooseLanding : PlanetSessionStage::Generating;
}

} // namespace derivean::application
