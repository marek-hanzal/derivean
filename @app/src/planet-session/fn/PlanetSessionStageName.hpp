#pragma once

#include "planet-session/schema/PlanetSessionStage.hpp"

#include <string_view>

namespace derivean::application {

[[nodiscard]] constexpr std::string_view planetSessionStageName(PlanetSessionStage stage) noexcept {
    switch (stage) {
        case PlanetSessionStage::Generating:
            return "generating";
        case PlanetSessionStage::ChooseLanding:
            return "choose_landing";
        case PlanetSessionStage::LivePlay:
            return "live_play";
        case PlanetSessionStage::WorldMap:
            return "world_map";
        case PlanetSessionStage::GenerationInspector:
            return "generation_inspector";
    }
    return "generating";
}

} // namespace derivean::application
