#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application {
const char* timeModeName(simulation::time::TimeMode mode) {
    return mode == simulation::time::TimeMode::DeepTime ? "deepTime" : "dayTime";
}

nlohmann::json describeBoundary(const engine::planetInterval::Revision& boundary) {
    const auto& time = boundary.time;
    return {{"runIdentity", std::to_string(boundary.runIdentity)},
            {"revision", std::to_string(boundary.revision)},
            {"step", std::to_string(time.step)},
            {"stepCount", std::to_string(time.stepCount)},
            {"timeMode", timeModeName(time.mode)},
            {"elapsedSeconds", time.elapsedSeconds.str()},
            {"ageYears", engine::planetRun::ageYears(time).str()}};
}
} // namespace derivean::application
