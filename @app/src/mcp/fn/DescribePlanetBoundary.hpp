#pragma once
#include "planet-run/schema/Revision.hpp"
#include <nlohmann/json_fwd.hpp>

namespace derivean::application {
[[nodiscard]] const char* timeModeName(simulation::time::TimeMode mode);
[[nodiscard]] nlohmann::json describeBoundary(const engine::planetRun::Revision& boundary);
} // namespace derivean::application
