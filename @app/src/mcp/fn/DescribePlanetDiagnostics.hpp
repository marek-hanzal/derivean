#pragma once
#include "mcp/schema/PlanetDiagnosticsCursor.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include <nlohmann/json_fwd.hpp>
#include <optional>
#include <string_view>

namespace derivean::application {
[[nodiscard]] nlohmann::json unavailableDiagnostic(std::string_view reason);
[[nodiscard]] nlohmann::json describePlanetDiagnostics(const engine::planetRun::Status& status,
                                                       std::optional<PlanetDiagnosticsCursor> previous);
} // namespace derivean::application
