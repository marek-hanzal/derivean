#pragma once

#include "matter/schema/ComponentMass.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <nlohmann/json_fwd.hpp>
#include <span>

namespace derivean::application {

[[nodiscard]] nlohmann::json describeDiagnosticComponentMasses(std::span<const world::ComponentMass> masses);
[[nodiscard]] nlohmann::json describePlanetDiagnosticAtmosphere(const engine::planetRun::Snapshot& snapshot);
[[nodiscard]] nlohmann::json describePlanetDiagnosticInventory(const engine::planetRun::Snapshot& snapshot);

} // namespace derivean::application
