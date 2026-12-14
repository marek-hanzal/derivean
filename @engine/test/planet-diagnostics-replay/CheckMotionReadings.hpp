#pragma once
#include "planet-diagnostics/schema/PlanetInventory.hpp"
#include "planet-diagnostics/schema/PlanetWork.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkHomogeneousMotion(const world::MaterialFields& fields, const planetDiagnostics::PlanetInventory& inventory);
void checkRemapAllowance(double openingPotential, std::optional<double> allowanceJoules, std::size_t refinedParents);
void checkAcceleration(const planetRun::Snapshot& snapshot);
planetDiagnostics::PlanetWork sumWork(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::test::planetDiagnosticsReplay
