#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetChecks {
void checkPlanetRefinement(const planetRun::Snapshot& coarse, const planetRun::Snapshot& refined);
} // namespace derivean::engine::test::planetChecks
