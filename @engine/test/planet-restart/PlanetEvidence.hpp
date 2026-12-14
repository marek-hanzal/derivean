#pragma once
#include "FieldEvidence.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetRestart {
void observePlanet(FieldEvidence& evidence, const planetRun::Snapshot& snapshot);
void observePlanetOwnership(FieldEvidence& evidence, const planetRun::Snapshot& snapshot, bool reverse);
void observePlanetSites(FieldEvidence& evidence, const planetRun::Snapshot& snapshot, bool reverse);
} // namespace derivean::engine::test::planetRestart
