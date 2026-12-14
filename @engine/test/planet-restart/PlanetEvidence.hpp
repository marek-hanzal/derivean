#pragma once
#include "FieldEvidence.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetRestart {
void observePlanet(FieldEvidence& evidence, const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::test::planetRestart
