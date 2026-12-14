#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkMotionInventory(const world::MaterialFields& fields, world::Vector3Double momentum, double kineticEnergy,
                          world::Vector3Double angularMomentum, const world::MaterialFields* opening = nullptr);
} // namespace derivean::engine::test::planetDiagnosticsReplay
