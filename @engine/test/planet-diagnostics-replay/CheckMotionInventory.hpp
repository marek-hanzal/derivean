#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkCenterReference();
void checkMotionInventory(const world::MaterialFields& fields, world::Vector3Double momentum, double kineticEnergy,
                          world::Vector3Double angularMomentum);
world::Vector3Double checkEndpointMotion(const world::MaterialFields& opening, const world::MaterialFields& motionStart,
                                         const planetRun::Snapshot& after);
} // namespace derivean::engine::test::planetDiagnosticsReplay
