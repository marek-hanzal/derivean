#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkInventory(const planetRun::Snapshot& snapshot);
// Returns the independently measured center velocity on the final partition before motion.
world::Vector3Double checkEndpointBalance(const planetRun::Snapshot& before, const planetRun::Snapshot& after,
                                          const world::MaterialFields& motionStart);
void checkUnrelatedColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& unrelated);
void readRepeatedly(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::test::planetDiagnosticsReplay
