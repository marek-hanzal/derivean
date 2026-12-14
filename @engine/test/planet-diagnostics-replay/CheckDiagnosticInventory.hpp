#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkInventory(const planetRun::Snapshot& snapshot);
void checkEndpointBalance(const planetRun::Snapshot& before, const planetRun::Snapshot& after);
void checkUnrelatedColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& unrelated);
void readRepeatedly(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::test::planetDiagnosticsReplay
