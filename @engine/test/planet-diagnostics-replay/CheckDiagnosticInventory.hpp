#pragma once
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetDiagnosticsReplay {
void checkInventory(const planetRun::Snapshot& snapshot);
void checkRemapBalance(const planetRun::Snapshot& before, const planetRun::Snapshot& after);
void checkUnrelatedColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& earlier);
void readRepeatedly(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::test::planetDiagnosticsReplay
