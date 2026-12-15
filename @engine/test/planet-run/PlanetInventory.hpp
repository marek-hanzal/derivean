#pragma once
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetChecks {
planetRun::Snapshot seededReference(planetRun::Configuration configuration);
void compareInventory(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& reference, unsigned refinements,
                      std::uint64_t revision);
void checkInitialMaterial(const world::MaterialFields& fields, const planetRun::MaterialColumn::States& initial,
                          const planetRun::MaterialColumn::States& instant);
void checkMotionDiagnostics(const planetRun::Snapshot& source);
void checkForeignColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& foreign,
                         const planetRun::Snapshot& successor);
void printInventory(const planetRun::Snapshot& snapshot, planetRun::Configuration configuration);
} // namespace derivean::engine::test::planetChecks
