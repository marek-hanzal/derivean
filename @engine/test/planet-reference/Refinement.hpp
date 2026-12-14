#pragma once
#include "Evolution.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

namespace derivean::engine::test::planetReference {
using RunStatus = planetRun::RunStatus<planetRun::Snapshot>;
void compareTime(const hydrostatic::Store::View& sample, std::uint64_t step, std::uint64_t rootIntervals);
void advance(RunStatus& status, WorkQueue& workers, std::size_t initialCount, std::uint64_t step,
             bool diagnose = false);
[[nodiscard]] std::shared_ptr<const planetRun::Snapshot> refineBoundaries(RunStatus status,
                                                                          const planetRun::Snapshot& initial,
                                                                          WorkQueue& workers, std::uint64_t stepSeconds,
                                                                          double shortestSeconds);
} // namespace derivean::engine::test::planetReference
