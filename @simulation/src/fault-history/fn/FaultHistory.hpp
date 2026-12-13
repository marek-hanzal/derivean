#pragma once

#include "fault-history/schema/FaultWorkspace.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-magma/schema/MagmaOutlet.hpp"

#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] bool beginFaultHistory(FaultWorkspace& workspace, const world::WorldGrid& grid,
                                     const MantleFlow* previous, time::SimulationClock start);
[[nodiscard]] bool validFaultState(const FaultState& state, const world::WorldGrid& grid, time::SimulationClock clock);
[[nodiscard]] bool sameFaultState(const FaultState& first, const FaultState& second);

[[nodiscard]] bool evolveFaults(FaultWorkspace& workspace, const world::WorldGrid& grid, const MantleNetwork& network,
                                const SilicateColumnState& columns, std::span<const world::QuantityCount> transferred,
                                time::SimulationClock start, double seconds, MantleFlow* published,
                                std::span<const world::MagmaOutlet> outlets = {});

[[nodiscard]] std::shared_ptr<const FaultSurvey> surveyFaults(const world::WorldGrid& grid,
                                                              const SilicateColumnState& columns,
                                                              const FaultState& state,
                                                              std::span<const world::MagmaOutlet> outlets = {});

} // namespace derivean::simulation::planet
