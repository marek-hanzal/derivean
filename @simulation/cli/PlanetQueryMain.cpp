#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet/fn/PlanetState.hpp"
#include "query/fn/DescribeSnapshot.hpp"
#include "query/fn/ReadPlanetQuery.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include <chrono>

#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace derivean::simulation::query {
namespace {
constexpr std::string_view usage = R"(derivean-simulation [--seed 42] [--cells 2646|10584] [--at 2s --at 4.125s ...]
  [--load-checkpoint PATH [--resident-blocks N]] [--save-checkpoint PATH]
  [--cell INDEX | --latitude DEGREES --longitude DEGREES] [--depth METRES]
  [--transfer JSON | --coarsen JSON] [--history-portion NUMBER] [--horizontal-refinements COUNT] [--depth-refinements COUNT] [--format jsonl]

Defaults to seed 42, 10584 cells, cell 0 at the surface and time zero.
A checkpoint supplies the seed, grid and starting time. Omit --at to inspect that instant.
Save writes the final confirmed planet after all requested operations succeed.
Depth is positive inward and negative above the surface.
Supply increasing absolute times in decimal seconds. Each produces one JSON line.
--coarsen merges the direct siblings at {"cellIndex":2681,"depthMeters":1500.25} once at the first positive target.
--transfer exchanges two 0.125 m voxels once at the first positive target.
Supply {"first":{"cellIndex":2681,"depthMeters":1499.875},"second":{"cellIndex":2681,"depthMeters":1500.125}}
Each site accepts optional yawDegrees, pitchDegrees and rollDegrees.
volume.transferHistory follows the probe centre or --history-portion and its descendants.
)";

void run(const PlanetQuery& query) {
    std::uint64_t revision = 1;
    std::uint64_t ticks = 0;
    std::optional<planet::PlanetState> confirmed;
    if (query.checkpoint.load.empty()) {
        std::cerr << "Initializing seed " << query.configuration.seed << '\n';
        confirmed = planet::initializePlanet(query.configuration);
    } else {
        const auto start = std::chrono::steady_clock::now();
        auto checkpoint = planet::loadCheckpoint(query.checkpoint.load, query.checkpoint.residentBlocks);
        std::cerr << "Checkpoint loaded in "
                  << std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count()
                  << " ms\n";
        revision = checkpoint.revision;
        ticks = checkpoint.completedTicks;
        confirmed = std::move(checkpoint.planet);
    }
    if (!confirmed) {
        throw std::runtime_error("Initialization failed before any confirmed state");
    }
    auto targets = query.targets;
    if (targets.empty()) {
        targets.push_back(confirmed->clock);
    }
    auto action = query.action;
    const auto advance = [&](time::SimulationClock target) {
        auto candidate = planet::advancePlanet(*confirmed, target, nullptr, action ? &*action : nullptr);
        if (!candidate) {
            throw std::runtime_error("Planet rejected target");
        }
        confirmed = std::move(candidate);
        action.reset();
        ++revision;
        ++ticks;
    };
    try {
        if (query.surfaceCellIndex >= confirmed->grid->totalCellCount) {
            throw std::invalid_argument("Cell index exceeds the loaded grid");
        }
        for (const auto& target : targets) {
            if (time::compareSimulationClocks(target, confirmed->clock) < 0) {
                throw std::invalid_argument("Target precedes the checkpoint");
            }
            const auto liveStart = chronology::isPlanetGenerationComplete(confirmed->clock)
                                       ? confirmed->clock
                                       : chronology::planetGenerationEnd;
            const auto latest = time::advanceSimulationClock(liveStart, chronology::maximumLiveAdvanceSeconds);
            if (time::compareSimulationClocks(target, latest) > 0) {
                throw std::invalid_argument("Each live step may advance at most one Julian year");
            }
            if (action && time::compareSimulationClocks(target, confirmed->clock) > 0 &&
                time::compareSimulationClocks(target, chronology::planetGenerationEnd) > 0) {
                throw std::invalid_argument("Action requires a target within generation");
            }
            if (!chronology::isPlanetGenerationComplete(confirmed->clock) &&
                time::compareSimulationClocks(target, chronology::planetGenerationEnd) > 0) {
                advance(chronology::planetGenerationEnd);
            }
            if (!time::areSimulationClocksEqual(confirmed->clock, target)) {
                advance(target);
            }
            std::cout << describeSnapshot(*confirmed, query, revision).dump() << '\n' << std::flush;
            if (!std::cout) {
                throw std::runtime_error("Could not write JSON output");
            }
        }
        if (action) {
            throw std::invalid_argument("Action requires an advance beyond the checkpoint");
        }
        if (!query.checkpoint.save.empty()) {
            planet::saveCheckpoint(query.checkpoint.save, *confirmed, revision, ticks);
        }
        if (!query.checkpoint.load.empty()) {
            const auto blocks = world::blockResidency(*confirmed->materials->inventory);
            std::cerr << "Material blocks: " << blocks.cached << "/" << blocks.capacity << " cached, " << blocks.stored
                      << " stored, " << blocks.modified << " modified, " << blocks.reads << " reads, "
                      << blocks.evictions << " evictions\n";
        }
    } catch (...) {
        std::cerr << "Last confirmed revision " << revision << " at "
                  << nlohmann::json({{"epochSeconds", confirmed->clock.epochSeconds},
                                     {"localSeconds", confirmed->clock.localSeconds}})
                         .dump()
                  << '\n';
        throw;
    }
}

} // namespace
} // namespace derivean::simulation::query

int main(int argumentCount, char* argumentValues[]) try {
    using namespace derivean::simulation::query;
    const auto arguments = std::span(argumentValues, static_cast<std::size_t>(argumentCount)).subspan(1);
    if (arguments.size() == 1 && std::string_view(arguments.front()) == "--help") {
        std::cerr << usage;
        return 0;
    }
    run(readPlanetQuery(arguments));
    return 0;
} catch (const std::invalid_argument& error) {
    std::cerr << error.what() << "\nUse --help for usage.\n";
    return 2;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
