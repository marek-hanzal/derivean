#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet/fn/PlanetState.hpp"
#include "query/fn/DescribeSnapshot.hpp"
#include "query/fn/ReadPlanetQuery.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace derivean::simulation::query {
namespace {
constexpr std::string_view usage = R"(derivean-simulation [--seed 42] [--cells 2646|10584] [--at 2s --at 4.125s ...]
  [--cell INDEX | --latitude DEGREES --longitude DEGREES] [--depth METRES]
  [--transfer JSON] [--history-portion NUMBER] [--horizontal-refinements COUNT] [--depth-refinements COUNT] [--format jsonl]

Defaults to seed 42, 10584 cells, cell 0 at the surface and time zero.
Depth is positive inward and negative above the surface.
Supply increasing absolute times in decimal seconds. Each produces one JSON line.
--transfer exchanges two 0.125 m voxels once at the first positive target.
Supply {"first":{"cellIndex":2681,"depthMeters":1499.875},"second":{"cellIndex":2681,"depthMeters":1500.125}}
Each site accepts optional yawDegrees, pitchDegrees and rollDegrees.
volume.transferHistory follows the probe centre or --history-portion and its descendants.
)";

void run(const PlanetQuery& query) {
    std::cerr << "Initializing seed " << query.configuration.seed << '\n';
    auto confirmed = planet::initializePlanet(query.configuration);
    if (!confirmed) {
        throw std::runtime_error("Initialization failed before any confirmed state");
    }
    std::uint64_t revision = 1;
    auto transfer = query.transfer;
    const auto advance = [&](time::SimulationClock target) {
        auto candidate = planet::advancePlanet(*confirmed, target, nullptr, transfer ? &*transfer : nullptr);
        if (!candidate) {
            throw std::runtime_error("Planet rejected target");
        }
        confirmed = std::move(candidate);
        transfer.reset();
        ++revision;
    };
    try {
        for (const auto& target : query.targets) {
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
