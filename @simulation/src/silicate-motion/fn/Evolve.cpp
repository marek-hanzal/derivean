#include "silicate-motion/fn/Evolve.hpp"
#include "insert-motion/fn/FaceMotion.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "planet/fn/ChemicalBalance.hpp"
#include "silicate-motion/fn/AdvanceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::simulation::motion {
std::shared_ptr<const planet::PlanetMaterials> evolve(const planet::PlanetMaterials& source,
                                                      time::SimulationClock start, time::SimulationClock target,
                                                      planet::StepProgress* progress) {
    if (source.magmaOcean.layers.empty() || !source.inventory || !source.inventory->grid) {
        return {};
    }
    auto current = std::make_shared<planet::PlanetMaterials>(source);
    auto& ocean = current->magmaOcean;
    auto clock = start;
    if (const auto& origin = source.flowOrigin) {
        clock = origin->clock;
        current->inventory = origin->inventory;
        current->flowOrigin.reset();
        ocean.mechanicalChangeJoules = origin->mechanicalChangeJoules;
        ocean.evolved = origin->evolved;
        ocean.gasBoundaryWorkJoules = origin->gasBoundaryWorkJoules;
        if (!magma::refreshMagmaOcean(ocean, *current->inventory)) {
            return {};
        }
    }
    const auto& grid = *current->inventory->grid;
    const auto sides = panelSides(grid, ocean.layers.front());
    if (sides.size() != 2 * grid.totalCellCount) {
        return {};
    }
    const auto cancelled = [&] {
        return progress && progress->cancelled.load(std::memory_order_relaxed);
    };
    const double duration = time::computeSimulationClockDifferenceSeconds(target, start);
    while (time::compareSimulationClocks(clock, target) < 0) {
        if (cancelled()) {
            return {};
        }
        const double interval = stableSeconds(*current);
        const auto boundary = time::advanceSimulationClock(clock, interval);
        if (!std::isfinite(interval) || time::compareSimulationClocks(boundary, clock) <= 0) {
            return {};
        }
        const bool sampling = time::compareSimulationClocks(target, boundary) < 0;
        const double seconds = sampling ? time::computeSimulationClockDifferenceSeconds(target, clock) : interval;
        // A sample may be published now, but observation must not become a new integration boundary.
        if (sampling) {
            current->flowOrigin = planet::FlowOrigin{clock, current->inventory, ocean.mechanicalChangeJoules,
                                                     ocean.gasBoundaryWorkJoules, ocean.evolved};
        }
        auto inventory = std::make_shared<world::MaterialInventory>(*current->inventory);
        if (!inventory->layouts.empty()) {
            const double previous = magma::inserts::kineticJoules(*inventory);
            double recoilWorkJoules = 0.;
            if (!magma::advanceInserts(*inventory, ocean, seconds, &recoilWorkJoules)) {
                return {};
            }
            ocean.mechanicalChangeJoules += previous - magma::inserts::kineticJoules(*inventory) + recoilWorkJoules;
        }
        if (cancelled() || !advanceFlow(*current, *inventory, sides, seconds)) {
            return {};
        }
        current->inventory = std::move(inventory);
        ocean.evolved = true;
        if (cancelled() || !magma::refreshMagmaOcean(ocean, *current->inventory)) {
            return {};
        }
        clock = sampling ? target : boundary;
        if (progress && time::compareSimulationClocks(clock, target) < 0) {
            progress->fraction.store(
                std::clamp(time::computeSimulationClockDifferenceSeconds(clock, start) / duration, 0., 1.),
                std::memory_order_relaxed);
        }
    }
    if (cancelled() || !planet::chemicalBalanceAfterRefresh(*current)) {
        return {};
    }
    return current;
}
} // namespace derivean::simulation::motion
