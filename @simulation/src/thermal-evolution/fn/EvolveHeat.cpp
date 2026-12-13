#include "thermal-evolution/fn/EvolveHeat.hpp"

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"

namespace derivean::simulation::planet {

bool evolveHeat(const PlanetState& confirmed, PlanetState& candidate,
                const astronomy::PlanetaryOrbitConfiguration& orbit, StepProgress* progress) {
    SilicateColumnState columns;
    const auto& grid = *confirmed.grid;
    const auto& contacts = confirmed.materials->contacts;
    if (!contacts || !readSilicateColumns(confirmed, columns) || columns.meltingIntervals.size() != mantleLayers ||
        columns.conductivityWattsPerMeterKelvin < 0. || !std::isfinite(columns.conductivityWattsPerMeterKelvin)) {
        return false;
    }
    MantleWorkspace workspace;
    const auto firstMobileStock = columns.massCounts.size() - 2 * grid.totalCellCount;
    std::shared_ptr<MantleFlow> flow;
    auto spin = confirmed.spinProjection;
    const auto target = candidate.clock;
    ThermalHistory history{};
    history.anchor = confirmed.thermal.anchor;
    history.budget = confirmed.thermal.anchorBudget;
    const auto* previous = confirmed.materials->mantleFlow.get();
    const bool replay = !time::areSimulationClocksEqual(history.anchor, confirmed.clock);
    if ((replay && (!previous || !time::areSimulationClocksEqual(previous->start, history.anchor))) ||
        !beginFaultHistory(workspace.faults, grid, previous, history.anchor)) {
        return false;
    }
    // A partial observation already contains the tentative transfers. Restart
    // its portions at the same boundary as the recovered mass and energy.
    workspace.underthrusts = replay ? previous->openingUnderthrusts : confirmed.materials->inventory->underthrusts;
    workspace.magma = replay ? previous->openingMagma : confirmed.materials->inventory->magma;
    while (time::compareSimulationClocks(history.anchor, target) < 0) {
        if (progress && progress->cancelled.load(std::memory_order_relaxed)) {
            return false;
        }
        const auto next = nextThermalAnchor(history.anchor);
        const bool partial = time::compareSimulationClocks(target, next) < 0;
        const double interval = time::computeSimulationClockDifferenceSeconds(next, history.anchor);
        const double seconds =
            partial ? time::computeSimulationClockDifferenceSeconds(target, history.anchor) : interval;
        if (!(seconds > 0.) || !std::isfinite(seconds)) {
            return false;
        }
        if (time::compareSimulationClocks(target, next) <= 0) {
            flow = std::make_shared<MantleFlow>();
            flow->start = history.anchor;
            flow->durationSeconds = seconds;
            auto& openingMass = partial ? history.appliedSurfaceMassCounts : flow->closedIntervalSurfaceMassCounts;
            openingMass.assign(columns.massCounts.begin() + firstMobileStock, columns.massCounts.end());
            if (partial) {
                history.anchorBudget = history.budget;
                history.appliedEnergyCounts = columns.energyCounts;
            } else {
                flow->closedIntervalInputCounts = columns.energyCounts;
                flow->closedIntervalInputBudget = history.budget;
            }
        }
        // Freeze the annual mean at a physical midpoint, including during
        // a partial request. Player stops never select the orbital elements.
        const auto midpoint = time::advanceSimulationClock(history.anchor, interval / 2.);
        const auto sunlight = insolation::meanSunlightWattsPerSquareMeter(grid, orbit, midpoint, &spin);
        if (!sunlight || !advanceInterval(columns, confirmed, history.budget, *sunlight, history.anchor, seconds,
                                          flow.get(), workspace)) {
            return false;
        }
        if (partial) {
            for (std::size_t index = 0; index < columns.energyCounts.size(); ++index) {
                history.appliedEnergyCounts[index] = columns.energyCounts[index] - history.appliedEnergyCounts[index];
            }
            for (std::size_t index = 0; index < history.appliedSurfaceMassCounts.size(); ++index) {
                auto& change = history.appliedSurfaceMassCounts[index];
                change = columns.massCounts[firstMobileStock + index] - change;
            }
            break;
        }
        history.anchor = next;
        history.anchorBudget = history.budget;
        if (progress) {
            const double elapsed = time::computeSimulationClockDifferenceSeconds(next, confirmed.clock);
            const double requested = time::computeSimulationClockDifferenceSeconds(target, confirmed.clock);
            progress->fraction.store(elapsed / requested, std::memory_order_relaxed);
        }
    }
    if (!flow || !flow->faults) {
        return false;
    }
    auto survey = surveyFaults(grid, columns, *flow->faults, workspace.magma.outlets);
    if (!survey) {
        return false;
    }
    auto materials = publishSilicateColumns(*confirmed.materials, columns, std::move(workspace.underthrusts),
                                            std::move(flow), std::move(survey), std::move(workspace.magma));
    // The final stocks and both moving faces must support every buried section.
    // Accept exactly the geometry a subsequent checkpoint will reconstruct.
    if (!materials || !world::validUnderthrusts(*materials->inventory) || !world::validMagma(*materials->inventory)) {
        return false;
    }
    candidate.spinProjection = std::move(spin);
    candidate.thermal = std::move(history);
    candidate.materials = std::move(materials);
    return true;
}

} // namespace derivean::simulation::planet
