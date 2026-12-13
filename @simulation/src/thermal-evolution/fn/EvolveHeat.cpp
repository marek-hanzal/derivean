#include "thermal-evolution/fn/EvolveHeat.hpp"

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::planet {
namespace {

std::vector<double> conductionRequirements(const SilicateColumnState& columns,
                                           std::span<const ThermalContact> contacts) {
    std::vector<double> conductance(columns.massKilograms.size());
    for (const auto& face : contacts) {
        const double value = columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters;
        // Assembly has checked all off-diagonal weights. Each row
        // loses only its own share of the reconstructed face sample.
        conductance[face.first] += value * (1. - face.firstFraction);
        conductance[face.second] += value * (1. - face.secondFraction);
    }
    // A convex temperature update at the largest step. Latent heat can
    // only increase the heat capacity above the sensible contribution.
    const double longest = thermalIntervalSeconds(chronology::planetGenerationEnd);
    for (double& value : conductance) {
        value *= longest;
    }
    return conductance;
}

bool stableConduction(const SilicateColumnState& columns, std::span<const double> requiredJoulesPerKelvin) {
    // The contact geometry stays fixed but both outer masses can change
    // after each transfer. Use the actual opening stocks for every interval.
    for (std::size_t index = 0; index < requiredJoulesPerKelvin.size(); ++index) {
        if (!(requiredJoulesPerKelvin[index] <=
              columns.massKilograms[index] * silicateHeatCapacityJoulesPerKilogramKelvin)) {
            return false;
        }
    }
    return true;
}

} // namespace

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
    const auto requiredJoulesPerKelvin = conductionRequirements(columns, *contacts);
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
        if (!(seconds > 0.) || !std::isfinite(seconds) || !stableConduction(columns, requiredJoulesPerKelvin)) {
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
    auto survey = surveyFaults(grid, columns, *flow->faults);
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
