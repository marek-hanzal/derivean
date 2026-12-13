#include "thermal-evolution/fn/EvolveHeat.hpp"

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "radiogenic/fn/RadiogenicEnergy.hpp"
#include "thermal-contact/fn/ThermalContacts.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "thermal-exchange/fn/RadiateHeat.hpp"

#include <span>

namespace derivean::simulation::planet {
namespace {

bool stableConduction(const SilicateColumnState& columns, std::span<const ThermalContact> contacts) {
    std::vector<double> conductance(columns.massKilograms.size());
    for (const auto& face : contacts) {
        const double value = columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters;
        conductance[face.first] += value;
        conductance[face.second] += value;
    }
    // A convex temperature update even at the largest step and smallest
    // heat capacity. Latent heat can only reduce the temperature response.
    const double longest = thermalIntervalSeconds(chronology::planetGenerationEnd);
    for (std::size_t index = 0; index < conductance.size(); ++index) {
        if (conductance[index] * longest > columns.massKilograms[index] * silicateHeatCapacityJoulesPerKilogramKelvin) {
            return false;
        }
    }
    return true;
}

bool diffuse(SilicateColumnState& columns, std::span<const ThermalContact> contacts, double seconds) {
    auto& energy = columns.energyCounts;
    const auto width = energy.size() / columns.meltingIntervals.size();
    auto& temperature = columns.temperatureKelvin;
    std::size_t index = 0;
    for (const auto& interval : columns.meltingIntervals) {
        for (const auto end = index + width; index < end; ++index) {
            const double joules = world::internalEnergyJoules({.internalEnergy = energy[index]});
            const auto state = silicateThermalState(joules / columns.massKilograms[index], interval);
            if (!state) {
                return false;
            }
            temperature[index] = state->temperatureKelvin;
        }
    }
    for (const auto& face : contacts) {
        if (!conductHeat(temperature[face.first], temperature[face.second],
                         columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters, seconds,
                         energy[face.first], energy[face.second])) {
            return false;
        }
    }
    return true;
}

bool exchangeHeat(SilicateColumnState& columns, ThermalBudget& budget, const world::WorldGrid& grid,
                  std::span<const double> incident, time::SimulationClock start, double seconds) {
    const double heating = radiogenicJoulesPerKilogram(start, seconds);
    const auto firstSurface = columns.energyCounts.size() - grid.totalCellCount;
    for (std::size_t index = 0; index < columns.energyCounts.size(); ++index) {
        const double mass = columns.massKilograms[index];
        auto& stock = columns.energyCounts[index];
        world::QuantityCount released{};
        if (!world::quantizeHeat(heating * mass, released) || !addThermalCounts(budget.radiogenic, released) ||
            __builtin_add_overflow(stock, released, &stock) || stock <= 0) {
            return false;
        }
        if (index >= firstSurface) {
            const auto cell = index - firstSurface;
            const double areaSeconds = grid.cellAreasSquareMeters[cell] * seconds;
            // Black surface in vacuum. Absorptivity and emissivity are both one.
            world::QuantityCount absorbed{};
            world::QuantityCount emitted{};
            if (!world::quantizeHeat(incident[cell] * areaSeconds, absorbed) ||
                !addThermalCounts(budget.absorbed, absorbed) || __builtin_add_overflow(stock, absorbed, &stock) ||
                !radiateHeat(mass, areaSeconds, stock, emitted) || !addThermalCounts(budget.emitted, emitted)) {
                return false;
            }
            stock -= emitted;
        }
    }
    return true;
}

} // namespace

bool evolveHeat(const PlanetState& confirmed, PlanetState& candidate,
                const astronomy::PlanetaryOrbitConfiguration& orbit, StepProgress* progress) {
    SilicateColumnState columns;
    const auto& grid = *confirmed.grid;
    auto contacts = thermalContacts(grid);
    if (!contacts || !readSilicateColumns(confirmed, columns) || !stableConduction(columns, *contacts)) {
        return false;
    }
    insolation::SpinProjection spin;
    const auto target = candidate.clock;
    auto& history = candidate.thermal;
    history.anchor = confirmed.thermal.anchor;
    history.budget = confirmed.thermal.anchorBudget;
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
        if (partial) {
            history.anchorBudget = history.budget;
            history.appliedEnergyCounts = columns.energyCounts;
        }
        // Freeze the annual mean at a physical midpoint, including during
        // a partial request. Player stops never select the orbital elements.
        const auto midpoint = time::advanceSimulationClock(history.anchor, interval / 2.);
        const auto sunlight = insolation::meanSunlightWattsPerSquareMeter(grid, orbit, midpoint, &spin);
        if (!sunlight || !diffuse(columns, *contacts, seconds) ||
            !exchangeHeat(columns, history.budget, grid, *sunlight, history.anchor, seconds)) {
            return false;
        }
        if (partial) {
            for (std::size_t index = 0; index < columns.energyCounts.size(); ++index) {
                history.appliedEnergyCounts[index] = columns.energyCounts[index] - history.appliedEnergyCounts[index];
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
    candidate.materials = publishSilicateColumns(*confirmed.materials, columns);
    return true;
}

} // namespace derivean::simulation::planet
