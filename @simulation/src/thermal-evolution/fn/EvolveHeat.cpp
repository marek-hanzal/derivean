#include "thermal-evolution/fn/EvolveHeat.hpp"

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <span>

namespace derivean::simulation::planet {
namespace {

bool stableConduction(const SilicateColumnState& columns, std::span<const ThermalContact> contacts) {
    if (columns.conductivityWattsPerMeterKelvin < 0. || !std::isfinite(columns.conductivityWattsPerMeterKelvin)) {
        return false;
    }
    std::vector<double> conductance(columns.massKilograms.size());
    for (const auto& face : contacts) {
        const double value = columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters;
        // Assembly has checked all off-diagonal weights. Each row
        // loses only its own share of the reconstructed face sample.
        conductance[face.first] += value * (1. - face.firstFraction);
        conductance[face.second] += value * (1. - face.secondFraction);
    }
    // A convex temperature update even at the largest step and smallest
    // heat capacity. Latent heat can only reduce the temperature response.
    const double longest = thermalIntervalSeconds(chronology::planetGenerationEnd);
    // Even an initially maximally raised column can fall to the minimum
    // admitted height within a long advance. Bound its entire excursion.
    constexpr auto bottom = referenceRadiiMeters[mantleLayers - 1];
    constexpr auto halfThickness = (planetReferenceRadiusMeters - bottom) / 2.;
    constexpr auto minimumRatio =
        world::sectorVolumeCubicMeters(1., bottom, planetReferenceRadiusMeters - halfThickness) /
        world::sectorVolumeCubicMeters(1., bottom, planetReferenceRadiusMeters + halfThickness);
    for (std::size_t index = 0; index < conductance.size(); ++index) {
        const auto minimumMass = index >= columns.massKilograms.size() - columns.heightMeters.size()
                                     ? minimumRatio * columns.massKilograms[index]
                                     : columns.massKilograms[index];
        if (conductance[index] * longest > minimumMass * silicateHeatCapacityJoulesPerKilogramKelvin) {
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
    if (!contacts || !readSilicateColumns(confirmed, columns) || !stableConduction(columns, *contacts)) {
        return false;
    }
    if (columns.meltingIntervals.size() != mantleLayers) {
        return false;
    }
    MantleWorkspace workspace;
    const auto surfaceStart = columns.massCounts.size() - grid.totalCellCount;
    std::shared_ptr<MantleFlow> flow;
    auto& spin = candidate.spinProjection;
    spin = confirmed.spinProjection;
    const auto target = candidate.clock;
    auto& history = candidate.thermal;
    history.anchor = confirmed.thermal.anchor;
    history.budget = confirmed.thermal.anchorBudget;
    if (!beginFaultHistory(workspace.faults, grid, confirmed.materials->mantleFlow.get(), history.anchor)) {
        return false;
    }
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
            if (!partial) {
                flow->closedIntervalInputCounts = columns.energyCounts;
                flow->closedIntervalSurfaceMassCounts.assign(columns.massCounts.begin() + surfaceStart,
                                                             columns.massCounts.end());
                flow->closedIntervalInputBudget = history.budget;
            }
        }
        if (partial) {
            history.anchorBudget = history.budget;
            history.appliedEnergyCounts = columns.energyCounts;
            history.appliedSurfaceMassCounts.assign(columns.massCounts.begin() + surfaceStart,
                                                    columns.massCounts.end());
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
            for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
                history.appliedSurfaceMassCounts[cell] =
                    columns.massCounts[surfaceStart + cell] - history.appliedSurfaceMassCounts[cell];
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
    candidate.materials = publishSilicateColumns(*confirmed.materials, columns, std::move(flow), std::move(survey));
    return true;
}

} // namespace derivean::simulation::planet
