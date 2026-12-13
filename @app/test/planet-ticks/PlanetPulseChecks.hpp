#pragma once

#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-step/fn/PreparePlanetSteps.hpp"
#include "planet/fn/PlanetState.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

inline bool samePulseStocks(const world::MaterialInventory& actual, const world::MaterialInventory& expected) {
    if (actual.surfaceDisplacementsMeters != expected.surfaceDisplacementsMeters ||
        actual.basalDisplacementsMeters != expected.basalDisplacementsMeters) {
        return false;
    }
    for (std::size_t panel = 0; panel < expected.blocks.size(); ++panel) {
        const auto& left = actual.blocks[panel];
        const auto& right = expected.blocks[panel];
        if (left.size() != right.size()) {
            return false;
        }
        for (std::size_t plane = 0; plane < left.size(); ++plane) {
            if (left[plane] == right[plane]) {
                continue;
            }
            if (!left[plane] || !right[plane] || left[plane]->codes != right[plane]->codes ||
                left[plane]->palette != right[plane]->palette ||
                !std::ranges::equal(
                    left[plane]->portions, right[plane]->portions, [](const auto& observed, const auto& reference) {
                        return observed.identifier == reference.identifier && observed.origin == reference.origin &&
                               observed.composition == reference.composition && observed.balance == reference.balance;
                    })) {
                return false;
            }
        }
    }
    return true;
}

inline bool samePulse(const simulation::planet::PlanetState& actual, const simulation::planet::PlanetState& expected) {
    const auto& left = actual.thermal;
    const auto& right = expected.thermal;
    const auto& flow = *actual.materials->mantleFlow;
    const auto& reference = *expected.materials->mantleFlow;
    return actual.clock.epochSeconds == expected.clock.epochSeconds &&
           actual.clock.localSeconds == expected.clock.localSeconds &&
           actual.astronomy.planet.solarDaySeconds == expected.astronomy.planet.solarDaySeconds &&
           actual.astronomy.planet.wrappedSpinPhaseRadians == expected.astronomy.planet.wrappedSpinPhaseRadians &&
           actual.incidentSolarIrradianceWattsPerSquareMeter == expected.incidentSolarIrradianceWattsPerSquareMeter &&
           actual.incidentSolarEnergy && expected.incidentSolarEnergy &&
           actual.incidentSolarEnergy->durationSeconds == expected.incidentSolarEnergy->durationSeconds &&
           actual.incidentSolarEnergy->joulesPerSquareMeter == expected.incidentSolarEnergy->joulesPerSquareMeter &&
           actual.spinProjection.fractions == expected.spinProjection.fractions &&
           simulation::time::areSimulationClocksEqual(left.anchor, right.anchor) && left.budget == right.budget &&
           left.anchorBudget == right.anchorBudget && left.appliedEnergyCounts == right.appliedEnergyCounts &&
           left.appliedSurfaceMassCounts == right.appliedSurfaceMassCounts &&
           simulation::time::areSimulationClocksEqual(flow.start, reference.start) &&
           flow.durationSeconds == reference.durationSeconds && flow.outwardHeatCounts == reference.outwardHeatCounts &&
           flow.transfers == reference.transfers && flow.surfaceTransfers == reference.surfaceTransfers &&
           flow.basalTransfers == reference.basalTransfers && flow.sheetTransfers == reference.sheetTransfers &&
           flow.openingBasalDisplacementsMeters == reference.openingBasalDisplacementsMeters &&
           flow.openingDynamicSupportMeters == reference.openingDynamicSupportMeters &&
           flow.openingUpperSupportMeters == reference.openingUpperSupportMeters &&
           flow.openingHeightsMeters == reference.openingHeightsMeters && *flow.responses == *reference.responses &&
           *flow.motions == *reference.motions &&
           *flow.loopRatesCubicMetersPerSecond == *reference.loopRatesCubicMetersPerSecond &&
           *flow.conductanceWattsPerKelvin == *reference.conductanceWattsPerKelvin &&
           samePulseStocks(*actual.materials->inventory, *expected.materials->inventory);
}

inline bool verifyPlanetPulses(const simulation::planet::PlanetState& planet) {
    using namespace simulation::planet;
    using namespace simulation::time;
    using namespace engine::surfaceExplorer;
    constexpr double period = 1. / 128.;
    const auto boundary = nextThermalAnchor(planet.thermal.anchor);
    if (!sharesPlanetInterval(planet, boundary) ||
        sharesPlanetInterval(planet, advanceSimulationClock(boundary, period))) {
        return false;
    }
    // Force a terrain replacement on the first pulse even if the remaining
    // displacements happen to round to the same voxel tops.
    world::MaterialInventory displaced{};
    displaced.grid = planet.grid;
    displaced.surfaceDisplacementsMeters.resize(planet.grid->totalCellCount);
    displaced.surfaceDisplacementsMeters.front() = 4000.;
    auto terrain = prepareSurfaceRelief(displaced);
    auto serial = planet;
    auto previous = planet.materials;
    std::uint64_t revision = 9;
    for (const std::size_t count : {7, 5, 2}) {
        StepProgress progress;
        const PlanetStepRequest request{
            serial, advanceSimulationClock(serial.clock, period), 71, revision, 750., terrain, period, count};
        const auto batch = preparePlanetSteps(request, progress);
        if (batch.size() != count || progress.fraction.load() != 1.) {
            return false;
        }
        for (const auto& step : batch) {
            const auto target = advanceSimulationClock(serial.clock, period);
            auto expected = advancePlanet(serial, target);
            if (!expected || !step.candidate || step.inputMaterials != previous || step.inputTerrain != terrain ||
                step.inputClock.epochSeconds != serial.clock.epochSeconds ||
                step.inputClock.localSeconds != serial.clock.localSeconds ||
                !areSimulationClocksEqual(step.target, target) || !samePulse(*step.candidate, *expected)) {
                std::fprintf(stderr, "[planet-ticks] Pulse mismatch at %.17g + %.17g s, revision %llu\n",
                             target.epochSeconds, target.localSeconds, static_cast<unsigned long long>(revision + 1));
                return false;
            }
            const auto expectedTerrain = prepareSurfaceRelief(*expected->materials->inventory, terrain);
            const auto& map = step.surfaceMap;
            const auto expectedMap = buildPlanetSessionMap(*expected, 0, 71, ++revision, 750.);
            if (!expectedTerrain || !step.terrain || !step.terrain->planetaryCells ||
                step.terrain->revision != expectedTerrain->revision ||
                (step.terrain == terrain) != (expectedTerrain == terrain) ||
                !std::ranges::equal(step.terrain->planetaryCells->cellColumns,
                                    expectedTerrain->planetaryCells->cellColumns, {}, &SurfaceVoxelColumn::topLayer,
                                    &SurfaceVoxelColumn::topLayer) ||
                !expectedMap || map.worldRunIdentifier != 71 || map.snapshotRevision != revision ||
                map.volumeDepthMeters != 750. || !matchesPlanetGeometry(*step.candidate, map) ||
                !matchesPlanetSunlight(*expected, map.solarIrradiance, map.solarEnergy) ||
                !std::ranges::equal(map.temperature.values, expectedMap->temperature.values,
                                    [](double actual, double reference) {
                                        return actual == reference || (std::isnan(actual) && std::isnan(reference));
                                    })) {
                return false;
            }
            serial = std::move(*expected);
            previous = step.candidate->materials;
            terrain = step.terrain;
        }
        // Start a new independent batch with the serial endpoint as its input.
        previous = serial.materials;
    }
    StepProgress progress;
    PlanetStepRequest invalid{planet, advanceSimulationClock(planet.clock, period), 71, 9, 750., terrain, period, 7};
    invalid.confirmed.astronomy.planet.solarDaySeconds = 0.;
    const auto rejected = preparePlanetSteps(invalid, progress);
    return rejected.size() == 1 && !rejected.front().candidate;
}

} // namespace derivean::application::test
