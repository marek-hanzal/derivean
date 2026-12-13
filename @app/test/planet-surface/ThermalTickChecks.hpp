#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-material/fn/SpecificEnergyDeviation.hpp"
#include "planet-surface/fn/PlanetPacing.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::application::test {

// A busy worker can leave one source opportunity every three frames at 60 Hz.
// Draining a backlog repeatedly within the same frame can mask lost time.
inline bool verifySteadyPulseBudget() {
    constexpr std::uint64_t durationSeconds = 10;
    constexpr std::uint64_t period = SDL_NS_PER_SECOND / 128;
    for (const std::uint64_t rate : {20, 30, 60, 144}) {
        PlanetSurfaceSessionState session;
        session.runningClock = true;
        session.timeline.confirmedClock = session.timeline.targetClock = simulation::chronology::planetGenerationEnd;
        session.liveOriginNanoseconds = 0;
        std::uint64_t issued = 0;
        for (std::uint64_t frame = 1; frame <= durationSeconds * rate; ++frame) {
            const auto time = frame * SDL_NS_PER_SECOND / rate;
            const auto due = duePlanetTicks(session, time, period);
            session.liveOriginNanoseconds += due * period;
            issued += due;
        }
        if (issued != durationSeconds * 128) {
            std::fprintf(stderr, "[planet-ticks] %llu polls/s issued %llu pulses in 10 s, expected 1280\n",
                         static_cast<unsigned long long>(rate), static_cast<unsigned long long>(issued));
            return false;
        }
    }
    return true;
}

inline bool verifyThermalTick() {
    using namespace simulation::planet;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetStepWorker worker;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.planetState = initializePlanet().value();
    prepareTickMap(session);
    const auto& map = session.surfaceMap;
    const auto grid = map.grid;
    constexpr std::size_t cell = 2681;
    const auto direction = grid->cellDirections.at(cell);
    session.navigation.opened = true;
    session.navigation.pickedSurfaceDirection =
        glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};

    // The first worker starts over empty space. Select a silicate cut before publication.
    // The next worker prepares that cut itself. Both paths must display the newly committed joules.
    for (auto mode : {Mode::Temperature, Mode::MeltFraction}) {
        const auto previous = session.planetState.materials;
        if (requestPlanetAdvance(session, 2.) ||
            (mode == Mode::Temperature && !moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward))) {
            return false;
        }
        setPlanetLayer(session, mode);
        const auto visualRevision = map.visualRevision;
        const auto depth = map.volumeDepthMeters;
        const auto sample = world::sampleVolume(*grid, {}, direction, depth);
        if (!sample || !map.hydrostatics || map.inventory != previous->inventory) {
            return false;
        }
        const auto pressure = map.hydrostatics->selected.pressurePascals;
        const auto original = world::materialAt(*previous->inventory, sample->address);
        const auto temperature = map.temperature.values.at(cell);
        if (original.portions.size() != 1 || !drainPlanet(session) || session.navigation.mapMode != mode ||
            session.planetState.materials == previous || map.inventory == previous->inventory ||
            map.hydrostaticProfile != previous->hydrostaticProfile || map.volumeDepthMeters != depth ||
            map.grid != grid || map.visualRevision <= visualRevision ||
            map.snapshotRevision != session.snapshotRevision || !matchesPlanetGeometry(session.planetState, map) ||
            !matchesPlanetSunlight(session.planetState, map.solarIrradiance, map.solarEnergy)) {
            return false;
        }
        const auto current = world::materialAt(*map.inventory, sample->address);
        const auto probe = resolveCurrentProbedPlanetCell(session, PlanetSessionStage::GenerationInspector);
        const auto thermal = sampleSilicate(current, pressure);
        const auto energy = world::specificInternalEnergyJoulesPerKilogram(current);
        if (current.portions.size() != 1 || !probe || probe->gridCellIndex != cell || !probe->material.silicate ||
            !thermal || !energy || !probe->material.identity) {
            return false;
        }
        const auto& before = original.portions.front();
        const auto& after = current.portions.front();
        const auto& reading = probe->material;
        const double height = world::surfaceDisplacementMeters(*map.inventory, cell);
        const auto support =
            sample->volumeCubicMeters + world::surfaceVolumeChangeCubicMeters(*map.inventory, sample->address);
        const auto density = world::massKilograms(after.balance) / support;
        if (before.identifier != after.identifier || probe->surfaceHeightMeters != height ||
            map.surfaceHeight.values.at(cell) != height || reading.densityKilogramsPerCubicMeter != density ||
            // An incoming parcel can increase total joules while the stock cools.
            world::specificEnergyJoulesPerKilogram(before.balance.internalEnergy, before.balance.mass) <= *energy ||
            temperature <= thermal->temperatureKelvin || reading.specificInternalEnergyJoulesPerKilogram != energy ||
            reading.specificEnergyDeviationJoulesPerKilogram != specificEnergyDeviation(*reading.identity, *energy) ||
            reading.silicate->meltMassFraction != thermal->meltMassFraction ||
            reading.silicate->temperatureKelvin != thermal->temperatureKelvin) {
            std::fprintf(stderr,
                         "[thermal-tick] Cell %zu at %.5f m, previous %.17g K, map %.17g K, expected %.17g K, "
                         "map %.17g J/kg, expected %.17g J/kg and matching height, density and stock identifier\n",
                         cell, depth, temperature, reading.silicate->temperatureKelvin, thermal->temperatureKelvin,
                         map.specificInternalEnergy.values.at(cell), *energy);
            return false;
        }
    }
    return true;
}

inline bool verifyLiveThermalBatch(PlanetSurfaceSessionState& session, std::uint64_t now) {
    using namespace simulation::time;
    const auto initial = session.planetState;
    const auto& map = session.surfaceMap;
    advanceLivePlanetClock(session, now);
    if (!session.computing || session.timeline.acceptedTicks != 1 || !drainPlanet(session) ||
        session.timeline.completedTicks != 7 || map.inventory == initial.materials->inventory ||
        !matchesPlanetGeometry(session.planetState, map) || map.snapshotRevision != session.snapshotRevision) {
        std::fprintf(stderr, "[planet-ticks] Published %llu of 16 due thermal ticks, expected seven fresh maps\n",
                     static_cast<unsigned long long>(session.timeline.completedTicks));
        return false;
    }

    // Only the admitted tick can require a synchronous rebuild at the new depth. The worker
    // must pick up the rest from the next committed snapshot, without losing their time.
    advanceLivePlanetClock(session, now);
    if (!moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward) || !drainPlanet(session) ||
        session.timeline.completedTicks != 8 || map.volumeDepthMeters <= 0.) {
        return false;
    }
    const double depth = map.volumeDepthMeters;
    advanceLivePlanetClock(session, now);
    if (!drainDuePulses(session, now) || session.timeline.completedTicks != 16 ||
        !areSimulationClocksEqual(session.playerTargetClock, {0.125}) || map.volumeDepthMeters != depth ||
        !matchesPlanetGeometry(session.planetState, map) || map.snapshotRevision != session.snapshotRevision) {
        return false;
    }
    const auto direct = simulation::planet::advancePlanet(initial, advanceSimulationClock(initial.clock, 0.125));
    constexpr std::size_t cell = 2681;
    const auto sample = world::sampleVolume(*map.grid, {}, map.grid->cellDirections.at(cell), depth);
    if (!direct || !sample || !areSimulationClocksEqual(session.planetState.clock, direct->clock)) {
        return false;
    }
    const auto expected = world::materialAt(*direct->materials->inventory, sample->address);
    const auto actual = world::materialAt(*map.inventory, sample->address);
    return expected.portions.size() == 1 && actual.portions.size() == 1 &&
           expected.portions.front().balance.internalEnergy == actual.portions.front().balance.internalEnergy &&
           expected.portions.front().balance.mass == actual.portions.front().balance.mass &&
           world::surfaceDisplacementMeters(*direct->materials->inventory, cell) == map.surfaceHeight.values.at(cell) &&
           world::specificInternalEnergyJoulesPerKilogram(expected) == map.specificInternalEnergy.values.at(cell);
}

} // namespace derivean::application::test
