#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-material/fn/SpecificEnergyDeviation.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::application::test {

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
        if (before.identifier != after.identifier || before.balance.mass != after.balance.mass ||
            before.balance.internalEnergy <= after.balance.internalEnergy ||
            temperature <= thermal->temperatureKelvin || reading.specificInternalEnergyJoulesPerKilogram != energy ||
            reading.specificEnergyDeviationJoulesPerKilogram != specificEnergyDeviation(*reading.identity, *energy) ||
            reading.silicate->meltMassFraction != thermal->meltMassFraction ||
            reading.silicate->temperatureKelvin != thermal->temperatureKelvin) {
            std::fprintf(stderr,
                         "[thermal-tick] Cell %zu at %.5f m, previous %.17g K, map %.17g K, expected %.17g K, "
                         "map %.17g J/kg, expected %.17g J/kg and unchanged rock mass and identifier\n",
                         cell, depth, temperature, reading.silicate->temperatureKelvin, thermal->temperatureKelvin,
                         map.specificInternalEnergy.values.at(cell), *energy);
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
