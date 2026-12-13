#pragma once

#include "MaterialMapFixture.hpp"
#include "PlanetTickTestSteps.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "world-archive/service/BlockStore.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>

namespace derivean::application::test {

inline bool verifyMaterialProbe() {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using Depth = ui::PlanetGridControlAction::Depth;
    using State = world::MaterialState;
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    const auto grid = world::buildWorldGrid(6, std::array{6000., 10000., 12000.}, 10000.);
    auto& planet = session.planetState;
    planet.grid = grid;
    planet.incidentSolarIrradianceWattsPerSquareMeter.resize(grid->totalCellCount);
    const auto inventory = materialMapFixture(grid);
    planet.materials = std::make_shared<const simulation::planet::PlanetMaterials>(inventory);
    prepareTickMap(session);
    const auto& map = session.surfaceMap;
    const auto probe = [&](std::size_t cell) {
        const auto& direction = grid->cellDirections.at(cell);
        session.navigation.pickedSurfaceDirection =
            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        return resolveCurrentProbedPlanetCell(session, PlanetSessionStage::GenerationInspector).value().material;
    };
    setPlanetLayer(session, Mode::Material);
    if (probe(0).state != State::Empty || probe(grid->totalCellCount - 1).state != State::Unavailable ||
        !moveVolumeSlice(session, Depth::Inward) || probe(0).identity != world::MaterialIdentity{"silicate", 1} ||
        !moveVolumeSlice(session, Depth::Center) || probe(0).identity != world::MaterialIdentity{"metal", 1} ||
        !moveVolumeSlice(session, Depth::Surface) || probe(0).state != State::Empty) {
        return false;
    }
    setPlanetLayer(session, Mode::EnergyDeviation);
    if (!moveVolumeSlice(session, Depth::Inward) ||
        std::round(probe(0).specificEnergyDeviationJoulesPerKilogram.value_or(0.)) != -20000.) {
        return false;
    }
    const auto revision = map.visualRevision;
    const auto depthMeters = map.volumeDepthMeters;
    const auto expectedColors = map.material.colors;
    const auto expectedDeviation = map.energyDeviation;
    const auto expectedVolumes = map.cellVolume.values;

    // A checkpoint backing the previously valid slice has a missing central plane.
    // Leave all other blocks intact and inject the bad disk offset only into the test stock.
    auto damaged = *inventory;
    damaged.blocks[world::centerBlock].clear();
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@app") {
        directory = directory.parent_path();
    }
    directory /= ".out";
    std::filesystem::create_directories(directory);
    const auto path =
        directory / ("broken-plane-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::ofstream(path, std::ios::binary).put('X');
    const std::map<world::BlockKey, std::uint64_t> offsets{{{world::centerBlock, grid->panelWidth / 2}, 0}};
    damaged.backing = std::make_shared<world::BlockStore>(world::archive::CheckpointFile(path), offsets,
                                                          std::vector<std::size_t>{}, 1);
    session.surfaceMap.inventory = std::make_shared<const world::MaterialInventory>(std::move(damaged));
    const bool retained = !moveVolumeSlice(session, Depth::Center) && map.depthReadFailed &&
                          map.visualRevision == revision && map.volumeDepthMeters == depthMeters &&
                          map.material.colors == expectedColors && map.cellVolume.values == expectedVolumes &&
                          map.energyDeviation.values == expectedDeviation.values &&
                          map.energyDeviation.colors == expectedDeviation.colors &&
                          probe(0).specificEnergyDeviationJoulesPerKilogram == expectedDeviation.values.front();
    session.surfaceMap.inventory = inventory;
    std::filesystem::remove(path);
    return retained && moveVolumeSlice(session, Depth::Center) && !map.depthReadFailed &&
           probe(0).identity == world::MaterialIdentity{"metal", 1} &&
           std::round(probe(0).specificEnergyDeviationJoulesPerKilogram.value_or(0.)) == 20000.;
}

} // namespace derivean::application::test
