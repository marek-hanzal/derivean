#include "GpuContractTests.hpp"
#include "SurfaceHeightFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "plate-map/PlateFixture.hpp"
#include "relief-map/fn/PackReliefMap.hpp"
#include "thermal-globe/MotionMapReadback.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cstdio>

namespace derivean::application::test {

bool verifyReliefInspector(const render::device::GraphicsDevice& graphicsDevice,
                           const simulation::planet::PlanetState& initial,
                           const simulation::planet::PlanetState& moved);

namespace {
using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
using namespace simulation::planet;

// Independent display inputs. Hold the measured motion fixed while varying surface and base signs.
// Move one upper and one lower balance in opposite directions across the panel seam at cell 95.
PlanetState movedReliefFixture(PlanetState planet) {
    planet = surfaceHeightFixture(std::move(planet), -12.5);
    auto materials = std::make_shared<PlanetMaterials>(*planet.materials);
    auto faults = std::make_shared<FaultSurvey>();
    faults->tracesByCell.resize(planet.grid->totalCellCount);
    materials->faultSurvey = faults;
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    inventory->basalDisplacementsMeters.clear();
    for (double height : inventory->surfaceDisplacementsMeters) {
        inventory->basalDisplacementsMeters.push_back(height > 0. ? -2.25 : 2.25);
    }
    auto flow = std::make_shared<MantleFlow>(*materials->mantleFlow);
    const auto& network = *materials->network;
    flow->openingHeightsMeters = inventory->surfaceDisplacementsMeters;
    flow->openingBasalDisplacementsMeters = inventory->basalDisplacementsMeters;
    flow->sheetTransfers.resize(network.edges.size());
    flow->openingDynamicSupportMeters.resize(planet.grid->totalCellCount);
    flow->openingUpperSupportMeters.resize(planet.grid->totalCellCount);
    flow->openingDynamicSupportMeters[samplePlateCell] = -3.75;
    flow->openingUpperSupportMeters[samplePlateCell] = 1.125;
    flow->surfaceTransfers.resize(network.edges.size());
    flow->basalTransfers.resize(network.edges.size());
    const auto edge = network.edgeBySide[samplePlateCell][3];
    const auto kilogram = world::makeBalance(1., 0.).value().mass;
    flow->surfaceTransfers[edge] = -1024 * kilogram;
    flow->basalTransfers[edge] = 512 * kilogram;
    materials->inventory = inventory;
    materials->mantleFlow = flow;
    planet.materials = materials;
    return planet;
}

bool checkColors(motionMap::MotionMapReadback& readback, const render::world::PlanetSurfaceMap& map, bool initial) {
    using namespace motionMap;
    using namespace render::world;
    engine::camera::CameraState camera;
    camera.orbitalDistanceUnits = 20.f;
    camera.orbitalFlatZoom = 4.f;
    for (const auto cell : {samplePlateCell, samplePlateCell - 1}) {
        const auto up = map.grid->cellDirections[cell];
        centerSurfaceNavigationOn(camera, {up.coordinateX, up.coordinateY, up.coordinateZ}, aspect);
        const double fraction = initial ? 0.5 : cell == samplePlateCell ? 1. : 0.;
        const auto fill = surfaceMapColor(fraction, Mode::Relief);
        const auto base = surfaceMapColor(1. - fraction, Mode::Relief);
        for (const bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            for (const bool grid : {false, true}) {
                if (!readback.draw(camera, map, Mode::Relief, grid, [&](const auto* pixels) {
                        return nearColor(readback.target, pixels, 400, 300, base) &&
                               nearColor(readback.target, pixels, 412, 300, fill) &&
                               (!initial || grid || nearColor(readback.target, pixels, 426, 274, fill));
                    })) {
                    std::fprintf(stderr, "Relief fill/dot at %zu initial=%d flat=%d grid=%d\n", cell, initial, flat,
                                 grid);
                    return false;
                }
            }
        }
    }
    return true;
}
} // namespace

bool verifyReliefMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    auto initial = plateFixture();
    auto materials = std::make_shared<PlanetMaterials>(*initial.materials);
    const auto moved = movedReliefFixture(initial);
    materials->mantleFlow.reset();
    initial.materials = materials;
    initial.clock = {};
    auto map = buildPlanetSessionMap(initial, 1, 1, 1, 750., Mode::Relief).value();
    motionMap::MotionMapReadback readback;
    if (!readback.initialize(graphicsDevice) || !checkColors(readback, map, true)) {
        return false;
    }
    map = buildPlanetSessionMap(moved, 2, 1, 2, 750., Mode::Relief).value();
    const auto records = packReliefMap(map);
    if (records.size() != 3 * map.grid->totalCellCount || records[samplePlateCell].w != 12.5f ||
        records[samplePlateCell - 1].w != -12.5f || !checkColors(readback, map, false)) {
        return false;
    }
    engine::camera::CameraState camera;
    camera.orbitalDistanceUnits = 20.f;
    camera.orbitalAzimuthRadians = camera.orbitalElevationRadians = 0.f;
    // Keep the grid, inventory and depth fixed across both uploads. Removing the survey must remove every arrow.
    for (int length : {26, 0}) {
        for (bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            if (!readback.draw(camera, map, Mode::Relief, false, [&](const auto* pixels) {
                    return motionMap::checkArrow(readback.target, pixels, length, false);
                })) {
                return false;
            }
        }
        map.mantleFlow.reset();
    }
    auto malformed = std::make_shared<world::MaterialInventory>(*map.inventory);
    malformed->basalDisplacementsMeters.pop_back();
    map.inventory = malformed;
    if (hasRelief(map) || !packReliefMap(map).empty()) {
        return false;
    }
    std::printf("[relief-map] 16 paired fill/base samples, globe and flat, east arrows 26/0 px, readback %.3f ms\n",
                readback.milliseconds);
    return verifyReliefInspector(graphicsDevice, initial, moved);
}

} // namespace derivean::application::test
