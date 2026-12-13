#pragma once

#include "MantleLayerChecks.hpp"
#include "SilicateLayerChecks.hpp"
#include "SurfaceHeightChecks.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

namespace derivean::application::test {

template <typename CheckPixel>
bool verifyHydrostaticLayers(render::world::PlanetSurfaceMap& map, const CheckPixel& checkPixel) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    using namespace simulation::planet;
    PlanetState planet;
    planet.grid = world::buildWorldGrid(10, referenceRadiiMeters, planetReferenceRadiusMeters);
    planet.incidentSolarIrradianceWattsPerSquareMeter.resize(planet.grid->totalCellCount);
    auto inventory = makeInitialInventory(planet.grid, std::nullopt);
    auto profile = inventory ? deriveHydrostaticProfile(*inventory) : std::nullopt;
    if (!profile) {
        return false;
    }
    planet.materials =
        std::make_shared<const PlanetMaterials>(std::make_shared<const world::MaterialInventory>(std::move(*inventory)),
                                                std::make_shared<const HydrostaticProfile>(std::move(*profile)));
    const auto& grid = *planet.grid;
    map = buildPlanetSurfaceMap(planet.grid, 1, 1, 1, {}, planet.materials->inventory);
    if (map.hydrostatics || selectPlanetSurfaceMapLayer(map, Gravity) || selectPlanetSurfaceMapLayer(map, Pressure) ||
        selectPlanetSurfaceMapLayer(map, Temperature) || selectPlanetSurfaceMapLayer(map, MeltFraction) ||
        !setVolumeDepth(map, 750.) || readMapMaterial(map, 0).silicate || matchesPlanetGeometry(planet, map)) {
        return false;
    }
    auto projection = buildPlanetSessionMap(planet, 2, 1, 1);
    if (!projection) {
        return false;
    }
    map = std::move(*projection);
    const auto verifyDepth = [&](double depthMeters) {
        if (!setVolumeDepth(map, depthMeters) || !matchesPlanetGeometry(planet, map)) {
            return false;
        }
        const auto expected = simulation::planet::sampleHydrostaticProfile(*planet.materials->hydrostaticProfile,
                                                                           grid.planetRadiusMeters - depthMeters);
        return expected && map.gravity.values.size() == 1 && map.pressure.values.size() == 1 &&
               map.gravity.values.front() == expected->gravityMetersPerSecondSquared &&
               map.pressure.values.front() == expected->pressurePascals && checkPixel(Gravity) && checkPixel(Pressure);
    };
    if (!verifyDepth(0.)) {
        return false;
    }
    const auto surfaceGravity = map.gravity.colors.front();
    const auto surfacePressure = map.pressure.colors.front();
    if (!verifyDepth(grid.planetRadiusMeters - grid.outerRadiusMeters) ||
        !verifyDepth(grid.planetRadiusMeters - grid.sphericalRadiiMeters.front()) ||
        !verifyDepth(grid.planetRadiusMeters) || surfaceGravity == map.gravity.colors.front() ||
        surfacePressure == map.pressure.colors.front()) {
        return false;
    }
    // A failed slice must retain both radial values and both material and radial colors.
    const auto revision = map.visualRevision;
    const auto centerPressure = map.pressure.colors.front();
    const auto centerMaterial = map.material.colors;
    if (setVolumeDepth(map, grid.planetRadiusMeters + 1.) || map.visualRevision != revision ||
        map.volumeDepthMeters != grid.planetRadiusMeters || map.material.colors != centerMaterial ||
        map.pressure.colors.front() != centerPressure || !checkPixel(Pressure)) {
        return false;
    }
    if (!verifySilicateLayers(map, checkPixel)) {
        return false;
    }
    map.pressure.colors.clear();
    if (selectPlanetSurfaceMapLayer(map, Pressure) || selectPlanetSurfaceMapLayer(map, Temperature) ||
        selectPlanetSurfaceMapLayer(map, MeltFraction) || matchesPlanetGeometry(planet, map)) {
        return false;
    }
    return verifySurfaceHeight(map, planet, checkPixel) && verifyMantleLayers(map, planet, checkPixel);
}

} // namespace derivean::application::test
