#pragma once

#include "MantleMapFixture.hpp"
#include "SupportMapFixture.hpp"
#include "SurfaceHeightFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

template <typename CheckPixel>
bool verifyDisplacedMantleLayers(render::world::PlanetSurfaceMap& map, const simulation::planet::PlanetState& initial,
                                 const CheckPixel& checkPixel) {
    using namespace render::world;
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    auto planet = surfaceHeightFixture(mantleMapFixture(cooledSupportFixture(initial), 1), 1200.);
    auto materials = std::make_shared<simulation::planet::PlanetMaterials>(*planet.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    const auto& grid = *planet.grid;
    const double baseDepth = grid.planetRadiusMeters / 64.;
    auto& offsets = inventory->basalDisplacementsMeters;
    offsets.resize(grid.totalCellCount);
    for (std::size_t cell = 0; cell < offsets.size(); ++cell) {
        offsets[cell] = cell % 2 == 0 ? -250. : 250.;
    }
    // A moving base also changes ownership when the local surface stays put.
    inventory->surfaceDisplacementsMeters[2] = 0.;
    inventory->surfaceDisplacementsMeters[3] = 0.;
    materials->inventory = inventory;
    planet.materials = materials;

    // Only the stationary surface snaps to the reference cut. A displaced column can still contain rock.
    auto shallow = std::make_shared<world::MaterialInventory>(*inventory);
    const double step = grid.planetRadiusMeters - std::nextafter(grid.planetRadiusMeters, 0.);
    shallow->basalDisplacementsMeters.assign(grid.totalCellCount, 0.);
    shallow->surfaceDisplacementsMeters.assign(grid.totalCellCount, 0.);
    shallow->surfaceDisplacementsMeters[1] = -step;
    const auto cut = buildPlanetSurfaceMap(planet.grid, 12, 1, 1, {}, shallow, materials->hydrostaticProfile, 2. * step,
                                           materials->mantleFlow);
    const bool visible = hasMantleLayers(cut) && intersectsMantle(cut, 2. * step) && !intersectsMantle(cut, step) &&
                         std::isnan(cut.radialVelocity.values[0]) && cut.mantleLayerIndices[1] == 3 &&
                         cut.mixingHeat.values[1] == -6.;
    if (!visible) {
        std::fprintf(stderr, "Expected mantle in cell 1 only at %.17g m, layers %d, intersects %d\n", 2. * step,
                     hasMantleLayers(cut), intersectsMantle(cut, 2. * step));
    }

    auto projection = buildPlanetSessionMap(planet, 11, 1, 1, baseDepth);
    if (!projection) {
        return false;
    }
    map = std::move(*projection);
    for (double offset : {-250., -249.875, 0., 250., 250.125}) {
        const double depth = baseDepth + offset;
        if (!setVolumeDepth(map, depth) || !matchesPlanetGeometry(planet, map) || !hasMantleLayers(map)) {
            return false;
        }
        for (std::size_t cell = 0; cell < 4; ++cell) {
            const auto sample = world::sampleVolume(grid, {}, grid.cellDirections[cell], depth);
            if (!sample) {
                return false;
            }
            const auto owner = world::displacedOwner(*inventory, sample->address, grid.planetRadiusMeters - depth);
            const auto stock = world::materialAt(*inventory, owner);
            const double volume =
                world::volumeCubicMeters(grid, owner) + world::surfaceVolumeChangeCubicMeters(*inventory, owner);
            const auto material = readMapMaterial(map, cell);
            const auto silicate = simulation::planet::sampleSilicate(stock, map.hydrostatics->selected.pressurePascals);
            if (map.cellVolume.values[cell] != sample->volumeCubicMeters || stock.portions.size() != 1 ||
                material.densityKilogramsPerCubicMeter !=
                    world::massKilograms(stock.portions.front().balance) / volume ||
                material.specificInternalEnergyJoulesPerKilogram !=
                    world::specificInternalEnergyJoulesPerKilogram(stock) ||
                !silicate || !material.silicate ||
                material.silicate->temperatureKelvin != silicate->temperatureKelvin ||
                material.silicate->meltMassFraction != silicate->meltMassFraction) {
                std::fprintf(stderr, "Depth %.9g m cell %zu: material differs from stock in plane %u\n", depth, cell,
                             owner.root[2]);
                return false;
            }
            const auto layer = offset <= -offsets[cell] ? 3U : 2U;
            const double radial = (cell + 1) * (layer == 3 ? 12.e-9 : 9.e-9);
            const double heat = (cell + 1) * (layer == 3 ? -3. : 5.);
            // As in the mantle fixture, allow roundoff of the geographic basis and dot product.
            if (owner.root[2] != grid.transitionIntervals + layer || map.mantleLayerIndices[cell] != layer ||
                !(std::abs(map.radialVelocity.values[cell] - radial) <= 2.e-23) ||
                map.mixingHeat.values[cell] != heat) {
                std::fprintf(stderr,
                             "Depth %.9g m cell %zu: owner %u, map %u, %.17g m/s, %g J, expected %u, %.17g +/- 2e-23 "
                             "m/s, %g J\n",
                             depth, cell, owner.root[2] - grid.transitionIntervals, map.mantleLayerIndices[cell],
                             map.radialVelocity.values[cell], map.mixingHeat.values[cell], layer, radial, heat);
                return false;
            }
        }
        if (offset == 0. && (!checkPixel(MantleFlow) || !checkPixel(MixingHeat))) {
            return false;
        }
    }

    std::printf("[displaced-mantle] Moving and stationary surfaces, opposite basal offsets, exact cuts %s\n",
                visible ? "PASS" : "FAIL");
    return visible;
}

} // namespace derivean::application::test
