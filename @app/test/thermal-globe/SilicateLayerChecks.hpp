#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

inline bool verifySilicateMixtures(const render::world::PlanetSurfaceMap& reference) {
    using namespace render::world;
    const auto& grid = *reference.grid;
    const world::MaterialIdentity rock{"silicate", 1};
    auto stock = world::makeInventory(reference.grid, {{rock, "solid"}}, {{{{"silicate", 1.}}}}, {"origin"}).value();
    const auto address = [&](std::size_t cell) {
        return world::sampleVolume(grid, {}, grid.cellDirections.at(cell), 750.).value().address;
    };
    const auto portion = [&](std::size_t cell, double mass, double joulesPerKilogram) {
        return world::MaterialContribution{
            rock, {.balance = world::makeBalance(mass, mass * joulesPerKilogram).value(), .origin = address(cell)}};
    };
    // Two co-located kilograms, then their equilibrated counterpart. In the last cell the hot
    // portion occupies twice the support, so only half of its two kilograms enter the local mean.
    const auto cube = world::probeCube(grid, grid.cellDirections.at(2), 750.);
    const world::MaterialLayout layout{
        cube.centerMeters, cube.axes, {}, {{{}, .5, {{0, 1}}}, {{.5, 0., 0.}, .5, {{1}}}}};
    if (!world::assignMaterial(stock, address(0), std::array{portion(0, 1., .5e6), portion(0, 1., 4.5e6)}, true) ||
        !world::assignMaterial(stock, address(1), std::array{portion(1, 2., 2.5e6)}) ||
        !world::assignMaterial(stock, address(2), std::array{portion(2, 1., .5e6), portion(2, 2., 4.5e6)}) ||
        !world::assignLayout(stock, address(2), layout)) {
        return false;
    }
    auto map = buildPlanetSurfaceMap(reference.grid, 1, 1, 1, {},
                                     std::make_shared<const world::MaterialInventory>(std::move(stock)),
                                     reference.hydrostaticProfile);
    if (!setVolumeDepth(map, 750.)) {
        return false;
    }
    // Here 0.5 and 4.5 MJ/kg give 500 K solid and 4100 K liquid, but homogeneous 2.5 MJ/kg
    // is already fully molten. The located supports use numerical cube intersections. Allow their
    // 1e-12 relative volume tolerance when forming density ratios, with unit scale for fractions.
    constexpr double tolerance = 1.e-12;
    for (std::size_t cell : {0U, 1U, 2U}) {
        const auto reading = readMapMaterial(map, cell);
        const double temperature = cell == 1 ? 2100. : 2300.;
        const double fraction = cell == 1 ? 1. : .5;
        if (!reading.silicate || !reading.specificInternalEnergyJoulesPerKilogram ||
            !(std::abs(*reading.specificInternalEnergyJoulesPerKilogram - 2.5e6) <= tolerance * 2.5e6) ||
            !(std::abs(reading.silicate->temperatureKelvin - temperature) <= tolerance * temperature) ||
            !(std::abs(reading.silicate->meltMassFraction - fraction) <= tolerance)) {
            std::fprintf(
                stderr,
                "750 m cell %zu expected 2500000 J/kg, %.1f K and %.2f melt, got %.17g J/kg, %.17g K and %.17g melt\n",
                cell, temperature, fraction, map.specificInternalEnergy.values.at(cell),
                map.temperature.values.at(cell), map.meltFraction.values.at(cell));
            return false;
        }
    }
    for (const auto* layer : {&map.temperature, &map.meltFraction}) {
        if (layer->colors[0] == layer->colors[1] || layer->colors[0] != layer->colors[2] ||
            !std::isnan(layer->values[3]) || layer->colors[3] != undefinedSilicateColor) {
            return false;
        }
    }
    return true;
}

template <typename CheckPixel>
bool verifySilicateLayers(render::world::PlanetSurfaceMap& map, const CheckPixel& checkPixel) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    if (!verifySilicateMixtures(map) || !setVolumeDepth(map, 0.) || readMapMaterial(map, 0).silicate ||
        !checkPixel(Temperature) || !checkPixel(MeltFraction) || !setVolumeDepth(map, 750.)) {
        return false;
    }
    // Round-off from the homogeneous control must stay invisible.
    if (!std::ranges::all_of(map.temperature.colors, [&](auto color) {
            return color == map.temperature.colors.front();
        })) {
        return false;
    }
    const auto shallow = readMapMaterial(map, 0).silicate;
    if (!shallow || shallow->meltMassFraction != 1. || !checkPixel(Temperature) || !checkPixel(MeltFraction) ||
        !setVolumeDepth(map, 1'400'000.)) {
        return false;
    }
    const auto deep = readMapMaterial(map, 0).silicate;
    if (!deep || deep->temperatureKelvin <= shallow->temperatureKelvin || deep->meltMassFraction <= 0. ||
        deep->meltMassFraction >= shallow->meltMassFraction || deep->solidusKelvin <= shallow->solidusKelvin ||
        !checkPixel(Temperature) || !checkPixel(MeltFraction)) {
        return false;
    }
    // Change only the pressure input to the GPU cache. A pressure beyond the model domain
    // must replace every previously uploaded silicate color with the missing-data swatch.
    auto beyond = *map.hydrostaticProfile;
    for (auto& shell : beyond.shells) {
        shell.outerPressurePascals += 141.e9;
    }
    auto unavailable =
        buildPlanetSurfaceMap(map.grid, map.visualRevision - 1, 1, 1, {}, map.inventory,
                              std::make_shared<const simulation::planet::HydrostaticProfile>(std::move(beyond)));
    if (!setVolumeDepth(unavailable, map.volumeDepthMeters) || unavailable.visualRevision != map.visualRevision ||
        readMapMaterial(unavailable, 0).silicate || unavailable.meltingInterval) {
        return false;
    }
    for (auto mode : {MeltFraction, Temperature}) {
        if (!checkPixel(mode)) {
            return false;
        }
        std::swap(map, unavailable);
        const auto* layer = selectPlanetSurfaceMapLayer(map, mode);
        const bool changed = layer && layer->colors.front() == undefinedSilicateColor && checkPixel(mode);
        std::swap(map, unavailable);
        if (!changed || !checkPixel(mode)) {
            return false;
        }
    }
    std::printf(
        "[silicate-layers] 750 m %.1f K, %.3f melt, 1400 km %.1f K, %.3f melt, mixed 2300 K vs uniform 2100 K\n",
        shallow->temperatureKelvin, shallow->meltMassFraction, deep->temperatureKelvin, deep->meltMassFraction);
    return setVolumeDepth(map, map.grid->planetRadiusMeters) && !readMapMaterial(map, 0).silicate &&
           checkPixel(Temperature) && checkPixel(MeltFraction);
}

} // namespace derivean::application::test
