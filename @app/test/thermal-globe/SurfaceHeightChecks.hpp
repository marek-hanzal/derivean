#pragma once

#include "MantleMapFixture.hpp"
#include "SurfaceHeightFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test {

template <typename CheckPixel>
bool verifySurfaceHeight(render::world::PlanetSurfaceMap& map, const simulation::planet::PlanetState& initial,
                         const CheckPixel& checkPixel) {
    using namespace render::world;
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    const auto original = buildPlanetSessionMap(initial, 10, 1, 1);
    if (!original || usesVolumeDepth(SurfaceHeight) || !selectPlanetSurfaceMapLayer(*original, SurfaceHeight)) {
        return false;
    }
    const auto reset = [&] {
        map = *original;
        return map.surfaceHeight.minimum == 0. && map.surfaceHeight.maximum == 0. &&
               map.surfaceHeight.colors.front() == glm::vec4(surfaceMapColor(.5, SurfaceHeight), 1.f) &&
               checkPixel(SurfaceHeight);
    };
    if (!reset()) {
        return false;
    }
    const auto moving = mantleMapFixture(initial, 1);
    constexpr double height = 1200.;
    const auto raised = surfaceHeightFixture(moving, height);
    const auto lowered = surfaceHeightFixture(moving, -height);
    for (const auto* planet : {&raised, &lowered, &raised}) {
        // Keep all cache keys except inventory unchanged, including the visual revision.
        auto projection = buildPlanetSessionMap(*planet, 10, 1, 1);
        if (!projection) {
            return false;
        }
        map = std::move(*projection);
        const auto& layer = map.surfaceHeight;
        if (!matchesPlanetGeometry(*planet, map) || layer.minimum != -height || layer.maximum != height ||
            layer.values != map.inventory->surfaceDisplacementsMeters ||
            (layer.colors[0].r > layer.colors[0].b) != (planet == &raised) || !checkPixel(SurfaceHeight)) {
            return false;
        }
    }

    const auto readings = [&](std::size_t cell, bool occupied) {
        const auto material = readMapMaterial(map, cell);
        if (!occupied) {
            return material.state == world::MaterialState::Empty && !material.silicate &&
                   material.densityKilogramsPerCubicMeter == 0. && std::isnan(map.radialVelocity.values[cell]) &&
                   std::isnan(map.mixingHeat.values[cell]) &&
                   map.radialVelocity.colors[cell] == undefinedSilicateColor &&
                   map.mixingHeat.colors[cell] == undefinedSilicateColor;
        }
        // Each cell has the same physical owner across all three cuts. The fixture
        // recovers local up within the projection roundoff used by the mantle tests.
        return material.state == world::MaterialState::Single && material.silicate &&
               material.densityKilogramsPerCubicMeter > 0. && map.mantleLayerIndices[cell] == 3 &&
               std::abs(map.radialVelocity.values[cell] - (cell + 1) * 12.e-9) <= 2.e-23 &&
               map.mixingHeat.values[cell] == -3. * (cell + 1);
    };
    for (const double depth : {-750., 0., 750., height, height + .125}) {
        if (!setVolumeDepth(map, depth) || !matchesPlanetGeometry(raised, map) || !hasMantleLayers(map) ||
            !readings(0, true) || !readings(1, depth > height) || map.surfaceHeight.values[0] != height ||
            !checkPixel(Material) || !checkPixel(MantleFlow) || !checkPixel(MixingHeat)) {
            std::fprintf(stderr, "Expected rock at +1200 m and outer owner at -1200 m for depth %.6g m\n", depth);
            return false;
        }
    }
    if (!setVolumeDepth(map, -height) || !matchesPlanetGeometry(raised, map) || hasMantleLayers(map) ||
        readMapMaterial(map, 0).state != world::MaterialState::Empty ||
        availableDepthLayer(map, MantleFlow) != Material || !checkPixel(SurfaceHeight)) {
        return false;
    }
    auto invalid = std::make_shared<world::MaterialInventory>(*map.inventory);
    invalid->surfaceDisplacementsMeters.back() = std::numeric_limits<double>::quiet_NaN();
    const auto rejected = [&] {
        return !buildPlanetSurfaceMap(map.grid, 1, 1, 1, {}, invalid).grid;
    };
    if (!rejected()) {
        return false;
    }
    invalid->surfaceDisplacementsMeters.pop_back();
    if (!rejected()) {
        return false;
    }
    std::swap(map.surfaceHeight.values.front(), map.surfaceHeight.values.back());
    if (matchesPlanetGeometry(raised, map)) {
        return false;
    }
    std::swap(map.surfaceHeight.values.front(), map.surfaceHeight.values.back());
    map.surfaceHeight.colors.pop_back();
    const bool passed =
        !selectPlanetSurfaceMapLayer(map, SurfaceHeight) && !matchesPlanetGeometry(raised, map) && reset();
    std::printf("[surface-height] ±1200 m, mixed cuts above and below reference, edges, globe, flat, reset %s\n",
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
