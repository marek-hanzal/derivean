#pragma once

#include "MantleMapFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test {

inline bool verifyMantleRange(const simulation::planet::PlanetState& planet) {
    using namespace render::world;
    using namespace simulation::planet;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto count = planet.grid->totalCellCount;
    const auto build = [&](const MantleFlow& source) {
        return buildPlanetSurfaceMap(planet.grid, 4, 1, 1, {}, planet.materials->inventory,
                                     planet.materials->hydrostaticProfile, 1'400'000.,
                                     std::make_shared<const MantleFlow>(source));
    };
    auto flow = *planet.materials->mantleFlow;
    auto motions = std::make_shared<std::vector<MantleMotion>>(*flow.motions);
    flow.motions = motions;
    constexpr auto large = world::QuantityCount{1} << 100;
    constexpr std::array speeds{0., 1.e-28, -1.e-28, 1.e-4, -1.e-4};
    constexpr std::array<world::QuantityCount, 5> gains{0, 1, -1, large, -large};
    for (std::size_t cell = 0; cell < gains.size(); ++cell) {
        (*motions)[count + cell].velocityMetersPerSecond =
            world::scaleVector(planet.grid->cellDirections[cell], speeds[cell]);
        flow.outwardHeatCounts[cell] = large;
        flow.outwardHeatCounts[count + cell] = large - gains[cell];
    }
    const auto map = build(flow);
    if (!hasMantleLayers(map) || map.mixingHeat.values[1] != 0x1p-32 || map.mixingHeat.values[2] != -0x1p-32) {
        std::fprintf(stderr, "Expected net gains of +1 and -1 counts (2^-32 J) after cancellation\n");
        return false;
    }
    for (auto mode : {Mode::MantleFlow, Mode::MixingHeat}) {
        const auto& colors = selectPlanetSurfaceMapLayer(map, mode)->colors;
        if (colors[0] != glm::vec4(surfaceMapColor(.5, mode), 1.f) || colors[1].r - colors[1].b < .25f ||
            colors[2].b - colors[2].r < .25f || colors[1] == colors[3] || colors[2] == colors[4]) {
            std::fprintf(stderr, "Signed mantle layer %u lost contrast at small or large values\n",
                         static_cast<unsigned>(mode));
            return false;
        }
    }

    auto damaged = flow;
    damaged.outwardHeatCounts[0] = std::numeric_limits<world::QuantityCount>::max();
    damaged.outwardHeatCounts[count] = -1;
    if (build(damaged).grid) {
        return false;
    }
    damaged = flow;
    damaged.outwardHeatCounts.pop_back();
    if (build(damaged).grid) {
        return false;
    }
    damaged = flow;
    damaged.responses.reset();
    if (build(damaged).grid) {
        return false;
    }
    damaged = flow;
    damaged.durationSeconds = 0.;
    if (build(damaged).grid) {
        return false;
    }
    auto invalid = std::make_shared<std::vector<MantleMotion>>(*motions);
    (*invalid)[count].velocityMetersPerSecond.coordinateX = std::numeric_limits<double>::quiet_NaN();
    flow.motions = std::move(invalid);
    return !build(flow).grid;
}

template <typename CheckPixel>
bool verifyMantleLayers(render::world::PlanetSurfaceMap& map, const simulation::planet::PlanetState& initial,
                        const CheckPixel& checkPixel) {
    using namespace render::world;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto unavailable = [&] {
        return !selectPlanetSurfaceMapLayer(map, Mode::MantleFlow) &&
               !selectPlanetSurfaceMapLayer(map, Mode::MixingHeat) &&
               isEmptyPlanetSurfaceMapLayer(map.radialVelocity) && isEmptyPlanetSurfaceMapLayer(map.mixingHeat);
    };
    if (!setVolumeDepth(map, 750.) || !unavailable()) {
        return false;
    }
    const auto planet = mantleMapFixture(initial, 1);
    auto stale = planet;
    stale.clock.localSeconds += .125;
    if (buildPlanetSessionMap(stale, 8, 1, 3, 750.) || !verifyMantleRange(planet)) {
        return false;
    }
    auto ascending = buildPlanetSessionMap(planet, 8, 1, 3, 750.);
    const auto reversed = mantleMapFixture(initial, -1);
    auto descending = buildPlanetSessionMap(reversed, 8, 1, 3, 750.);
    auto stationary = buildPlanetSessionMap(mantleMapFixture(initial, 0), 8, 1, 3, 750.);
    if (!ascending || !descending || !stationary || !matchesPlanetGeometry(planet, *ascending) ||
        matchesPlanetGeometry(reversed, *ascending) || matchesPlanetGeometry(planet, map)) {
        return false;
    }
    map = std::move(*ascending);
    for (auto mode : {Mode::MantleFlow, Mode::MixingHeat}) {
        // Only the interval identity changes. Reusing the previous GPU upload would invert the sign.
        if (!checkPixel(mode)) {
            return false;
        }
        std::swap(map, *descending);
        if (!checkPixel(mode)) {
            return false;
        }
        std::swap(map, *descending);
        std::swap(map, *stationary);
        const auto* layer = selectPlanetSurfaceMapLayer(map, mode);
        if (!layer || layer->minimum != 0. || layer->maximum != 0. ||
            layer->colors.front() != glm::vec4(surfaceMapColor(.5, mode), 1.f) || !checkPixel(mode)) {
            return false;
        }
        std::swap(map, *stationary);
        if (!checkPixel(mode)) {
            return false;
        }
    }

    const auto checkDepth = [&](double depth, double expectedRadial, double expectedHeat) {
        if (!setVolumeDepth(map, depth) || !matchesPlanetGeometry(planet, map) || !hasMantleLayers(map)) {
            return false;
        }
        const auto radial = map.radialVelocity.values.front();
        const auto heat = map.mixingHeat.values.front();
        // Roundoff from constructing the geographic basis and projecting the velocity back onto it.
        if (std::abs(radial - expectedRadial) > 2.e-23 || heat != expectedHeat ||
            map.mixingHeat.durationSeconds != .25) {
            std::fprintf(stderr, "At %.9g m, radial %.17g expected %.17g +/- 2e-23 m/s, heat %g expected %g J\n", depth,
                         radial, expectedRadial, heat, expectedHeat);
            return false;
        }
        return checkPixel(Mode::MantleFlow) && checkPixel(Mode::MixingHeat);
    };
    const auto& grid = *map.grid;
    const double coreDepth = grid.planetRadiusMeters - grid.sphericalRadiiMeters.front();
    if (!checkDepth(750., 12.e-9, -3.) || !checkDepth(grid.planetRadiusMeters / 64., 12.e-9, -3.) ||
        !checkDepth(110'000., 9.e-9, 5.) || !checkDepth(1'400'000., -6.e-9, 5.) || !checkDepth(coreDepth, 3.e-9, -7.)) {
        return false;
    }
    if (setVolumeDepth(map, grid.planetRadiusMeters + 1.) || map.volumeDepthMeters != coreDepth ||
        !hasMantleLayers(map) || !setVolumeDepth(map, coreDepth + .125) || !unavailable() ||
        !matchesPlanetGeometry(planet, map) || !setVolumeDepth(map, 0.) || !unavailable()) {
        return false;
    }
    if (!setVolumeDepth(map, 750.)) {
        return false;
    }
    map.mixingHeat.colors.pop_back();
    const bool rejected = !selectPlanetSurfaceMapLayer(map, Mode::MixingHeat) &&
                          !selectPlanetSurfaceMapLayer(map, Mode::MantleFlow) && !matchesPlanetGeometry(planet, map);
    std::printf("[mantle-map] 0.25 s: +12, +9, -6, +3 nm/s and -3, +5, +5, -7 J from surface to core. "
                "Globe, seam, flat, zero, opposite signs and interval identity %s\n",
                rejected ? "PASS" : "FAIL");
    return rejected;
}

} // namespace derivean::application::test
