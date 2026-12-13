#pragma once

#include "SupportMapFixture.hpp"
#include "SurfaceHeightFixture.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

template <typename CheckPixel>
bool verifySupportLayers(render::world::PlanetSurfaceMap& map, const simulation::planet::PlanetState& initial,
                         const CheckPixel& checkPixel) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    using namespace simulation::planet;
    if (!usesVolumeDepth(ShearStrength) || usesVolumeDepth(ShellThickness)) {
        return false;
    }
    const auto load = [&](const PlanetState& planet, double depth) {
        auto prepared = buildPlanetSessionMap(planet, 31, 1, 1, depth);
        if (!prepared) {
            return false;
        }
        map = std::move(*prepared);
        return isEmptyPlanetSurfaceMapLayer(map.shearStrength) && isEmptyPlanetSurfaceMapLayer(map.shellThickness) &&
               prepareSupportLayer(map, ShearStrength) && prepareSupportLayer(map, ShellThickness) &&
               matchesPlanetGeometry(planet, map);
    };
    if (!load(initial, 750.) || map.shearStrength.maximum != 0. || map.shellThickness.maximum != 0. ||
        !checkPixel(ShearStrength) || !checkPixel(ShellThickness)) {
        std::fprintf(stderr, "Expected molten material to show 0 Pa and 0 m at 750 m. Got %.9g Pa and %.9g m\n",
                     map.shearStrength.maximum, map.shellThickness.maximum);
        return false;
    }
    const auto zero = map.shearStrength.colors.front();
    const auto cooled = cooledSupportFixture(initial);
    if (!load(cooled, 750.)) {
        std::fprintf(stderr, "Could not load cooled support map at 750 m\n");
        return false;
    }
    const auto& grid = *map.grid;
    for (auto mode : {ShellThickness, ShearStrength}) {
        const auto* layer = selectPlanetSurfaceMapLayer(map, mode);
        if (!layer || !(layer->minimum > 0.) || !(layer->maximum > layer->minimum) ||
            layer->maximum - layer->minimum > .001 * layer->maximum || layer->colors.front() == layer->colors.back() ||
            !checkPixel(mode)) {
            std::fprintf(stderr, "Missing spatial contrast on cooled panels at 750 m for mode %u\n",
                         static_cast<unsigned>(mode));
            return false;
        }
    }
    // Use independent point reads, including the opposite panel. Same production laws and inputs require equality.
    const auto pressure = sampleHydrostaticProfile(*map.hydrostaticProfile, grid.planetRadiusMeters - 750.);
    for (std::uint32_t cell : {0U, grid.totalCellCount - 1U}) {
        const auto sample = world::sampleVolume(grid, {}, grid.cellDirections.at(cell), 750.);
        const auto thermal =
            sampleSilicate(world::materialAt(*map.inventory, sample.value().address), pressure.value().pressurePascals);
        const auto response = silicateStrength(thermal.value(), pressure->pressurePascals);
        const auto column = shellThicknessMeters(*map.inventory, *map.hydrostaticProfile, cell);
        if (column != map.shellThickness.values.at(cell) ||
            response.value().retainedShearStrengthPascals != map.shearStrength.values.at(cell)) {
            std::fprintf(stderr, "Cell %u at 750 m. Got %.17g Pa / %.17g m, expected %.17g Pa / %.17g m\n", cell,
                         map.shearStrength.values.at(cell), map.shellThickness.values.at(cell),
                         response->retainedShearStrengthPascals, column.value_or(-1.));
            return false;
        }
    }
    const auto columns = map.shellThickness.values;
    const auto colors = map.shellThickness.colors;
    for (double depth : {0., grid.planetRadiusMeters}) {
        if (!setVolumeDepth(map, depth) || !prepareSupportLayer(map, ShearStrength) ||
            !std::isnan(map.shearStrength.values.front()) ||
            map.shearStrength.colors.front() != undefinedSilicateColor || zero == undefinedSilicateColor ||
            map.shellThickness.values != columns || map.shellThickness.colors != colors || !checkPixel(ShearStrength) ||
            !checkPixel(ShellThickness)) {
            std::fprintf(stderr, "Expected no local value and unchanged shell at %.17g m\n", depth);
            return false;
        }
    }
    // The displaced interface cuts through rock and vacuum at the same pressure. Only the local layer has gaps.
    // A lower top also has higher pressure. Compare each column directly instead of assuming height orders support.
    const auto mixed = surfaceHeightFixture(cooled, 2.);
    if (!load(mixed, 0.) || !(map.shearStrength.values.at(0) > 0.) || !std::isnan(map.shearStrength.values.at(1)) ||
        !map.shearStrength.hasUndefinedValues || map.shellThickness.hasUndefinedValues ||
        map.shellThickness.values.at(0) == map.shellThickness.values.at(1) ||
        map.shellThickness.values.at(0) != shellThicknessMeters(*map.inventory, *map.hydrostaticProfile, 0) ||
        map.shellThickness.values.at(1) != shellThicknessMeters(*map.inventory, *map.hydrostaticProfile, 1) ||
        !checkPixel(ShearStrength) || !checkPixel(ShellThickness)) {
        std::fprintf(stderr, "Mixed cut expected rock and vacuum. Got %.17g and %.17g Pa, %.17g and %.17g m\n",
                     map.shearStrength.values.at(0), map.shearStrength.values.at(1), map.shellThickness.values.at(0),
                     map.shellThickness.values.at(1));
        return false;
    }
    map.shellThickness.colors.pop_back();
    const bool rejected = !selectPlanetSurfaceMapLayer(map, ShellThickness) && !matchesPlanetGeometry(mixed, map);
    std::printf("[support-layers] globe and flat, displacements, vacuum, molten zero, %.9g to %.9g m %s\n",
                map.shellThickness.minimum, map.shellThickness.maximum, rejected ? "PASS" : "FAIL");
    return rejected;
}

} // namespace derivean::application::test
