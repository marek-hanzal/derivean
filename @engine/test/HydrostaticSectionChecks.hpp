#pragma once

#include "hydrostatic-section/fn/ReadHydrostaticSection.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cstdio>

namespace derivean::engine::test {

inline bool verifyHydrostaticSection() {
    using namespace simulation::planet;
    const auto grid = world::buildWorldGrid(10, referenceRadiiMeters, planetReferenceRadiusMeters);
    const auto inventory = makeInitialInventory(grid, std::nullopt);
    const auto profile = inventory ? deriveHydrostaticProfile(*inventory) : std::nullopt;
    if (!profile || readHydrostaticSection(*grid, {}, 0.) ||
        readHydrostaticSection(*grid, *profile, planetReferenceRadiusMeters + 1.) ||
        readHydrostaticSection(*grid, *profile, planetReferenceRadiusMeters - grid->outerRadiusMeters - 1.)) {
        return false;
    }

    // Display samples must keep the original doubles, including the outer side of a discontinuity.
    constexpr double boundaryDepthMeters = planetReferenceRadiusMeters - metalBoundaryRadiusMeters;
    for (double depthMeters : {planetReferenceRadiusMeters - grid->outerRadiusMeters, -1., 0., 0.001, 750.,
                               boundaryDepthMeters, boundaryDepthMeters + .125, planetReferenceRadiusMeters}) {
        const auto section = readHydrostaticSection(*grid, *profile, depthMeters);
        const auto expected = sampleHydrostaticProfile(*profile, planetReferenceRadiusMeters - depthMeters);
        if (!section || !expected) {
            std::fprintf(stderr, "Missing hydrostatic reading at depth %.17g m\n", depthMeters);
            return false;
        }
        const auto& selected = section->selected;
        if (selected.gravityMetersPerSecondSquared != expected->gravityMetersPerSecondSquared ||
            selected.pressurePascals != expected->pressurePascals ||
            selected.referenceDensityKilogramsPerCubicMeter != expected->referenceDensityKilogramsPerCubicMeter ||
            selected.enclosedMassKilograms != expected->enclosedMassKilograms) {
            std::fprintf(stderr,
                         "Depth %.17g m, got %.17g m/s², %.17g Pa, %.17g kg/m³, %.17g kg. "
                         "Expected exactly %.17g m/s², %.17g Pa, %.17g kg/m³, %.17g kg\n",
                         depthMeters, selected.gravityMetersPerSecondSquared, selected.pressurePascals,
                         selected.referenceDensityKilogramsPerCubicMeter, selected.enclosedMassKilograms,
                         expected->gravityMetersPerSecondSquared, expected->pressurePascals,
                         expected->referenceDensityKilogramsPerCubicMeter, expected->enclosedMassKilograms);
            return false;
        }
        if (section->center.gravityMetersPerSecondSquared != 0. || section->surface.pressurePascals != 0. ||
            section->surface.referenceDensityKilogramsPerCubicMeter != 0. ||
            !(section->surface.gravityMetersPerSecondSquared > 0.) ||
            !(section->boundary.pressurePascals > 0. &&
              section->boundary.pressurePascals < section->center.pressurePascals) ||
            !(section->boundary.referenceDensityKilogramsPerCubicMeter <
              section->center.referenceDensityKilogramsPerCubicMeter)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::test
