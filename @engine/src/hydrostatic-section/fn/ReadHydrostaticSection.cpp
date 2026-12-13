#include "hydrostatic-section/fn/ReadHydrostaticSection.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine {

std::optional<HydrostaticSection> readHydrostaticSection(const world::WorldGrid& grid,
                                                         const simulation::planet::HydrostaticProfile& profile,
                                                         double depthMeters) {
    if (grid.sphericalRadiiMeters.empty() ||
        !std::ranges::equal(profile.shells, grid.sphericalRadiiMeters, std::ranges::equal_to{},
                            &simulation::planet::HydrostaticShell::outerRadiusMeters)) {
        return {};
    }
    const auto sample = [&](double radiusMeters) -> std::optional<simulation::planet::HydrostaticSample> {
        const auto reading = simulation::planet::sampleHydrostaticProfile(profile, radiusMeters);
        if (!reading || !std::isfinite(reading->gravityMetersPerSecondSquared) ||
            !std::isfinite(reading->pressurePascals) ||
            !std::isfinite(reading->referenceDensityKilogramsPerCubicMeter) ||
            !std::isfinite(reading->enclosedMassKilograms)) {
            return {};
        }
        return reading;
    };
    // The first sphere is the metal/silicate interface in the reference inventory.
    const double boundaryRadiusMeters = grid.sphericalRadiiMeters.front();
    const auto surface = sample(grid.planetRadiusMeters);
    const auto boundary = sample(boundaryRadiusMeters);
    const auto center = sample(0.);
    const double radiusMeters = grid.planetRadiusMeters - depthMeters;
    const auto selected = radiusMeters == grid.planetRadiusMeters ? surface
                          : radiusMeters == boundaryRadiusMeters  ? boundary
                          : radiusMeters == 0.                    ? center
                                                                  : sample(radiusMeters);
    if (!selected || !surface || !boundary || !center) {
        return {};
    }
    return HydrostaticSection{*selected, *surface, *boundary, *center};
}

} // namespace derivean::engine
