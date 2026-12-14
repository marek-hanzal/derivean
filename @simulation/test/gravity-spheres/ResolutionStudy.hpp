#pragma once
#include "gravity-spheres/IronChecks.hpp"
#include "gravity-spheres/RadialChecks.hpp"

namespace derivean::simulation::test::gravitySpheres {
inline int measureResolution() try {
    int failures = 0;
    for (unsigned level = 0; level <= 4; ++level) {
        for (auto shape : {Shape::solid, Shape::shell}) {
            const auto points = radialInventory(shape, level);
            checkInventory(failures, "study", points, shape == Shape::solid ? massKilograms : massKilograms * 7 / 8,
                           densityKilogramsPerCubicMeter, {});
            const auto view = checked(world::makeMatterView(points, 1, sphereLayout()), "inventory");
            const auto field = checked(simulation::gravity::assembleGravityField(view->fields), "field");
            const auto surface = boundary(view->fields->extents, shape);
            const auto probes =
                shape == Shape::solid ? std::span<const Probe>(solidProbes) : std::span<const Probe>(shellProbes);
            for (auto probe : probes) {
                const auto position = scaleVector(direction, probe.fraction * sphereRadiusMeters());
                const auto sample = checked(gravityAt(field, position), "probe");
                checkShape(failures, "study", surface, densityKilogramsPerCubicMeter, position, sample);
                const auto ideal = idealSample(probe.fraction, shape);
                const auto vector = sample.accelerationMetersPerSecondSquared;
                const auto expected = ideal.accelerationMetersPerSecondSquared;
                const auto angle =
                    computeVectorLength(expected) == 0
                        ? "undefined"
                        : std::format("{:.8g} rad",
                                      std::atan2(computeVectorLength(computeCrossProduct(vector, expected)),
                                                 computeDotProduct(vector, expected)));
                std::printf("%zu points r/R=%.3f %.12g J/kg %.12g m/s^2 vector error %.12g m/s^2 angle %s\n",
                            points.size(), probe.fraction, sample.potentialJoulesPerKilogram,
                            computeVectorLength(vector), computeVectorLength(subtractVectors(vector, expected)),
                            angle.c_str());
            }
            if (shape == Shape::solid && level <= 2) {
                const auto mechanics = checked(gravityMechanics(field), "mechanics");
                const auto parent = Surface(surface).first(surface.size() / 20);
                for (unsigned panels = 1; panels <= (level == 2 ? 2 : 8); panels *= 2) {
                    const auto reference = integrateBoundary(parent, surface, densityKilogramsPerCubicMeter, panels);
                    std::printf("%zu points %u panels %.12g %.12g J\n", points.size(), panels,
                                mechanics.potentialEnergyJoules, 4 * reference.dilationJoules);
                }
            }
        }
        for (auto configuration : {Configuration::alongX, Configuration::alongY, Configuration::movePositiveOnly}) {
            const auto points = ironSpheres(configuration, level);
            const auto view = checked(world::makeMatterView(points, 1, sphereLayout()), "iron");
            const auto field = checked(gravity::assembleGravityField(view->fields), "iron field");
            const auto sample = checked(gravityAt(field, probeMeters), "iron probe");
            checkShape(failures, "iron study", boundary(view->fields->extents, Shape::solid), ironDensity(),
                       probeMeters, sample);
            const auto vector = sample.accelerationMetersPerSecondSquared;
            std::printf("iron %zu points %.12g J/kg (%.12g, %.12g, %.12g) m/s^2\n", points.size(),
                        sample.potentialJoulesPerKilogram, vector.coordinateX, vector.coordinateY, vector.coordinateZ);
        }
    }
    std::printf("%zu checks, %d failures\n", currentTest.checks, failures);
    return failures == 0 ? 0 : 1;
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 2;
}
} // namespace derivean::simulation::test::gravitySpheres
