#pragma once
#include "gravity-spheres/IronChecks.hpp"
#include "gravity-spheres/RadialChecks.hpp"

namespace derivean::simulation::test::gravitySpheres {
inline std::array<double, 2> checkPairRefinement(int& failures, const std::string& inputs, Surface surface,
                                                 double density) {
    const auto coarse = pairReference(surface, density, 1);
    const auto fine = pairReference(surface, density, 2);
    const auto compare = [&](const char* body, world::Vector3Double first, world::Vector3Double second) {
        const double difference = computeVectorLength(subtractVectors(first, second)) / computeVectorLength(second);
        requireSimulationNear(failures, (inputs + body).c_str(), difference, 0, 1e-10, "relative force difference");
        std::printf("%s%s force (%.16g, %.16g, %.16g) vs (%.16g, %.16g, %.16g) N, relative change %.6g\n",
                    inputs.c_str(), body, first.coordinateX, first.coordinateY, first.coordinateZ, second.coordinateX,
                    second.coordinateY, second.coordinateZ, difference);
    };
    compare(" negative", coarse.forceOnNegativeNewtons, fine.forceOnNegativeNewtons);
    compare(" positive", coarse.forceOnPositiveNewtons, fine.forceOnPositiveNewtons);
    requireSimulationNear(failures, inputs.c_str(), coarse.mutualEnergyJoules, fine.mutualEnergyJoules,
                          1e-10 * std::abs(fine.mutualEnergyJoules), "J");
    std::printf("%s mutual energy %.16g vs %.16g J, relative change %.6g\n", inputs.c_str(), coarse.mutualEnergyJoules,
                fine.mutualEnergyJoules,
                std::abs((coarse.mutualEnergyJoules - fine.mutualEnergyJoules) / fine.mutualEnergyJoules));
    return {coarse.mutualEnergyJoules, fine.mutualEnergyJoules};
}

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
                const auto error = directionErrorRadians(vector, expected);
                const auto angle = error ? std::format("{:.8g} rad", *error) : "undefined";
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
        std::array<double, 2> energyAlongX{};
        for (auto configuration : {Configuration::alongX, Configuration::alongY, Configuration::movePositiveOnly}) {
            const auto points = ironSpheres(configuration, level);
            const auto view = checked(world::makeMatterView(points, 1, sphereLayout()), "iron");
            const auto field = checked(gravity::assembleGravityField(view->fields), "iron field");
            const auto sample = checked(gravityAt(field, probeMeters), "iron probe");
            const auto surface = boundary(view->fields->extents, Shape::solid);
            const auto density = ironDensity();
            checkShape(failures, "iron study", surface, density, probeMeters, sample);
            if (level == 0) {
                const auto name = configuration == Configuration::alongX   ? "X"
                                  : configuration == Configuration::alongY ? "Y"
                                                                           : "-X +Y";
                const auto energies =
                    checkPairRefinement(failures, std::format("iron {} 1 vs 2 panels", name), surface, density);
                if (configuration == Configuration::alongX) {
                    energyAlongX = energies;
                } else if (configuration == Configuration::movePositiveOnly) {
                    const double coarse = energies[0] - energyAlongX[0];
                    const double fine = energies[1] - energyAlongX[1];
                    requireSimulationNear(failures, "iron displacement energy, 1 vs 2 panels", coarse, fine,
                                          1e-10 * std::abs(fine), "J");
                    std::printf("iron displacement energy 1 vs 2 panels %.16g vs %.16g J\n", coarse, fine);
                }
            }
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
