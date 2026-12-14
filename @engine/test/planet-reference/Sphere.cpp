#include "Study.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
double enclosedMass(const spherical::Profile& profile, double radiusMeters) {
    const auto outer = std::ranges::upper_bound(profile, radiusMeters, {}, &spherical::Section::radiusMeters);
    if (outer == profile.end()) {
        return profile.back().massKilograms;
    }
    const auto& inner = *std::prev(outer);
    const auto volumeFraction = [](double radius, double lower, double upper) {
        return (radius - lower) / (upper - lower) * (radius * radius + radius * lower + lower * lower) /
               (upper * upper + upper * lower + lower * lower);
    };
    return std::lerp(inner.massKilograms, outer->massKilograms,
                     volumeFraction(radiusMeters, inner.radiusMeters, outer->radiusMeters));
}

// Newton, Principia I.XII, props. LXX, LXXIV. Exterior mass contributes zero at an interior radius.
Vector3Double radialField(Vector3Double positionMeters, double radiusMeters, double massKilograms) {
    return radiusMeters == 0 ? Vector3Double{}
                             : scaleVector(positionMeters, -spherical::gravitation * massKilograms /
                                                               (radiusMeters * radiusMeters * radiusMeters));
}

double matchedRadius(const spherical::Profile& sphere, double enclosedKilograms) {
    const auto outer = std::ranges::upper_bound(sphere, enclosedKilograms, {}, &spherical::Section::massKilograms);
    if (outer == sphere.end()) {
        return sphere.back().radiusMeters;
    }
    const auto& inner = *std::prev(outer);
    const double fraction = (enclosedKilograms - inner.massKilograms) / (outer->massKilograms - inner.massKilograms);
    return std::cbrt(std::lerp(std::pow(inner.radiusMeters, 3), std::pow(outer->radiusMeters, 3), fraction));
}
} // namespace

spherical::Profile convergedSphere() {
    const auto path = spherical::pressurePath(parameters);
    const auto solve = [&](unsigned resolution) {
        return spherical::matchMass(path, parameters.massKilograms, 170.e9, resolution);
    };
    const auto coarse = solve(256);
    const auto medium = solve(512);
    auto fine = solve(1024);
    const auto verify = [](std::string_view quantity, double first, double middle, double last, double limit) {
        const double drift = std::abs(last - middle);
        compare(drift, 0, quantity, std::min(limit, std::abs(middle - first) / 4));
        std::println("sphere-reference {} drift256to512={:.12g} drift512to1024={:.12g}", quantity, middle - first,
                     last - middle);
    };
    const auto& surface = fine.back();
    compare(surface.massKilograms, parameters.massKilograms, "reference mass kg", parameters.massKilograms * 1.e-11);
    verify("central-Pa", coarse.front().pressurePascals, medium.front().pressurePascals, fine.front().pressurePascals,
           3.e4);
    verify("radius-m", coarse.back().radiusMeters, medium.back().radiusMeters, surface.radiusMeters, 1.);
    verify("internal-J", coarse.back().internalEnergyJoules, medium.back().internalEnergyJoules,
           surface.internalEnergyJoules, 1.e-6 * std::abs(surface.internalEnergyJoules));
    verify("potential-J", coarse.back().gravitationalEnergyJoules, medium.back().gravitationalEnergyJoules,
           surface.gravitationalEnergyJoules, 1.e-6 * std::abs(surface.gravitationalEnergyJoules));
    double maximumFieldDrift = 0;
    for (unsigned index = 1; index <= 512; ++index) {
        const double radius = surface.radiusMeters * index / 512;
        maximumFieldDrift =
            std::max(maximumFieldDrift, spherical::gravitation *
                                            std::abs(enclosedMass(medium, radius) - enclosedMass(fine, radius)) /
                                            (radius * radius));
    }
    // One tenth of 0.001 m/s², the reporting resolution used for field-error comparisons.
    compare(maximumFieldDrift, 0, "512 to 1024 reference field drift m/s²", 1.e-4);
    std::println("sphere-reference field-drift-m/s^2={:.12g} radius-m={:.17g} central-Pa={:.17g} mass-kg={:.17g} "
                 "internal-J={:.17g} potential-J={:.17g}",
                 maximumFieldDrift, surface.radiusMeters, fine.front().pressurePascals, surface.massKilograms,
                 surface.internalEnergyJoules, surface.gravitationalEnergyJoules);
    return fine;
}

void describeGeometry(const simulation::hydrostatic::RadialSolution& radial, std::span<const OccupiedShell> shells,
                      const spherical::Profile& sphere) {
    std::println("radial S07 iterations={} radius-m={:.17g} central-Pa={:.17g} internal-J={:.17g} "
                 "potential-J={:.17g} radius-error-m={:.12g} central-error-Pa={:.12g}",
                 radial.diagnostics.iterations, radial.radiusMeters, radial.centralPressurePascals,
                 radial.internalEnergyJoules, radial.gravitationalEnergyJoules,
                 radial.radiusMeters - sphere.back().radiusMeters,
                 radial.centralPressurePascals - sphere.front().pressurePascals);
    for (std::size_t layer = 0; layer < shells.size(); ++layer) {
        const auto& shell = shells[layer];
        const auto& solution = radial.shells.at(layer);
        const double minimum = computeVectorLength(shell.closestSurfaceMeters);
        const double maximum = computeVectorLength(shell.farthestSurfaceMeters);
        const double continuousRadius = matchedRadius(sphere, shell.enclosedMassKilograms);
        std::println("shell {} q-outer={:.12g} state-Pa={:.12g} state-K={:.12g} equivalent-m={:.12g} "
                     "profile-offset-m={:.12g} shape-offset-m=[{:.12g},{:.12g}] continuum-offset-m=[{:.12g},{:.12g}]",
                     layer, solution.outerMassFraction, solution.pressurePascals, solution.temperatureKelvin,
                     shell.outerRadiusMeters, shell.outerRadiusMeters - continuousRadius,
                     minimum - shell.outerRadiusMeters, maximum - shell.outerRadiusMeters, minimum - continuousRadius,
                     maximum - continuousRadius);
    }
}

std::vector<Vector3Double> probePositions(std::span<const OccupiedShell> shells, const spherical::Profile& sphere) {
    std::vector<Vector3Double> positions{{}, {-2496000, 1872000, 2340000}, {4400000, -1800000, 1200000}};
    for (const auto& shell : shells) {
        positions.push_back(shell.closestSurfaceMeters);
        positions.push_back(shell.farthestSurfaceMeters);
    }
    positions.push_back({sphere.back().radiusMeters * 1.1, 0, 0});
    return positions;
}

std::vector<Vector3Double> measureField(const GravityMechanics& mechanics, std::span<const OccupiedShell> shells,
                                        const spherical::Profile& sphere) {
    spherical::Profile equivalent{{}};
    for (const auto& shell : shells) {
        equivalent.push_back({.radiusMeters = shell.outerRadiusMeters, .massKilograms = shell.enclosedMassKilograms});
    }

    const auto positions = probePositions(shells, sphere);
    std::vector<Vector3Double> readings;
    for (const auto position : positions) {
        const double radius = computeVectorLength(position);
        const auto actual = checked(simulation::gravity::gravityAt(mechanics.field, position));
        const auto shellField = radialField(position, radius, enclosedMass(equivalent, radius));
        const auto referenceField = radialField(position, radius, enclosedMass(sphere, radius));
        const auto shape = subtractVectors(actual.accelerationMetersPerSecondSquared, shellField);
        const auto profile = subtractVectors(shellField, referenceField);
        std::println("field position-m=({:.12g},{:.12g},{:.12g}) g-m/s^2=({:.12g},{:.12g},{:.12g}) "
                     "shell-g={:.12g} continuum-g={:.12g} facets-and-density-error={:.12g} profile-error={:.12g} "
                     "total-error={:.12g}",
                     position.coordinateX, position.coordinateY, position.coordinateZ,
                     actual.accelerationMetersPerSecondSquared.coordinateX,
                     actual.accelerationMetersPerSecondSquared.coordinateY,
                     actual.accelerationMetersPerSecondSquared.coordinateZ, computeVectorLength(shellField),
                     computeVectorLength(referenceField), computeVectorLength(shape), computeVectorLength(profile),
                     computeVectorLength(addVectors(shape, profile)));
        readings.push_back(actual.accelerationMetersPerSecondSquared);
    }
    return readings;
}
} // namespace derivean::engine::test::planetReference
