#include "RadialCheck.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "initial-planet/schema/Parameters.hpp"

namespace derivean::engine::test::motionReference {
namespace {
namespace spherical = simulation::test::initialReference;
constexpr simulation::initialPlanet::Parameters parameters{};

double maximumDrift(const Profile& profile, const Profile& reference) {
    double largest = 0;
    for (unsigned index = 1; index <= 512; ++index) {
        const Vector3Double position{reference.back().radiusMeters * index / 512, 0, 0};
        const auto difference =
            subtractVectors(radialAcceleration(profile, position), radialAcceleration(reference, position));
        largest = std::max(largest, computeVectorLength(difference));
    }
    return largest;
}
} // namespace

// Newton I.XII, LXX and LXXIV, and Seager et al. (1). Interpolate cumulative mass by occupied volume.
Vector3Double radialAcceleration(const Profile& profile, Vector3Double position) {
    const double radius = computeVectorLength(position);
    if (radius == 0) {
        return {};
    }
    const auto outer = std::ranges::upper_bound(profile, radius, {}, &spherical::Section::radiusMeters);
    double enclosed = profile.back().massKilograms;
    if (outer != profile.end()) {
        const auto& inner = *std::prev(outer);
        const auto volume = [&inner](double distance) {
            const double lower = inner.radiusMeters;
            return (distance - lower) * (distance * distance + distance * lower + lower * lower);
        };
        enclosed = std::lerp(inner.massKilograms, outer->massKilograms, volume(radius) / volume(outer->radiusMeters));
    }
    return scaleVector(position, -spherical::gravitation * enclosed / (radius * radius * radius));
}

Profile equalVolumeProfile(const RadialSolution& solution) {
    Profile profile{{}};
    for (const auto& shell : solution.shells) {
        profile.push_back({.pressurePascals = shell.outerPressurePascals,
                           .radiusMeters = shell.outerRadiusMeters,
                           .massKilograms = shell.outerMassFraction * solution.massKilograms});
    }
    return profile;
}

Profile checkRadialConvergence() {
    const auto path = spherical::pressurePath(parameters);
    const auto solve = [&](unsigned divisions) {
        return spherical::matchMass(path, parameters.massKilograms, 170.e9, divisions);
    };
    const auto medium = solve(512);
    auto reference = solve(1024);
    const double drift = maximumDrift(medium, reference);
    compare(drift, 0, "S07 reference field drift m/s²", 1.e-4);
    compare(reference.back().massKilograms, parameters.massKilograms, "reference mass kg",
            parameters.massKilograms * 1.e-11);
    std::println("sphere-reference R-m={:.12g} central-Pa={:.12g} max-drift-m/s^2={:.9g}",
                 reference.back().radiusMeters, reference.front().pressurePascals, drift);
    double previousFieldError = std::numeric_limits<double>::infinity();
    double initialRadiusError{};
    double previousPressureError = previousFieldError;
    for (const auto count : {4U, 8U, 16U, 32U}) {
        const auto start = simulation::initialEquilibrium::solve(parameters, count, 0, 0);
        if (!start) {
            throw std::runtime_error(start.error());
        }
        const auto& solution = start->radial;
        const auto profile = equalVolumeProfile(solution);
        const auto site =
            subtractVectors(radialAcceleration(profile, positionMeters), radialAcceleration(reference, positionMeters));
        const double fieldError = maximumDrift(profile, reference);
        const double radiusError = solution.radiusMeters - reference.back().radiusMeters;
        const double pressureError = solution.centralPressurePascals - reference.front().pressurePascals;
        std::println("shells={} delta-radius-m={:.12g} delta-central-Pa={:.12g} field-error-max-m/s^2={:.12g} "
                     "site-delta-m/s^2={} iterations={} R-m={:.12g} P-Pa={:.13g} U-error-percent={:.9g} "
                     "binding-magnitude-error-percent={:.9g}",
                     count, radiusError, pressureError, fieldError, coordinates(site), solution.diagnostics.iterations,
                     solution.radiusMeters, solution.centralPressurePascals,
                     100 * (solution.internalEnergyJoules / reference.back().internalEnergyJoules - 1),
                     100 * (solution.gravitationalEnergyJoules / reference.back().gravitationalEnergyJoules - 1));
        if (count == shellCount) {
            initialRadiusError = std::abs(radiusError);
        }
        require(fieldError < previousFieldError && std::abs(radiusError) <= initialRadiusError &&
                    std::abs(pressureError) < previousPressureError,
                "S07 radial refinement did not reduce the discrepancy from the pressure-coordinate sphere");
        previousFieldError = fieldError;
        previousPressureError = std::abs(pressureError);
    }
    return reference;
}
} // namespace derivean::engine::test::motionReference
