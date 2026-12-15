#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ExactMotion.hpp"
#include "motion-reference/SphereProfile.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::simulation::test::motionReference {
namespace {
// Interpolate the first zero of the measured surface speed. No exact turn enters the search.
void checkTurn(const SphereTrajectory& trajectory, double multiplier) {
    const auto exactTime = firstTurnSeconds(multiplier);
    if (!exactTime) {
        return;
    }
    const double sign = multiplier > 1 ? 1 : -1;
    if (!(sign * trajectory.at(1).reading.speedMetersPerSecond > 0)) {
        throw std::runtime_error("Initial displacement opposes the imposed pressure perturbation");
    }
    for (std::size_t index = 2; index < trajectory.size(); ++index) {
        const auto& left = trajectory[index - 1].reading;
        const auto& right = trajectory[index].reading;
        if (sign * right.speedMetersPerSecond > 0) {
            continue;
        }
        const double fraction = left.speedMetersPerSecond / (left.speedMetersPerSecond - right.speedMetersPerSecond);
        const double seconds = std::lerp(left.seconds, right.seconds, fraction);
        const double radiusMeters = left.radiusMeters + (seconds - left.seconds) * left.speedMetersPerSecond / 2;
        const double expectedMeters = initialRadiusMeters() * multiplier / (2 - multiplier);
        const auto& last = trajectory.back().reading;
        std::printf("first turn bracket [%.8g, %.8g] s measured %.12g s %.12g m expected %.12g s %.12g m\n",
                    left.seconds, right.seconds, seconds, radiusMeters, *exactTime, expectedMeters);
        compare("first turn", seconds, *exactTime, 0.10 * *exactTime, "s");
        compare("turn radius", radiusMeters, expectedMeters, 0.25 * std::abs(expectedMeters - initialRadiusMeters()),
                "m");
        if (!(sign * last.speedMetersPerSecond < 0 && sign * (last.radiusMeters - radiusMeters) < 0)) {
            throw std::runtime_error("Sphere failed to reverse after its first turn");
        }
        return;
    }
    throw std::runtime_error("Sphere did not reach a turning point");
}

// Independent smooth integrals for each radial shell. Check the actual S01 energy distribution
// before using its pressure averages for the adiabatic trajectory.
void checkShells(const SphereSample& first, const SphereInventory& inventory) {
    const auto& fields = *first.state.matter->fields;
    const unsigned stride = 3 * inventory.radialLayers - 2;
    double mass = 0, energy = 0;
    for (unsigned layer = 1; layer <= inventory.radialLayers; ++layer) {
        const unsigned end = 3 * layer - 2;
        for (std::size_t sector = 0; sector < fields.extents.size(); sector += stride) {
            for (unsigned offset = layer == 1 ? 0 : end - 3; offset < end; ++offset) {
                mass += fields.components.at(sector + offset).kilograms;
                energy += fields.internalEnergyJoules.at(sector + offset);
            }
        }
        const double fraction = static_cast<double>(layer) / inventory.radialLayers;
        const double massFraction = fraction * fraction * fraction;
        const double energyFraction = massFraction * (5 - 3 * fraction * fraction) / 2;
        compare("enclosed mass", mass, massKilograms * massFraction, 1e-13 * massKilograms, "kg");
        compare("enclosed energy", energy, 0.5 * inventory.pressureMultiplier * bindingEnergyJoules() * energyFraction,
                1e-13 * bindingEnergyJoules(), "J");
    }
}

void checkInitialAcceleration(const SphereSample& first, double multiplier) {
    const auto& extents = first.state.matter->fields->extents;
    double peakError = 0, peakAcceleration = 0;
    for (std::size_t point = 0; point < extents.size(); ++point) {
        const auto& forces = first.state.report.acceleration.at(point);
        const auto measured = addVectors(forces.pressureMetersPerSecondSquared, forces.gravityMetersPerSecondSquared);
        const auto expected =
            scaleVector(volumeCentroid(extents[point]), (multiplier - 1) * frequencySquaredPerSecondSquared);
        if (!finitePosition(measured)) {
            throw std::runtime_error("Sphere received a nonfinite initial acceleration");
        }
        peakError = std::max(peakError, computeVectorLength(subtractVectors(measured, expected)));
        peakAcceleration = std::max(peakAcceleration, computeVectorLength(measured));
    }
    std::printf("initial max |pressure + gravity| %.9g m/s^2 max vector error %.9g m/s^2\n", peakAcceleration,
                peakError);
    compare("initial acceleration error", peakError, 0, 0.03 * frequencySquaredPerSecondSquared * initialRadiusMeters(),
            "m/s^2");
}

void checkFirstInterval(const SphereReading& start, const SphereReading& reading, const ExactMotion& exact,
                        const SphereProfile& profile) {
    // At 150 s resolve the weaker signal from the two 10% pressure changes, including in the control.
    const auto contraction = exactMotion(0.9, reading.seconds);
    const auto expansion = exactMotion(1.1, reading.seconds);
    const double displacement =
        initialRadiusMeters() * std::min(1 - contraction.lengthFactor, expansion.lengthFactor - 1);
    const double speed = initialRadiusMeters() * std::min(-contraction.ratePerSecond, expansion.ratePerSecond);
    const double pressure = std::min(contraction.pressureFactor - 1, 1 - expansion.pressureFactor);
    const double pressureRatio =
        reading.internalJoules / start.internalJoules * std::pow(start.radiusMeters / reading.radiusMeters, 3);
    std::printf("first pressure ratio %.9g error %.8g limits %.8g m %.8g m/s %.8g fraction\n", pressureRatio,
                pressureRatio - exact.pressureFactor, 0.25 * displacement, 0.25 * speed, 0.25 * pressure);
    compare("first radius", reading.radiusMeters, initialRadiusMeters() * exact.lengthFactor, 0.25 * displacement, "m");
    compare("first radius speed", reading.speedMetersPerSecond, initialRadiusMeters() * exact.ratePerSecond,
            0.25 * speed, "m/s");
    compare("first volume mean pressure", pressureRatio, exact.pressureFactor, 0.25 * pressure, "fraction");
    compare("first corner displacement error", profile.displacementErrorMeters, 0, 0.75 * displacement, "m");
    compare("first corner velocity error", profile.velocityErrorMetersPerSecond, 0, 0.75 * speed, "m/s");
    compare("first local pressure error", profile.relativePressureError, 0, 2 * pressure, "fraction");
    compare("first surface pressure error", profile.signedBoundaryPressureError, 0, 2 * pressure, "fraction");
}

void checkEnergies(const SphereReading& reading, const SphereInventory& inventory, const ExactMotion& exact) {
    const double speedMetersPerSecond = initialRadiusMeters() * exact.ratePerSecond;
    const double kineticJoules = massKilograms * (0.3 * speedMetersPerSecond * speedMetersPerSecond +
                                                  0.5 * computeVectorLengthSquared(inventory.velocityMetersPerSecond));
    const double potentialJoules = -bindingEnergyJoules() / exact.lengthFactor;
    const double internalJoules =
        0.5 * inventory.pressureMultiplier * bindingEnergyJoules() / (exact.lengthFactor * exact.lengthFactor);
    // Bound the breathing motion at each sample. Translation must not dilute its energy signal.
    const double speedAllowance = 0.01 * velocityScaleMetersPerSecond();
    const double kineticAllowanceJoules =
        0.3 * massKilograms * speedAllowance * (2 * std::abs(speedMetersPerSecond) + speedAllowance);
    compare("smooth kinetic energy", reading.kineticJoules, kineticJoules, kineticAllowanceJoules, "J");
    compare("smooth potential energy", reading.potentialJoules, potentialJoules, 0.07 * bindingEnergyJoules(), "J");
    compare("smooth internal energy", reading.internalJoules, internalJoules, 0.08 * bindingEnergyJoules(), "J");
}
} // namespace

void checkSphereProfiles(const SphereTrajectory& trajectory, const SphereInventory& inventory) {
    const auto& initial = trajectory.front();
    const double multiplier = inventory.pressureMultiplier;
    checkShells(initial, inventory);
    checkInitialAcceleration(initial, multiplier);
    double peakRadius = 0, peakSpeed = 0, peakPressure = 0, peakOffset = 0, peakVelocity = 0, peakDistortion = 0,
           peakTransverse = 0;
    for (const auto& sample : trajectory) {
        const auto& reading = sample.reading;
        const auto exact = exactMotion(multiplier, reading.seconds);
        const auto profile = measureProfile(initial, sample, inventory);
        const double radiusError = reading.radiusMeters - initialRadiusMeters() * exact.lengthFactor;
        const double speedError = reading.speedMetersPerSecond - initialRadiusMeters() * exact.ratePerSecond;
        peakRadius = std::max(peakRadius, std::abs(radiusError));
        peakSpeed = std::max(peakSpeed, std::abs(speedError));
        peakPressure = std::max(peakPressure, profile.relativePressureError);
        peakOffset = std::max(peakOffset, profile.displacementErrorMeters);
        peakVelocity = std::max(peakVelocity, profile.velocityErrorMetersPerSecond);
        peakDistortion = std::max(peakDistortion, profile.deformationMeters);
        peakTransverse = std::max(peakTransverse, profile.transverseSpeedMetersPerSecond);
        std::printf("t=%g s volume errors %.8g m %.8g m/s corner errors %.8g m %.8g m/s "
                    "mean pressure relative %.8g shape residual %.8g m central %.8g m/s transverse %.8g m/s "
                    "raw surface error %.8g m inner trace %.8g Pa worst signed trace error %.8g\n",
                    reading.seconds, radiusError, speedError, profile.displacementErrorMeters,
                    profile.velocityErrorMetersPerSecond, profile.relativePressureError, profile.deformationMeters,
                    profile.centralSpeedMetersPerSecond, profile.transverseSpeedMetersPerSecond,
                    profile.absoluteSurfaceErrorMeters, profile.boundaryPressurePascals,
                    profile.signedBoundaryPressureError);
        compare("one-sided surface pressure error", profile.signedBoundaryPressureError, 0,
                reading.seconds == 0 ? 1e-13 : 0.4, "fraction");
        if (reading.seconds == intervalSeconds) {
            checkFirstInterval(initial.reading, reading, exact, profile);
        }
        checkEnergies(reading, inventory, exact);
    }
    std::printf("peak errors R %.8g m radial speed %.8g m/s corner %.8g m %.8g m/s pressure relative %.8g "
                "deformation %.8g m transverse %.8g m/s\n",
                peakRadius, peakSpeed, peakOffset, peakVelocity, peakPressure, peakDistortion, peakTransverse);
    compare("equal-volume radius error", peakRadius, 0, 0.05 * initialRadiusMeters(), "m");
    compare("equal-volume speed error", peakSpeed, 0, 0.03 * velocityScaleMetersPerSecond(), "m/s");
    compare("material displacement error", peakOffset, 0, 0.08 * initialRadiusMeters(), "m");
    compare("material velocity error", peakVelocity, 0, 0.05 * velocityScaleMetersPerSecond(), "m/s");
    compare("mean pressure error", peakPressure, 0, 0.4, "fraction");
    compare("departure from uniform expansion", peakDistortion, 0, 0.04 * initialRadiusMeters(), "m");
    compare("transverse speed", peakTransverse, 0, 0.025 * velocityScaleMetersPerSecond(), "m/s");
}

void checkSphere(const SphereTrajectory& trajectory, const SphereInventory& inventory) {
    checkSphereProfiles(trajectory, inventory);
    checkTurn(trajectory, inventory.pressureMultiplier);
}
} // namespace derivean::simulation::test::motionReference
