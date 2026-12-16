#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/schema/GravitySample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <expected>
#include <numbers>
#include <string>

namespace derivean::simulation::gravity {
[[nodiscard]] inline double equivalentSphereRadiusMeters(double volumeCubicMeters) {
    return std::cbrt((3.0 * volumeCubicMeters) / (4.0 * std::numbers::pi));
}

[[nodiscard]] inline double displacementDistanceMeters(core::Vector3Double displacementMeters) {
    const double squaredDistanceMetersSquared = core::computeVectorLengthSquared(displacementMeters);
    if (std::isnormal(squaredDistanceMetersSquared)) {
        return std::sqrt(squaredDistanceMetersSquared);
    }
    if (displacementMeters.coordinateX == 0.0 && displacementMeters.coordinateY == 0.0 &&
        displacementMeters.coordinateZ == 0.0) {
        return 0.0;
    }
    return std::hypot(displacementMeters.coordinateX, displacementMeters.coordinateY, displacementMeters.coordinateZ);
}

// Uniform-density sphere self-binding energy: U_self = -(3/5) * G * m^2 / R.
// Ordered as (G * m / R) * m to prevent premature m^2 overflow at large scales.
[[nodiscard]] inline std::expected<double, std::string> sphereSelfEnergyJoules(double massKilograms,
                                                                               double equivalentRadiusMeters) {
    const double specificPotentialJoulesPerKilogram =
        (newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms) / equivalentRadiusMeters;
    const double energyJoules = -0.6 * (specificPotentialJoulesPerKilogram * massKilograms);
    if (!std::isfinite(energyJoules) || !(energyJoules < 0.0)) {
        return std::unexpected("Unrepresentable total gravitational energy");
    }
    return energyJoules;
}

// Symmetric pairwise softening length ensures F_ij = -F_ji and a single well-defined U_ij.
[[nodiscard]] inline double pairwiseSofteningRadiusMeters(double firstRadiusMeters, double secondRadiusMeters) {
    return std::max(firstRadiusMeters, secondRadiusMeters);
}

// Fast register-only monopole kernel reusing already-computed displacement and squared distance.
// Returns false on overflow, underflow, or non-finite values so callers fall back to evaluateSphereSample.
[[nodiscard]] inline bool tryEvaluateMonopoleFromDisplacement(double displacementX, double displacementY,
                                                              double displacementZ, double squaredDistance,
                                                              double gravitationalParameter,
                                                              GravitySample& outputSample) noexcept {
    if (!std::isnormal(squaredDistance)) {
        return false;
    }
    const double inverseDistance = 1.0 / std::sqrt(squaredDistance);
    const double potentialMagnitude = gravitationalParameter * inverseDistance;
    const double accelerationMagnitude = potentialMagnitude * inverseDistance;
    const double accelerationOverDistance = accelerationMagnitude * inverseDistance;
    if (!std::isnormal(potentialMagnitude) || !std::isnormal(accelerationMagnitude) ||
        !std::isnormal(accelerationOverDistance)) {
        return false;
    }
    const core::Vector3Double acceleration{accelerationOverDistance * displacementX,
                                           accelerationOverDistance * displacementY,
                                           accelerationOverDistance * displacementZ};
    if (!std::isfinite(acceleration.coordinateX) || !std::isfinite(acceleration.coordinateY) ||
        !std::isfinite(acceleration.coordinateZ)) {
        return false;
    }
    outputSample = GravitySample{-potentialMagnitude, acceleration};
    return true;
}

// Fast register-only equivalent-sphere kernel for normal finite inputs.
// Returns false on overflow, underflow, or extreme scaling so callers fall back to evaluateSphereSample.
[[nodiscard]] inline bool tryEvaluateSphereSample(core::Vector3Double sourcePositionMeters, double sourceMassKilograms,
                                                  double softeningRadiusMeters, core::Vector3Double probePositionMeters,
                                                  GravitySample& outputSample) noexcept {
    const double displacementX = sourcePositionMeters.coordinateX - probePositionMeters.coordinateX;
    const double displacementY = sourcePositionMeters.coordinateY - probePositionMeters.coordinateY;
    const double displacementZ = sourcePositionMeters.coordinateZ - probePositionMeters.coordinateZ;
    const double squaredDistance =
        displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
    const double gravitationalParameter =
        newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * sourceMassKilograms;

    if (softeningRadiusMeters > 0.0) {
        const double squaredSoftening = softeningRadiusMeters * softeningRadiusMeters;
        if (std::isnormal(squaredSoftening) && squaredDistance < squaredSoftening) {
            if (!std::isfinite(squaredDistance)) {
                return false;
            }
            const double inverseRadius = 1.0 / softeningRadiusMeters;
            const double surfacePotentialMagnitude = gravitationalParameter * inverseRadius;
            const double squaredRatio = squaredDistance * (inverseRadius * inverseRadius);
            const double potentialJoulesPerKilogram = -surfacePotentialMagnitude * (0.5 * (3.0 - squaredRatio));
            const double accelerationScale = (surfacePotentialMagnitude * inverseRadius) * inverseRadius;
            if (!std::isfinite(potentialJoulesPerKilogram) || !(potentialJoulesPerKilogram < 0.0) ||
                (squaredDistance > 0.0 && !std::isnormal(accelerationScale))) {
                return false;
            }
            const core::Vector3Double acceleration{accelerationScale * displacementX, accelerationScale * displacementY,
                                                   accelerationScale * displacementZ};
            if (!std::isfinite(acceleration.coordinateX) || !std::isfinite(acceleration.coordinateY) ||
                !std::isfinite(acceleration.coordinateZ)) {
                return false;
            }
            outputSample = GravitySample{potentialJoulesPerKilogram, acceleration};
            return true;
        }
    }

    return tryEvaluateMonopoleFromDisplacement(displacementX, displacementY, displacementZ, squaredDistance,
                                               gravitationalParameter, outputSample);
}

// Full-range fallback equivalent-sphere kernel with std::hypot and explicit error reporting.
[[nodiscard]] inline std::expected<GravitySample, std::string> evaluateSphereSample(
    core::Vector3Double sourcePositionMeters, double sourceMassKilograms, double softeningRadiusMeters,
    core::Vector3Double probePositionMeters) {
    GravitySample fastSample{};
    if (tryEvaluateSphereSample(sourcePositionMeters, sourceMassKilograms, softeningRadiusMeters, probePositionMeters,
                                fastSample)) {
        return fastSample;
    }

    const core::Vector3Double displacementMeters = core::subtractVectors(sourcePositionMeters, probePositionMeters);
    if (!std::isfinite(displacementMeters.coordinateX) || !std::isfinite(displacementMeters.coordinateY) ||
        !std::isfinite(displacementMeters.coordinateZ)) {
        return std::unexpected("non-finite gravity displacement in meters");
    }

    const double distanceMeters = displacementDistanceMeters(displacementMeters);
    if (!std::isfinite(distanceMeters)) {
        return std::unexpected("gravity separation outside normal floating-point range");
    }

    const double gravitationalParameter =
        newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * sourceMassKilograms;

    if (distanceMeters < softeningRadiusMeters) {
        const double surfacePotentialMagnitude = gravitationalParameter / softeningRadiusMeters;
        const double radialFraction = distanceMeters / softeningRadiusMeters;
        const double potentialJoulesPerKilogram =
            -surfacePotentialMagnitude * (0.5 * (3.0 - radialFraction * radialFraction));
        if (!std::isfinite(potentialJoulesPerKilogram) || !(potentialJoulesPerKilogram < 0.0)) {
            return std::unexpected("gravity potential outside normal floating-point range");
        }
        if (distanceMeters == 0.0) {
            return GravitySample{potentialJoulesPerKilogram, {0.0, 0.0, 0.0}};
        }
        const double surfaceGravity = surfacePotentialMagnitude / softeningRadiusMeters;
        const core::Vector3Double normalizedDisplacement =
            core::scaleVector(displacementMeters, 1.0 / softeningRadiusMeters);
        const core::Vector3Double acceleration = core::scaleVector(normalizedDisplacement, surfaceGravity);
        if (!std::isfinite(acceleration.coordinateX) || !std::isfinite(acceleration.coordinateY) ||
            !std::isfinite(acceleration.coordinateZ)) {
            return std::unexpected("gravity acceleration outside normal floating-point range");
        }
        return GravitySample{potentialJoulesPerKilogram, acceleration};
    }

    if (!(distanceMeters > 0.0)) {
        return std::unexpected("zero distance to point mass gravity source");
    }
    const double potentialMagnitude = gravitationalParameter / distanceMeters;
    const double accelerationMagnitude = potentialMagnitude / distanceMeters;
    if (!std::isnormal(potentialMagnitude) || !std::isnormal(accelerationMagnitude)) {
        return std::unexpected("gravity acceleration outside normal floating-point range");
    }
    const core::Vector3Double unitDisplacement = core::scaleVector(displacementMeters, 1.0 / distanceMeters);
    const core::Vector3Double acceleration = core::scaleVector(unitDisplacement, accelerationMagnitude);
    if (!std::isfinite(acceleration.coordinateX) || !std::isfinite(acceleration.coordinateY) ||
        !std::isfinite(acceleration.coordinateZ)) {
        return std::unexpected("gravity acceleration outside normal floating-point range");
    }
    return GravitySample{-potentialMagnitude, acceleration};
}
} // namespace derivean::simulation::gravity
