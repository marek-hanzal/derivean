#pragma once

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Smooth polar direction-taper bounds on horizontal radius sin(colatitude) = sqrt(x^2 + z^2).
// Strictly zero across the near-pole basis switch (1e-6 -> 6.37 m on Earth) up to ~127 m, and strictly 1.0 by
// ~4.78 km (latitude <= 89.957 deg), keeping 16-36 km strike-filtered massifs free of polar ring cliffs with exact
// C^2 analytical derivatives.
inline constexpr double sphericalPolarDirectionLowerSine = 2.0e-5;
inline constexpr double sphericalPolarDirectionUpperSine = 7.5e-4;
inline constexpr double sphericalMinimumPlanetRadiusMeters = 10'000.0;

// 3D tangent-space position or vector field on S^2 together with its exact derivatives along local (east, north).
struct SphericalTangentVector {
    glm::dvec3 value{0.0, 0.0, 0.0};
    glm::dvec3 eastDerivative{0.0, 0.0, 0.0};
    glm::dvec3 northDerivative{0.0, 0.0, 0.0};
};

// Local spherical orthonormal (east, north) basis matching core::computeLocalEastNorthTangents with exact spherical
// Christoffel derivatives and C^2 polar direction attenuation for geographic (east, north) inputs.
struct SphericalTangentFrame {
    glm::dvec3 normalUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 0.0, -1.0};
    glm::dvec3 eastDerivativeAlongEast{0.0, 0.0, 0.0};
    glm::dvec3 eastDerivativeAlongNorth{0.0, 0.0, 0.0};
    glm::dvec3 northDerivativeAlongEast{0.0, 0.0, 0.0};
    glm::dvec3 northDerivativeAlongNorth{0.0, 0.0, 0.0};
    double polarDirectionGate = 1.0;
    double polarDirectionGateNorthSlope = 0.0;

    [[nodiscard]] SphericalTangentVector tangentVector(double eastComponent, double northComponent) const noexcept {
        return {
            eastComponent * eastUnit + northComponent * northUnit,
            eastComponent * eastDerivativeAlongEast + northComponent * northDerivativeAlongEast,
            eastComponent * eastDerivativeAlongNorth + northComponent * northDerivativeAlongNorth,
        };
    }

    [[nodiscard]] SphericalTangentVector polarGatedTangentVector(double eastComponent,
                                                                 double northComponent) const noexcept {
        const SphericalTangentVector base = tangentVector(eastComponent, northComponent);
        return {
            polarDirectionGate * base.value,
            polarDirectionGate * base.eastDerivative,
            polarDirectionGate * base.northDerivative + polarDirectionGateNorthSlope * base.value,
        };
    }
};

inline void computeSphericalEastNorthAxes(const glm::dvec3& unitNormal, glm::dvec3& eastUnitOut,
                                          glm::dvec3& northUnitOut) noexcept {
    const double horizontalSquared = unitNormal.x * unitNormal.x + unitNormal.z * unitNormal.z;
    const glm::dvec3 poleAxis = horizontalSquared < 1.0e-12 ? glm::dvec3{0.0, 0.0, 1.0} : glm::dvec3{0.0, 1.0, 0.0};
    const glm::dvec3 eastRaw = glm::cross(poleAxis, unitNormal);
    const double eastLength = std::sqrt(std::max(glm::dot(eastRaw, eastRaw), 1.0e-24));
    eastUnitOut = eastRaw / eastLength;
    northUnitOut = glm::cross(unitNormal, eastUnitOut);
}

// Exact shortest-geodesic Levi-Civita parallel transport of a tangent vector from sourceNormal to targetNormal on S^2.
[[nodiscard]] inline glm::dvec3 parallelTransportTangentVector(const glm::dvec3& sourceNormal,
                                                               const glm::dvec3& targetNormal,
                                                               const glm::dvec3& sourceVector) noexcept {
    const double denominator = 1.0 + glm::dot(sourceNormal, targetNormal);
    if (!(denominator > 1.0e-12)) {
        return sourceVector - targetNormal * glm::dot(sourceVector, targetNormal);
    }
    return sourceVector - (glm::dot(sourceVector, targetNormal) / denominator) * (sourceNormal + targetNormal);
}

[[nodiscard]] inline SphericalTangentVector offsetSpatialPoint(const SphericalTangentVector& base,
                                                               const SphericalTangentVector& tangent, double weight,
                                                               glm::dvec2 weightGradient) noexcept {
    return {
        base.value + weight * tangent.value,
        base.eastDerivative + weightGradient.x * tangent.value + weight * tangent.eastDerivative,
        base.northDerivative + weightGradient.y * tangent.value + weight * tangent.northDerivative,
    };
}

[[nodiscard]] inline SphericalTangentFrame buildSharedSphericalTangentFrame(const glm::dvec3& surfaceDirectionUnit,
                                                                            double planetRadiusMeters) noexcept {
    const double directionLength = glm::length(surfaceDirectionUnit);
    const double inverseRadius = 1.0 / std::max(planetRadiusMeters, sphericalMinimumPlanetRadiusMeters);
    const glm::dvec3 unitNormal = (std::isfinite(directionLength) && directionLength > 1.0e-12)
                                      ? (surfaceDirectionUnit / directionLength)
                                      : glm::dvec3{0.0, 1.0, 0.0};
    const double horizontalSquared = unitNormal.x * unitNormal.x + unitNormal.z * unitNormal.z;
    const bool nearPole = horizontalSquared < 1.0e-12;
    const glm::dvec3 poleAxis = nearPole ? glm::dvec3{0.0, 0.0, 1.0} : glm::dvec3{0.0, 1.0, 0.0};
    const glm::dvec3 eastRaw = glm::cross(poleAxis, unitNormal);
    const double eastLength = std::sqrt(std::max(glm::dot(eastRaw, eastRaw), 1.0e-24));
    const glm::dvec3 eastUnit = eastRaw / eastLength;
    const glm::dvec3 northUnit = glm::cross(unitNormal, eastUnit);
    const auto computeEastDerivative = [&](const glm::dvec3& stepDirection) noexcept -> glm::dvec3 {
        const glm::dvec3 raw = glm::cross(poleAxis, stepDirection) * inverseRadius;
        return (raw - eastUnit * glm::dot(eastUnit, raw)) / eastLength;
    };
    const glm::dvec3 eastAlongEast = computeEastDerivative(eastUnit);
    const glm::dvec3 eastAlongNorth = computeEastDerivative(northUnit);
    const glm::dvec3 northAlongEast = glm::cross(unitNormal, eastAlongEast);
    const glm::dvec3 northAlongNorth =
        glm::cross(northUnit, eastUnit) * inverseRadius + glm::cross(unitNormal, eastAlongNorth);

    const double horizontalLength = std::sqrt(std::max(horizontalSquared, 0.0));
    constexpr double inverseSpan = 1.0 / (sphericalPolarDirectionUpperSine - sphericalPolarDirectionLowerSine);
    double polarGate = 1.0;
    double polarGateNorthSlope = 0.0;
    if (horizontalLength <= sphericalPolarDirectionLowerSine) {
        polarGate = 0.0;
    } else if (horizontalLength < sphericalPolarDirectionUpperSine) {
        const double fraction = (horizontalLength - sphericalPolarDirectionLowerSine) * inverseSpan;
        const double oneMinus = 1.0 - fraction;
        const double squared = fraction * fraction;
        polarGate = squared * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
        const double gateSlopeWithSine = (30.0 * squared * oneMinus * oneMinus) * inverseSpan;
        polarGateNorthSlope = gateSlopeWithSine * (-unitNormal.y * inverseRadius);
    }

    return {
        unitNormal,     eastUnit,        northUnit, eastAlongEast,       eastAlongNorth,
        northAlongEast, northAlongNorth, polarGate, polarGateNorthSlope,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
