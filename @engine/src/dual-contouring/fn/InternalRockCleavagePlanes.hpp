#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::dualContouring::detail {

struct CleavageHalfSpace {
    glm::dvec3 unitNormal{0.0, 1.0, 0.0};
    double offsetMeters = 0.5;
};

struct UnitQuaternion {
    double scalarW = 1.0;
    double vectorX = 0.0;
    double vectorY = 0.0;
    double vectorZ = 0.0;
};

// Deterministic SplitMix64 mixing step (Steele, Lea, and Flood 2014, section 4).
[[nodiscard]] inline std::uint64_t advanceSplitMix64(std::uint64_t& generatorState) noexcept {
    generatorState += 0x9e3779b97f4a7c15ULL;
    std::uint64_t mixedBits = generatorState;
    mixedBits = (mixedBits ^ (mixedBits >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixedBits = (mixedBits ^ (mixedBits >> 27U)) * 0x94d049bb133111ebULL;
    return mixedBits ^ (mixedBits >> 31U);
}

[[nodiscard]] inline double sampleUnitInterval(std::uint64_t& generatorState) noexcept {
    constexpr double inverseMantissaScale = 1.0 / 9007199254740992.0;
    return static_cast<double>(advanceSplitMix64(generatorState) >> 11U) * inverseMantissaScale;
}

[[nodiscard]] inline double sampleUniformRange(std::uint64_t& generatorState, double minimumValue,
                                               double maximumValue) noexcept {
    return minimumValue + (maximumValue - minimumValue) * sampleUnitInterval(generatorState);
}

// Sample a Haar-uniform unit rotation quaternion over SO(3) (Shoemake 1992).
[[nodiscard]] inline UnitQuaternion sampleDeterministicRotation(std::uint64_t& generatorState) noexcept {
    const double firstRandom = sampleUnitInterval(generatorState);
    const double secondAngleRadians = 2.0 * std::numbers::pi * sampleUnitInterval(generatorState);
    const double thirdAngleRadians = 2.0 * std::numbers::pi * sampleUnitInterval(generatorState);
    const double lowerRadius = std::sqrt(std::max(0.0, 1.0 - firstRandom));
    const double upperRadius = std::sqrt(std::max(0.0, firstRandom));
    return UnitQuaternion{
        .scalarW = upperRadius * std::cos(thirdAngleRadians),
        .vectorX = lowerRadius * std::sin(secondAngleRadians),
        .vectorY = lowerRadius * std::cos(secondAngleRadians),
        .vectorZ = upperRadius * std::sin(thirdAngleRadians),
    };
}

[[nodiscard]] inline glm::dvec3 rotateByUnitQuaternion(UnitQuaternion rotation, glm::dvec3 vector) noexcept {
    const glm::dvec3 quaternionVector{rotation.vectorX, rotation.vectorY, rotation.vectorZ};
    const glm::dvec3 crossVector = glm::cross(quaternionVector, vector);
    return vector + 2.0 * (rotation.scalarW * crossVector + glm::cross(quaternionVector, crossVector));
}

// Generate ten to fourteen deterministic cleavage half-spaces shaped by an anisotropic triaxial hull and fitted
// strictly inside safeHalfExtentMeters so every grid boundary corner remains outside solid matter.
[[nodiscard]] inline std::vector<CleavageHalfSpace> buildSeededCleavagePlanes(std::uint32_t archetypeSeed,
                                                                              double safeHalfExtentMeters) {
    std::uint64_t generatorState =
        ((static_cast<std::uint64_t>(archetypeSeed) + 1ULL) * 0xd1b54a32d192ed03ULL) ^ 0x94d049bb133111ebULL;

    const std::uint32_t planeCount = 10U + static_cast<std::uint32_t>(advanceSplitMix64(generatorState) % 5U);
    const glm::dvec3 triaxialAspect{
        sampleUniformRange(generatorState, 0.80, 1.25),
        sampleUniformRange(generatorState, 0.72, 1.08),
        sampleUniformRange(generatorState, 0.78, 1.22),
    };
    const UnitQuaternion baseRotation = sampleDeterministicRotation(generatorState);
    const double goldenAngleRadians = std::numbers::pi * (3.0 - std::sqrt(5.0));

    std::vector<CleavageHalfSpace> planes;
    planes.reserve(planeCount);

    for (std::uint32_t planeIndex = 0U; planeIndex < planeCount; ++planeIndex) {
        const double heightCoordinate =
            1.0 - (2.0 * (static_cast<double>(planeIndex) + 0.5)) / static_cast<double>(planeCount);
        const double radialDistance = std::sqrt(std::max(0.0, 1.0 - heightCoordinate * heightCoordinate));
        const double azimuthRadians = goldenAngleRadians * static_cast<double>(planeIndex);
        const glm::dvec3 fibonacciDirection{
            std::cos(azimuthRadians) * radialDistance,
            heightCoordinate,
            std::sin(azimuthRadians) * radialDistance,
        };
        const glm::dvec3 rotatedDirection = rotateByUnitQuaternion(baseRotation, fibonacciDirection);
        const glm::dvec3 tangentReference =
            std::abs(rotatedDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
        const glm::dvec3 tangentAxisOne = glm::normalize(glm::cross(tangentReference, rotatedDirection));
        const glm::dvec3 tangentAxisTwo = glm::cross(rotatedDirection, tangentAxisOne);
        const double jitterTangentOne = sampleUniformRange(generatorState, -0.22, 0.22);
        const double jitterTangentTwo = sampleUniformRange(generatorState, -0.22, 0.22);
        const glm::dvec3 unitNormal =
            glm::normalize(rotatedDirection + jitterTangentOne * tangentAxisOne + jitterTangentTwo * tangentAxisTwo);

        const glm::dvec3 scaledNormal{
            unitNormal.x * triaxialAspect.x,
            unitNormal.y * triaxialAspect.y,
            unitNormal.z * triaxialAspect.z,
        };
        planes.push_back(CleavageHalfSpace{
            .unitNormal = unitNormal,
            .offsetMeters = glm::length(scaledNormal) * sampleUniformRange(generatorState, 0.86, 1.06),
        });
    }

    glm::dvec3 minimumCornerMeters{std::numeric_limits<double>::infinity()};
    glm::dvec3 maximumCornerMeters{-std::numeric_limits<double>::infinity()};
    bool foundFeasibleVertex = false;

    for (std::size_t firstIndex = 0U; firstIndex < planes.size(); ++firstIndex) {
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < planes.size(); ++secondIndex) {
            const glm::dvec3 firstSecondCross =
                glm::cross(planes[firstIndex].unitNormal, planes[secondIndex].unitNormal);
            for (std::size_t thirdIndex = secondIndex + 1U; thirdIndex < planes.size(); ++thirdIndex) {
                const double determinant = glm::dot(firstSecondCross, planes[thirdIndex].unitNormal);
                if (std::abs(determinant) <= 1.0e-7) {
                    continue;
                }
                const glm::dvec3 secondThirdCross =
                    glm::cross(planes[secondIndex].unitNormal, planes[thirdIndex].unitNormal);
                const glm::dvec3 thirdFirstCross =
                    glm::cross(planes[thirdIndex].unitNormal, planes[firstIndex].unitNormal);
                const glm::dvec3 candidateVertexMeters = (planes[firstIndex].offsetMeters * secondThirdCross +
                                                          planes[secondIndex].offsetMeters * thirdFirstCross +
                                                          planes[thirdIndex].offsetMeters * firstSecondCross) /
                                                         determinant;

                bool feasible = true;
                for (const CleavageHalfSpace& constraintPlane : planes) {
                    if (glm::dot(constraintPlane.unitNormal, candidateVertexMeters) >
                        constraintPlane.offsetMeters + 1.0e-6) {
                        feasible = false;
                        break;
                    }
                }
                if (feasible) {
                    minimumCornerMeters = glm::min(minimumCornerMeters, candidateVertexMeters);
                    maximumCornerMeters = glm::max(maximumCornerMeters, candidateVertexMeters);
                    foundFeasibleVertex = true;
                }
            }
        }
    }

    if (foundFeasibleVertex) {
        const glm::dvec3 boundingCenterMeters = 0.5 * (minimumCornerMeters + maximumCornerMeters);
        const glm::dvec3 halfExtentMeters = 0.5 * (maximumCornerMeters - minimumCornerMeters);
        const double maximumHalfExtentMeters =
            std::max({halfExtentMeters.x, halfExtentMeters.y, halfExtentMeters.z, 1.0e-6});
        const double uniformScaleFactor = safeHalfExtentMeters / maximumHalfExtentMeters;
        for (CleavageHalfSpace& plane : planes) {
            const double centeredOffsetMeters = plane.offsetMeters - glm::dot(plane.unitNormal, boundingCenterMeters);
            plane.offsetMeters = std::max(0.05 * safeHalfExtentMeters, centeredOffsetMeters * uniformScaleFactor);
        }
    }

    return planes;
}

} // namespace derivean::engine::dualContouring::detail
