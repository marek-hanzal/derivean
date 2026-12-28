#pragma once

#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Fast C^2-continuous periodic sine/cosine approximation on arbitrary radian angles using range reduction onto
// [-pi/2, pi/2] and degree-7 minimax Taylor expansion (max error < 1.5e-6, zero libm stalls, IEEE-754 deterministic).
[[nodiscard]] inline double fastVolumetricSineRadians(double angleRadians) noexcept {
    constexpr double inverseTwoPi = 0.15915494309189533577;
    constexpr double twoPi = 6.28318530717958647692;
    double wrappedTurns = angleRadians * inverseTwoPi;
    wrappedTurns -= std::floor(wrappedTurns + 0.5);
    double foldedTurns = wrappedTurns;
    if (foldedTurns > 0.25) {
        foldedTurns = 0.5 - foldedTurns;
    } else if (foldedTurns < -0.25) {
        foldedTurns = -0.5 - foldedTurns;
    }
    const double reducedRadians = foldedTurns * twoPi;
    const double squared = reducedRadians * reducedRadians;
    return reducedRadians * (1.0 - squared * (0.16666666666666666 -
                                              squared * (0.008333333333333333 - squared * 0.00019841269841269841)));
}

[[nodiscard]] inline double fastVolumetricCosineRadians(double angleRadians) noexcept {
    return fastVolumetricSineRadians(angleRadians + 1.57079632679489661923);
}

// Rebase-invariant 3D quintic gradient noise supporting arbitrary positive wavelengths via scaled unit-wavelength call
// to evaluateWorldQuinticGradientNoise (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
[[nodiscard]] inline double evaluateScaledVolumetricGradientNoise(glm::dvec3 pointMeters, double wavelengthMeters,
                                                                  std::uint64_t seedSalt) noexcept {
    const double safeWavelength = std::max(wavelengthMeters, 0.1);
    if (safeWavelength >= 1.0) {
        return surfaceExplorer::detail::evaluateWorldQuinticGradientNoise(pointMeters, safeWavelength, seedSalt);
    }
    return surfaceExplorer::detail::evaluateWorldQuinticGradientNoise(pointMeters / safeWavelength, 1.0, seedSalt);
}

[[nodiscard]] inline glm::dvec3 evaluatePlanetFixedWarpVectorThreeDimensionalMeters(glm::dvec3 planetFixedMeters,
                                                                                    double wavelengthMeters,
                                                                                    double amplitudeMeters,
                                                                                    std::uint64_t seed) noexcept {
    return amplitudeMeters *
           glm::dvec3{
               evaluateScaledVolumetricGradientNoise(planetFixedMeters, wavelengthMeters, seed ^ 0x6A09E667F3BCC908ULL),
               evaluateScaledVolumetricGradientNoise(planetFixedMeters + glm::dvec3{19.3, -11.7, 7.1}, wavelengthMeters,
                                                     seed ^ 0x3C6EF372FE94F82AULL),
               evaluateScaledVolumetricGradientNoise(planetFixedMeters + glm::dvec3{-13.7, 5.9, 17.3}, wavelengthMeters,
                                                     seed ^ 0xBB67AE8584CAA73BULL),
           };
}

[[nodiscard]] inline std::uint32_t hashVolumetricLatticeThreeDimensional(std::int64_t cellX, std::int64_t cellY,
                                                                         std::int64_t cellZ,
                                                                         std::uint64_t seed) noexcept {
    return surfaceExplorer::detail::hashMineralNoiseLatticeCell(cellX, cellY, cellZ, seed);
}

// Chart-rebase-invariant 3D Voronoi cellular crack edge distance (secondDistance - firstDistance in meters) on a 3x3x3
// planet-fixed neighbor lattice (Worley 1996; Jarzynski & Olano 2020; docs/credits.md).
[[nodiscard]] inline double evaluateVoronoiCrackEdgeDistanceThreeDimensionalMeters(glm::dvec3 planetFixedMeters,
                                                                                   double cellWavelengthMeters,
                                                                                   std::uint64_t seed) noexcept {
    const double safeWavelength = std::max(cellWavelengthMeters, 0.5);
    const glm::dvec3 scaledPoint = planetFixedMeters / safeWavelength;
    const auto baseCellX = static_cast<std::int64_t>(std::floor(scaledPoint.x));
    const auto baseCellY = static_cast<std::int64_t>(std::floor(scaledPoint.y));
    const auto baseCellZ = static_cast<std::int64_t>(std::floor(scaledPoint.z));
    const glm::dvec3 localFraction{scaledPoint.x - static_cast<double>(baseCellX),
                                   scaledPoint.y - static_cast<double>(baseCellY),
                                   scaledPoint.z - static_cast<double>(baseCellZ)};

    constexpr double inverseUnitScale = 1.0 / 4294967295.0;
    double firstDistanceSquared = std::numeric_limits<double>::infinity();
    double secondDistanceSquared = std::numeric_limits<double>::infinity();

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const std::int64_t cellZ = baseCellZ + offsetZ;
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            const std::int64_t cellY = baseCellY + offsetY;
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::int64_t cellX = baseCellX + offsetX;
                const double jitterX = 0.14 + 0.72 *
                                                  static_cast<double>(hashVolumetricLatticeThreeDimensional(
                                                      cellX, cellY, cellZ, seed ^ 0x517CC1B727220A95ULL)) *
                                                  inverseUnitScale;
                const double jitterY = 0.14 + 0.72 *
                                                  static_cast<double>(hashVolumetricLatticeThreeDimensional(
                                                      cellX, cellY, cellZ, seed ^ 0xD6E8FEB86659FD93ULL)) *
                                                  inverseUnitScale;
                const double jitterZ = 0.14 + 0.72 *
                                                  static_cast<double>(hashVolumetricLatticeThreeDimensional(
                                                      cellX, cellY, cellZ, seed ^ 0xA0761D6478BD642FULL)) *
                                                  inverseUnitScale;
                const glm::dvec3 candidateOffset{static_cast<double>(offsetX) + jitterX - localFraction.x,
                                                 static_cast<double>(offsetY) + jitterY - localFraction.y,
                                                 static_cast<double>(offsetZ) + jitterZ - localFraction.z};
                const double distanceSquared = glm::dot(candidateOffset, candidateOffset);
                if (distanceSquared < firstDistanceSquared) {
                    secondDistanceSquared = firstDistanceSquared;
                    firstDistanceSquared = distanceSquared;
                } else if (distanceSquared < secondDistanceSquared) {
                    secondDistanceSquared = distanceSquared;
                }
            }
        }
    }
    return std::max(0.0, std::sqrt(secondDistanceSquared) - std::sqrt(firstDistanceSquared)) * safeWavelength;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
