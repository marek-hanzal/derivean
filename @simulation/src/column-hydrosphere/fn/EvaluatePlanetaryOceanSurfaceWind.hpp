#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr double referenceBaroclinicTemperatureGradientKelvinPerMeter = 1.0e-5;

// Evaluates local 10 m planetary surface wind vector [m/s] from Hadley/Ferrel/Polar circulation belts (consistent with
// EvaluateHydrologicPrecipitationWeights.cpp) plus horizontal thermal-gradient baroclinic geostrophic enhancement.
[[nodiscard]] inline core::Vector3Double computeSurfaceWindVectorMetersPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const planetColumns::PlanetColumns& columns,
    std::size_t columnIndex, double referenceOceanWindSpeedMetersPerSecond) noexcept {
    const core::Vector3Double& centerUnit = grid.cellDirections[columnIndex];
    const core::Vector3Double& eastUnit = grid.cellEastTangents[columnIndex];
    const core::Vector3Double northUnit = core::normalizeVector(core::computeCrossProduct(centerUnit, eastUnit));
    if (columns.parameters.uniformInsolationControl) {
        return core::scaleVector(eastUnit, referenceOceanWindSpeedMetersPerSecond);
    }

    const double sineLatitude = std::clamp(centerUnit.coordinateY, -1.0, 1.0);
    const double absoluteLatitudeDegrees = std::asin(std::abs(sineLatitude)) * (180.0 / std::numbers::pi);
    const double hemisphereSign = sineLatitude >= 0.0 ? 1.0 : -1.0;

    const double tradeToWesterlyBlend = math::evaluateSmoothStep(24.0, 36.0, absoluteLatitudeDegrees);
    const double westerlyToPolarBlend = math::evaluateSmoothStep(58.0, 70.0, absoluteLatitudeDegrees);
    const double zonalDirectionSign = (-1.0 + 2.0 * tradeToWesterlyBlend) * (1.0 - 2.0 * westerlyToPolarBlend);

    const double tradeOffset = (absoluteLatitudeDegrees - 15.0) / 9.0;
    const double stormTrackOffset = (absoluteLatitudeDegrees - 49.0) / 10.5;
    const double subtropicalOffset = (absoluteLatitudeDegrees - 28.0) / 5.5;
    const double tradePeak = 0.45 * std::exp(-0.5 * tradeOffset * tradeOffset);
    const double stormTrackPeak = 0.85 * std::exp(-0.5 * stormTrackOffset * stormTrackOffset);
    const double subtropicalCalm = 1.0 - 0.55 * std::exp(-0.5 * subtropicalOffset * subtropicalOffset);
    const double polarTaper = 1.0 - 0.65 * math::evaluateSmoothStep(72.0, 89.0, absoluteLatitudeDegrees);
    const double beltSpeedFactor = (0.55 + tradePeak + stormTrackPeak) * subtropicalCalm * polarTaper;

    const double meridionalFactor =
        (-0.35 * (1.0 - tradeToWesterlyBlend) + 0.18 * tradeToWesterlyBlend * (1.0 - westerlyToPolarBlend) -
         0.22 * westerlyToPolarBlend) *
        hemisphereSign;
    double eastComponent = zonalDirectionSign * beltSpeedFactor;
    double northComponent = meridionalFactor * beltSpeedFactor;

    const double selfTemperatureKelvin = columns.surfaceTemperatureKelvin[columnIndex];
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    double eastNumerator = 0.0;
    double eastDenominator = 0.0;
    double northNumerator = 0.0;
    double northDenominator = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= grid.totalCellCount) {
            continue;
        }
        const core::Vector3Double chord = core::subtractVectors(grid.cellDirections[neighborIndex], centerUnit);
        const double eastMeters = core::computeDotProduct(chord, eastUnit) * planetRadiusMeters;
        const double northMeters = core::computeDotProduct(chord, northUnit) * planetRadiusMeters;
        const double deltaTemperature = columns.surfaceTemperatureKelvin[neighborIndex] - selfTemperatureKelvin;
        eastNumerator += deltaTemperature * eastMeters;
        eastDenominator += eastMeters * eastMeters;
        northNumerator += deltaTemperature * northMeters;
        northDenominator += northMeters * northMeters;
    }
    const double gradientEast = eastDenominator > 1.0 ? (eastNumerator / eastDenominator) : 0.0;
    const double gradientNorth = northDenominator > 1.0 ? (northNumerator / northDenominator) : 0.0;
    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
    if (gradientMagnitude > 1.0e-12) {
        const double baroclinicBoost =
            0.35 * std::abs(sineLatitude) *
            std::tanh(gradientMagnitude / referenceBaroclinicTemperatureGradientKelvinPerMeter);
        eastComponent += baroclinicBoost * (-hemisphereSign * gradientNorth / gradientMagnitude);
        northComponent += baroclinicBoost * (hemisphereSign * gradientEast / gradientMagnitude);
    }

    const core::Vector3Double windVector =
        core::addVectors(core::scaleVector(eastUnit, eastComponent * referenceOceanWindSpeedMetersPerSecond),
                         core::scaleVector(northUnit, northComponent * referenceOceanWindSpeedMetersPerSecond));
    const double speed = core::computeVectorLength(windVector);
    return speed > maximumOceanWindSpeedMetersPerSecond
               ? core::scaleVector(windVector, maximumOceanWindSpeedMetersPerSecond / speed)
               : windVector;
}

} // namespace derivean::simulation::columnHydrosphere::detail
