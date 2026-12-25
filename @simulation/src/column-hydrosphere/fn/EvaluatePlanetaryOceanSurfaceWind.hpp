#pragma once

#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnHydrosphere {

inline constexpr double referenceBaroclinicTemperatureGradientKelvinPerMeter = 1.0e-5;

// Evaluates local 10 m planetary surface wind vector [m/s] on a single column from the shared 3-cell
// Hadley/Ferrel/Polar base belts plus local horizontal baroclinic geostrophic enhancement.
[[nodiscard]] inline core::Vector3Double computeSurfaceWindVectorMetersPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const planetColumns::PlanetColumns& columns,
    std::size_t columnIndex, double referenceWindSpeedMetersPerSecond) noexcept {
    const core::Vector3Double& centerUnit = grid.cellDirections[columnIndex];
    const core::Vector3Double& eastUnit = grid.cellEastTangents[columnIndex];
    const core::Vector3Double& northUnit = grid.cellNorthTangents[columnIndex];
    if (columns.parameters.uniformInsolationControl) {
        return core::scaleVector(eastUnit, referenceWindSpeedMetersPerSecond);
    }

    const double sineLatitude = std::clamp(centerUnit.coordinateY, -1.0, 1.0);
    const double hemisphereSign = sineLatitude >= 0.0 ? 1.0 : -1.0;
    double eastComponent = 0.0;
    double northComponent = 0.0;
    columnClimate::evaluateThreeCellBaseWindFactors(sineLatitude, eastComponent, northComponent);

    double gradientEast = 0.0;
    double gradientNorth = 0.0;
    columnClimate::computeCellSurfaceTangentGradient(grid, columns.surfaceTemperatureKelvin, columnIndex, gradientEast,
                                                     gradientNorth);
    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
    if (gradientMagnitude > 1.0e-12) {
        const double baroclinicBoost =
            0.35 * std::abs(sineLatitude) *
            std::tanh(gradientMagnitude / referenceBaroclinicTemperatureGradientKelvinPerMeter);
        eastComponent += baroclinicBoost * (-hemisphereSign * gradientNorth / gradientMagnitude);
        northComponent += baroclinicBoost * (hemisphereSign * gradientEast / gradientMagnitude);
    }

    const core::Vector3Double windVector =
        core::addVectors(core::scaleVector(eastUnit, eastComponent * referenceWindSpeedMetersPerSecond),
                         core::scaleVector(northUnit, northComponent * referenceWindSpeedMetersPerSecond));
    const double speed = core::computeVectorLength(windVector);
    return speed > maximumOceanWindSpeedMetersPerSecond
               ? core::scaleVector(windVector, maximumOceanWindSpeedMetersPerSecond / speed)
               : windVector;
}

} // namespace derivean::simulation::columnHydrosphere
