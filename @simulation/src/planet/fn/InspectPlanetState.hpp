#pragma once

#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetContinuousSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planet {

struct CellMechanicalEnergy {
    double kineticEnergyJoules = 0.0;
    double availablePotentialEnergyJoules = 0.0;
};

// Single authoritative mechanical-energy contract shared by CPU initialization/inspection
// (computePlanetDiagnostics) and GPU readback reduction (computeGpuPlanetDiagnostics).
//
// Datum: resting flat free surface z_ref = referenceFluidDepthMeters (Lorenz 1955; Ringler et al. 2010).
//   KE  = 0.5 * rho * A * h * |u|^2,   u = q / max(h, 1e-6)
//   APE = 0.5 * rho * g * A * ((b + h) - z_ref)^2
// Vanishes identically (0 J) for a flat resting fluid surface (b + h = z_ref, q = 0), including
// lake-at-rest over arbitrary uneven bedrock (h = z_ref - b, q = 0), and matches the shallow-water
// mechanical energy invariant over stationary topography up to a mass- and bedrock-only constant.
inline CellMechanicalEnergy computeCellMechanicalEnergy(
    double cellAreaSquareMeters,
    double referenceDensityKilogramsPerCubicMeter,
    double surfaceGravityMetersPerSecondSquared,
    double referenceFluidDepthMeters,
    double fluidDepthMeters,
    double bedrockElevationMeters,
    double momentumComponentX,
    double momentumComponentY,
    double momentumComponentZ
) noexcept {
    const double clampedDepth = std::max(fluidDepthMeters, 0.0);
    const double inverseDepth = 1.0 / std::max(clampedDepth, 1.0e-6);
    const double velocityX = momentumComponentX * inverseDepth;
    const double velocityY = momentumComponentY * inverseDepth;
    const double velocityZ = momentumComponentZ * inverseDepth;
    const double flowSpeedSquared =
        velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ;
    const double surfaceAnomalyMeters = (bedrockElevationMeters + clampedDepth) - referenceFluidDepthMeters;
    return CellMechanicalEnergy{
        0.5 * referenceDensityKilogramsPerCubicMeter * cellAreaSquareMeters * clampedDepth * flowSpeedSquared,
        0.5 * referenceDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared *
            cellAreaSquareMeters * surfaceAnomalyMeters * surfaceAnomalyMeters,
    };
}

PlanetDiagnostics computePlanetDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state
) noexcept;

PlanetCellSample samplePlanetCellByIndex(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    std::uint32_t cellIndex
) noexcept;

PlanetCellSample samplePlanetAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept;

// Seam-free C0-continuous Delaunay barycentric interpolation of authoritative planetary fields.
PlanetContinuousSample samplePlanetContinuousAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept;

// Coherent O(1) continuous sampling seeded from a reusable Delaunay triangle hint.
PlanetContinuousSample samplePlanetContinuousWithHint(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept;

} // namespace derivean::simulation::planet
