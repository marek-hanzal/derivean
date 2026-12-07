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
// Datum: resting horizontal free surface z_ref = referenceFluidDepthMeters over variable bathymetry
// with wetting and drying (Lorenz 1955; Ringler et al. 2010; Fjordholm, Mishra & Tadmor 2011):
//   h_ref = max(z_ref - b, 0),   u_b = max(b - z_ref, 0)
//   Phi(h) = integral_b^(b+h) rho * g * A * (z - z_ref) dz = rho * g * A * ((b - z_ref) * h + 0.5 * h^2)
//   KE     = 0.5 * rho * A * h * |u|^2,   u = q / max(h, 1e-6)
//   APE    = Phi(h) - Phi(h_ref) = rho * g * A * (u_b * h + 0.5 * (h - h_ref)^2)
//
// Physical invariants:
//   - Strictly non-negative in every cell (KE >= 0, APE >= 0).
//   - Vanishes identically (0 J) for any resting equilibrium with shoreline (h = max(z_ref - b, 0), q = 0),
//     including both submerged lake-at-rest columns (b + h = z_ref) and dry uplands (b >= z_ref, h = 0).
//   - Equals rho * g * A * ((b - z_ref) * h + 0.5 * h^2) for water perched on uplands (b > z_ref, h > 0),
//     and is C1-continuous across the shoreline (b = z_ref).
//   - Differs from shallow-water total potential energy rho * g * A * (b * h + 0.5 * h^2)
//     (Fjordholm, Mishra & Tadmor 2011) solely by -g * z_ref * (rho * A * h) + 0.5 * rho * g * A * h_ref^2,
//     so global sum(KE + APE) tracks shallow-water mechanical energy exactly up to a constant whenever
//     total fluid mass and stationary topography are conserved.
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
    const double clampedDepthMeters = std::max(0.0, fluidDepthMeters);
    const double safeDepthMeters = std::max(clampedDepthMeters, 1.0e-6);
    const double momentumSquared =
        momentumComponentX * momentumComponentX +
        momentumComponentY * momentumComponentY +
        momentumComponentZ * momentumComponentZ;
    const double arealDensityKilogramsPerMeter =
        referenceDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
    const double bedrockMinusDatumMeters = bedrockElevationMeters - referenceFluidDepthMeters;
    const double restingDepthMeters = std::max(0.0, -bedrockMinusDatumMeters);
    const double uplandElevationAboveDatumMeters = std::max(0.0, bedrockMinusDatumMeters);
    const double depthAnomalyMeters = clampedDepthMeters - restingDepthMeters;
    const double availablePotentialTermSquareMeters =
        uplandElevationAboveDatumMeters * clampedDepthMeters +
        0.5 * depthAnomalyMeters * depthAnomalyMeters;
    return CellMechanicalEnergy{
        0.5 * arealDensityKilogramsPerMeter * momentumSquared *
            (clampedDepthMeters / (safeDepthMeters * safeDepthMeters)),
        arealDensityKilogramsPerMeter * surfaceGravityMetersPerSecondSquared *
            availablePotentialTermSquareMeters,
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
