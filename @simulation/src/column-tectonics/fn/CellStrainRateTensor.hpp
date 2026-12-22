#pragma once

#include "column-tectonics/schema/StaticEdgeShearEntry.hpp"
#include "column-tectonics/schema/StaticOrthographicCellStencil.hpp"
#include "column-tectonics/schema/StaticStrainRateGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Thread-safe immutable cache of static orthographic strain/vorticity stencils keyed on VoronoiSphereGrid topology.
[[nodiscard]] std::shared_ptr<const StaticStrainRateGeometry> acquireStaticStrainRateGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

// Computes the rotationally isotropic, exact Killing-invariant 2D symmetric surface strain-rate second invariant
// eps_dot_II on every Voronoi column using the cached orthographic tangent least-squares stencil.
void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                          std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
                                          std::vector<double>& cellStrainRatePerSecondOutput,
                                          core::WorkQueue* workQueue = nullptr);

// Computes the intact-plate weighted local surface spin (vorticity Omega_i = 0.5 * (d_E v_N - d_N v_E) = omega . r_i)
// on every Voronoi column using precomputed unweighted stencils on intact cells (uniform weight 1 + 1e-4 cancels
// identically in G^{-1} R) and exact (1 - D_e)^2 + 1e-4 weighted least squares on damaged fault-adjacent cells.
void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& cellVorticityPerSecondOutput, core::WorkQueue* workQueue = nullptr,
    const StaticStrainRateGeometry* cachedGeometry = nullptr);

// Fast cached Killing-invariant edge strain rate using precomputed StaticEdgeShearEntry (zero trig/cross/div).
[[nodiscard]] inline double computeKillingInvariantEdgeStrainRateFast(
    const StaticEdgeShearEntry& edgeShearGeometry, std::uint32_t firstCell, std::uint32_t secondCell,
    const core::Vector3Double* plateVelocityVectorsMetersPerSecond, const double* intactCellVorticityPerSecond,
    double normalStrainRatePerSecond) noexcept {
    if (edgeShearGeometry.isValid == 0U) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double velocityDifference = core::subtractVectors(
        plateVelocityVectorsMetersPerSecond[secondCell], plateVelocityVectorsMetersPerSecond[firstCell]);
    const double rawTangentialShearRate =
        core::computeDotProduct(velocityDifference, edgeShearGeometry.scaledEdgeTangentUnit);
    const double rigidSpinRate = (intactCellVorticityPerSecond[firstCell] + intactCellVorticityPerSecond[secondCell]) *
                                 edgeShearGeometry.inverseChordMidpointLength;
    // rawTangentialShearRate - rigidSpinRate already equals the symmetric off-diagonal shear strain rate eps_dot_nt
    // (0.5 * gamma_dot for simple shear, eps_dot for pure shear, exact 0 for rigid-body rotation on S^2).
    const double transformShearRate = std::abs(rawTangentialShearRate - rigidSpinRate);
    return std::sqrt(normalStrainRatePerSecond * normalStrainRatePerSecond + transformShearRate * transformShearRate);
}

// Evaluates the exact Killing-invariant edge-local strain rate second invariant across a single Voronoi edge (i, j)
// combining normal convergence/divergence and rigid-spin-corrected transform shear.
[[nodiscard]] double computeKillingInvariantEdgeStrainRatePerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
    std::span<const double> intactCellVorticityPerSecond, double normalStrainRatePerSecond) noexcept;

} // namespace derivean::simulation::columnTectonics
