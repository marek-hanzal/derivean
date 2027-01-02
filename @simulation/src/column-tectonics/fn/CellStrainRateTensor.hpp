#pragma once

#include "column-tectonics/schema/CellVelocityGradient2D.hpp"
#include "column-tectonics/schema/StaticEdgeShearEntry.hpp"
#include "column-tectonics/schema/StaticOrthographicCellStencil.hpp"
#include "column-tectonics/schema/StaticStrainRateGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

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

// Computes the intact-plate weighted 2D local velocity gradient tensor G_i = grad_s(v_i) in each cell's (East, North)
// tangent frame using precomputed unweighted stencils on intact cells and exact (1 - D_e)^2 + 1e-10 weighted least
// squares on damaged fault-adjacent cells. Exact antisymmetric spin matrix under rigid rotation on S^2 (< 1e-25).
void computeIntactWeightedCellVelocityGradientsPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<CellVelocityGradient2D>& cellVelocityGradientsPerSecondOutput, core::WorkQueue* workQueue = nullptr,
    const StaticStrainRateGeometry* cachedGeometry = nullptr);

// Computes the intact-plate weighted local surface spin (vorticity Omega_i = 0.5 * (d_E v_N - d_N v_E) = omega . r_i)
// on every Voronoi column using precomputed unweighted stencils on intact cells (uniform weight 1 + 1e-10 cancels
// identically in G^{-1} R) and exact (1 - D_e)^2 + 1e-10 weighted least squares on damaged fault-adjacent cells.
void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& cellVorticityPerSecondOutput, core::WorkQueue* workQueue = nullptr,
    const StaticStrainRateGeometry* cachedGeometry = nullptr);

// Fast cached Killing-invariant edge strain rate using exact symmetric shear tensor component:
//   eps_dot_nt = 0.5 * (d(v_t)/dn + d(v_n)/dt_intact)
// where d(v_t)/dn = (v_2 - v_1).t / (R * chord) is the cross-edge shear gradient and d(v_n)/dt_intact is projected
// from each endpoint's intact-plate velocity gradient G_i. Yields exact 0 (< 1e-25) for rigid-body rotation on S^2,
// exact 0.5 * gamma_dot for BOTH uniform continuum simple shear AND discrete rigid-plate damaged transform faults
// (eliminating the 2.0x overestimate when Omega_1 = Omega_2 = 0), and exact eps_dot for uniform pure shear.
[[nodiscard]] inline double computeKillingInvariantEdgeStrainRateFast(
    const StaticEdgeShearEntry& edgeShearGeometry, std::uint32_t firstCell, std::uint32_t secondCell,
    const core::Vector3Double* plateVelocityVectorsMetersPerSecond,
    const CellVelocityGradient2D* intactCellVelocityGradientsPerSecond, double normalStrainRatePerSecond) noexcept {
    if (edgeShearGeometry.isValid == 0U) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double velocityDifference = core::subtractVectors(
        plateVelocityVectorsMetersPerSecond[secondCell], plateVelocityVectorsMetersPerSecond[firstCell]);
    const double crossEdgeTangentialShearRate =
        core::computeDotProduct(velocityDifference, edgeShearGeometry.scaledEdgeTangentUnit);
    const auto& firstGradient = intactCellVelocityGradientsPerSecond[firstCell];
    const auto& secondGradient = intactCellVelocityGradientsPerSecond[secondCell];
    const double firstAlongEdgeNormalRate =
        edgeShearGeometry.firstNormalCrossProduct *
            (firstGradient.rateNorthNorthPerSecond - firstGradient.rateEastEastPerSecond) +
        edgeShearGeometry.firstNormalEastSquared * firstGradient.rateEastNorthPerSecond -
        edgeShearGeometry.firstNormalNorthSquared * firstGradient.rateNorthEastPerSecond;
    const double secondAlongEdgeNormalRate =
        edgeShearGeometry.secondNormalCrossProduct *
            (secondGradient.rateNorthNorthPerSecond - secondGradient.rateEastEastPerSecond) +
        edgeShearGeometry.secondNormalEastSquared * secondGradient.rateEastNorthPerSecond -
        edgeShearGeometry.secondNormalNorthSquared * secondGradient.rateNorthEastPerSecond;
    const double alongEdgeNormalRate =
        (firstAlongEdgeNormalRate + secondAlongEdgeNormalRate) * edgeShearGeometry.inverseChordMidpointLength;
    const double symmetricTransformShearRate = 0.5 * std::abs(crossEdgeTangentialShearRate + alongEdgeNormalRate);
    return std::sqrt(normalStrainRatePerSecond * normalStrainRatePerSecond +
                     symmetricTransformShearRate * symmetricTransformShearRate);
}

// Evaluates the exact Killing-invariant edge-local strain rate second invariant across a single Voronoi edge (i, j)
// combining normal convergence/divergence and exact symmetric transform shear.
[[nodiscard]] double computeKillingInvariantEdgeStrainRatePerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
    std::span<const CellVelocityGradient2D> intactCellVelocityGradientsPerSecond, double normalStrainRatePerSecond);

} // namespace derivean::simulation::columnTectonics
