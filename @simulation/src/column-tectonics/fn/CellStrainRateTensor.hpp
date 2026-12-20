#pragma once

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

namespace detail {

struct OrthographicVelocityGradient {
    bool isValid = false;
    double rateEastEast = 0.0;
    double rateEastNorth = 0.0;
    double rateNorthEast = 0.0;
    double rateNorthNorth = 0.0;
};

// Solves the Killing-invariant orthographic tangent least-squares gradient of (v_j - cos(theta) * v_i) against
// x'_j = R * (r_j - cos(theta) * r_i) on column cellIndex. When edgeDamage is non-empty, weights each incident edge by
// (1 - D_e)^2 + 1e-4 so broken faults do not contaminate rigid-spin estimates of intact plate interiors.
[[nodiscard]] inline OrthographicVelocityGradient evaluateOrthographicVelocityGradient(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t cellIndex, double radiusMeters,
    std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond, std::span<const double> edgeDamage,
    double minimumDeterminant) noexcept {
    const auto& normalSelf = grid.cellDirections[cellIndex];
    const auto& east = grid.cellEastTangents[cellIndex];
    const auto& north = grid.cellNorthTangents[cellIndex];
    const auto& velocitySelf = plateVelocity3dMetersPerSecond[cellIndex];
    const double selfEast = core::computeDotProduct(velocitySelf, east);
    const double selfNorth = core::computeDotProduct(velocitySelf, north);

    double gramEastEast = 0.0;
    double gramEastNorth = 0.0;
    double gramNorthNorth = 0.0;
    double rightEastEast = 0.0;
    double rightEastNorth = 0.0;
    double rightNorthEast = 0.0;
    double rightNorthNorth = 0.0;

    const bool useIntactWeights = !edgeDamage.empty();
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
        double weight = 1.0;
        if (useIntactWeights) {
            const double intactFraction = std::clamp(1.0 - edgeDamage[edgeIndex], 0.0, 1.0);
            weight = intactFraction * intactFraction + 1.0e-4;
        }
        const auto& normalNeighbor = grid.cellDirections[neighborIndex];
        const auto& velocityNeighbor = plateVelocity3dMetersPerSecond[neighborIndex];
        const double cosineAngle = core::computeDotProduct(normalSelf, normalNeighbor);

        const double displacementEast = radiusMeters * core::computeDotProduct(normalNeighbor, east);
        const double displacementNorth = radiusMeters * core::computeDotProduct(normalNeighbor, north);
        const double deltaVelocityEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
        const double deltaVelocityNorth = core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;

        gramEastEast += weight * displacementEast * displacementEast;
        gramEastNorth += weight * displacementEast * displacementNorth;
        gramNorthNorth += weight * displacementNorth * displacementNorth;

        rightEastEast += weight * deltaVelocityEast * displacementEast;
        rightEastNorth += weight * deltaVelocityEast * displacementNorth;
        rightNorthEast += weight * deltaVelocityNorth * displacementEast;
        rightNorthNorth += weight * deltaVelocityNorth * displacementNorth;
    }

    const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
    if (!(determinant > minimumDeterminant)) {
        return {};
    }
    const double inverseDeterminant = 1.0 / determinant;
    return OrthographicVelocityGradient{
        .isValid = true,
        .rateEastEast = (gramNorthNorth * rightEastEast - gramEastNorth * rightEastNorth) * inverseDeterminant,
        .rateEastNorth = (gramEastEast * rightEastNorth - gramEastNorth * rightEastEast) * inverseDeterminant,
        .rateNorthEast = (gramNorthNorth * rightNorthEast - gramEastNorth * rightNorthNorth) * inverseDeterminant,
        .rateNorthNorth = (gramEastEast * rightNorthNorth - gramEastNorth * rightNorthEast) * inverseDeterminant,
    };
}

} // namespace detail

// Computes the rotationally isotropic, exact Killing-invariant 2D symmetric surface strain-rate second invariant
// eps_dot_II on every Voronoi column using an orthographic tangent least-squares gradient of (v_j - cos(theta) * v_i)
// against x'_j = R * (r_j - cos(theta) * r_i). For any rigid-body rotation v = omega x (R * r) on S^2 at any mesh
// coarseness, v_j - cos(theta) * v_i == omega x x'_j is identically antisymmetric in T_x S^2, yielding exact zero
// symmetric strain rate to floating-point machine precision while detecting convergence, divergence, and transform
// shear.
inline void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
                                                 std::vector<double>& outCellStrainRatePerSecond,
                                                 core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellStrainRatePerSecond.assign(cellCount, 0.0);
    const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const std::span<const double> unweightedEdges{};

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto gradient = detail::evaluateOrthographicVelocityGradient(
                    grid, cellIndex, radiusMeters, plateVelocity3dMetersPerSecond, unweightedEdges, 1.0e-12);
                if (!gradient.isValid) {
                    continue;
                }
                const double rateShear = 0.5 * (gradient.rateEastNorth + gradient.rateNorthEast);
                outCellStrainRatePerSecond[cellIndex] =
                    std::sqrt(0.5 * (gradient.rateEastEast * gradient.rateEastEast +
                                     gradient.rateNorthNorth * gradient.rateNorthNorth + 2.0 * rateShear * rateShear));
            }
        });
}

// Computes the intact-plate weighted local surface spin (vorticity Omega_i = 0.5 * (d_E v_N - d_N v_E) = omega . r_i)
// on every Voronoi column using the exact same Killing-invariant orthographic tangent least-squares gradient weighted
// by (1 - D_e)^2 + 1e-4 so already-broken plate-boundary faults cannot contaminate the rigid spin estimate of intact
// plate interiors. Under any rigid-body rotation v = omega x (R * r) on S^2, Omega_i == omega . r_i to machine
// precision regardless of damage weights.
inline void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& outCellVorticityPerSecond, core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellVorticityPerSecond.assign(cellCount, 0.0);
    const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto gradient = detail::evaluateOrthographicVelocityGradient(
                    grid, cellIndex, radiusMeters, plateVelocity3dMetersPerSecond, edgeDamage, 1.0e-18);
                if (!gradient.isValid) {
                    continue;
                }
                outCellVorticityPerSecond[cellIndex] = 0.5 * (gradient.rateNorthEast - gradient.rateEastNorth);
            }
        });
}

// Evaluates the exact Killing-invariant edge-local strain rate second invariant across a single Voronoi edge (i, j)
// combining normal convergence/divergence and rigid-spin-corrected transform shear (identically zero under any rigid
// rotation on S^2, with zero stress leakage from neighboring fractured faults onto adjacent intact plate interiors).
[[nodiscard]] inline double computeKillingInvariantEdgeStrainRatePerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
    std::span<const double> intactCellVorticityPerSecond, double normalStrainRatePerSecond) noexcept {
    const auto& edge = grid.edges[edgeIndex];
    const std::uint32_t firstCell = edge.firstCellIndex;
    const std::uint32_t secondCell = edge.secondCellIndex;
    const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    const core::Vector3Double chordVector =
        core::subtractVectors(grid.cellDirections[secondCell], grid.cellDirections[firstCell]);
    const double chordLength = core::computeVectorLength(chordVector);
    if (!(chordLength > 1.0e-12)) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double chordMidpointSum =
        core::addVectors(grid.cellDirections[firstCell], grid.cellDirections[secondCell]);
    const double chordMidpointLength = core::computeVectorLength(chordMidpointSum);
    if (!(chordMidpointLength > 1.0e-12)) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double chordMidpointUnit = core::scaleVector(chordMidpointSum, 1.0 / chordMidpointLength);
    const core::Vector3Double edgeTangentRaw = core::computeCrossProduct(chordMidpointUnit, chordVector);
    const double edgeTangentLength = core::computeVectorLength(edgeTangentRaw);
    if (!(edgeTangentLength > 1.0e-12)) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double edgeTangentUnit = core::scaleVector(edgeTangentRaw, 1.0 / edgeTangentLength);
    const core::Vector3Double velocityDifference =
        core::subtractVectors(plateVelocity3dMetersPerSecond[secondCell], plateVelocity3dMetersPerSecond[firstCell]);
    const double rawTangentialShearRate =
        core::computeDotProduct(velocityDifference, edgeTangentUnit) / (radiusMeters * chordLength);
    const double rigidSpinRate =
        (intactCellVorticityPerSecond[firstCell] + intactCellVorticityPerSecond[secondCell]) / chordMidpointLength;
    const double transformShearRate = std::abs(rawTangentialShearRate - rigidSpinRate);
    return std::hypot(normalStrainRatePerSecond, 0.5 * transformShearRate);
}

} // namespace derivean::simulation::columnTectonics
