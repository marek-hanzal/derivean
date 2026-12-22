// Cohesive Killing-invariant spherical surface strain-rate & intact-weighted vorticity stencils (337 lines):
// caches static orthographic least-squares Gram inverses and edge-tangent shear projectors once per VoronoiSphereGrid
// so intact plate interiors evaluate exact rigid-spin vorticity and edge transform shear with zero trig, zero sqrt,
// and zero per-pass 2x2 matrix inversion while preserving machine-precision Killing invariance on S^2.
#pragma once

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Precomputed per-cell orthographic tangent least-squares geometry and unweighted linear gradient weights.
struct StaticOrthographicCellStencil {
    std::array<std::uint32_t, 6U> edgeIndices{};
    std::array<std::uint32_t, 6U> neighborIndices{};
    std::array<double, 6U> cosineAngles{};
    std::array<double, 6U> displacementEast{};
    std::array<double, 6U> displacementNorth{};
    // Precomputed linear gradient weights for uniform-weight intact cells:
    //   d_E f = sum_s (df_s * weightEast[s]), d_N f = sum_s (df_s * weightNorth[s]).
    std::array<double, 6U> unweightedGradientWeightEast{};
    std::array<double, 6U> unweightedGradientWeightNorth{};
    std::uint8_t neighborCount = 0U;
    std::uint8_t unweightedValid = 0U;
};

// Precomputed per-edge Killing-invariant transform-shear geometry (eliminates 3 sqrt + cross product per edge/pass).
struct StaticEdgeShearEntry {
    core::Vector3Double scaledEdgeTangentUnit{}; // edgeTangentUnit / (R * chordLength) [1/m]
    double inverseChordMidpointLength = 0.0;     // 1 / |r_1 + r_2| [dimensionless]
    std::uint8_t isValid = 0U;
};

struct StaticStrainRateGeometry {
    std::vector<StaticOrthographicCellStencil> cellStencils;
    std::vector<StaticEdgeShearEntry> edgeShearEntries;
};

// Thread-safe immutable cache of static orthographic strain/vorticity stencils keyed on VoronoiSphereGrid topology.
[[nodiscard]] inline std::shared_ptr<const StaticStrainRateGeometry> acquireStaticStrainRateGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<StaticStrainRateGeometry>(grid, [&]() {
        auto geometry = std::make_shared<StaticStrainRateGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t edgeCount = grid.edges.size();
        const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);
        geometry->cellStencils.resize(cellCount);
        geometry->edgeShearEntries.resize(edgeCount);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& stencil = geometry->cellStencils[cellIndex];
            const auto& normalSelf = grid.cellDirections[cellIndex];
            const auto& east = grid.cellEastTangents[cellIndex];
            const auto& north = grid.cellNorthTangents[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            stencil.neighborCount = neighborCount;

            double gramEastEast = 0.0;
            double gramEastNorth = 0.0;
            double gramNorthNorth = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& normalNeighbor = grid.cellDirections[neighborIndex];
                const double cosineAngle = core::computeDotProduct(normalSelf, normalNeighbor);
                const double displacementEast = radiusMeters * core::computeDotProduct(normalNeighbor, east);
                const double displacementNorth = radiusMeters * core::computeDotProduct(normalNeighbor, north);
                stencil.edgeIndices[slot] = edgeIndex;
                stencil.neighborIndices[slot] = neighborIndex;
                stencil.cosineAngles[slot] = cosineAngle;
                stencil.displacementEast[slot] = displacementEast;
                stencil.displacementNorth[slot] = displacementNorth;
                gramEastEast += displacementEast * displacementEast;
                gramEastNorth += displacementEast * displacementNorth;
                gramNorthNorth += displacementNorth * displacementNorth;
            }
            const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
            if (determinant > 1.0e-12) {
                stencil.unweightedValid = 1U;
                const double inverseDeterminant = 1.0 / determinant;
                const double inverseGramEastEast = gramNorthNorth * inverseDeterminant;
                const double inverseGramEastNorth = -gramEastNorth * inverseDeterminant;
                const double inverseGramNorthNorth = gramEastEast * inverseDeterminant;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double displacementEastMeters = stencil.displacementEast[slot];
                    const double displacementNorthMeters = stencil.displacementNorth[slot];
                    stencil.unweightedGradientWeightEast[slot] =
                        inverseGramEastEast * displacementEastMeters + inverseGramEastNorth * displacementNorthMeters;
                    stencil.unweightedGradientWeightNorth[slot] =
                        inverseGramEastNorth * displacementEastMeters + inverseGramNorthNorth * displacementNorthMeters;
                }
            }
        }

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const core::Vector3Double chordVector = core::subtractVectors(grid.cellDirections[edge.secondCellIndex],
                                                                          grid.cellDirections[edge.firstCellIndex]);
            const double chordLength = core::computeVectorLength(chordVector);
            if (!(chordLength > 1.0e-12)) {
                continue;
            }
            const core::Vector3Double chordMidpointSum =
                core::addVectors(grid.cellDirections[edge.firstCellIndex], grid.cellDirections[edge.secondCellIndex]);
            const double chordMidpointLength = core::computeVectorLength(chordMidpointSum);
            if (!(chordMidpointLength > 1.0e-12)) {
                continue;
            }
            const core::Vector3Double chordMidpointUnit =
                core::scaleVector(chordMidpointSum, 1.0 / chordMidpointLength);
            const core::Vector3Double edgeTangentRaw = core::computeCrossProduct(chordMidpointUnit, chordVector);
            const double edgeTangentLength = core::computeVectorLength(edgeTangentRaw);
            if (!(edgeTangentLength > 1.0e-12)) {
                continue;
            }
            const double inverseTangentialScale = 1.0 / (edgeTangentLength * radiusMeters * chordLength);
            geometry->edgeShearEntries[edgeIndex] = StaticEdgeShearEntry{
                .scaledEdgeTangentUnit = core::scaleVector(edgeTangentRaw, inverseTangentialScale),
                .inverseChordMidpointLength = 1.0 / chordMidpointLength,
                .isValid = 1U,
            };
        }

        return geometry;
    });
}

// Computes the rotationally isotropic, exact Killing-invariant 2D symmetric surface strain-rate second invariant
// eps_dot_II on every Voronoi column using the cached orthographic tangent least-squares stencil.
inline void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
                                                 std::vector<double>& outCellStrainRatePerSecond,
                                                 core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellStrainRatePerSecond.assign(cellCount, 0.0);
    const auto geometry = acquireStaticStrainRateGeometry(grid);
    const auto* stencils = geometry->cellStencils.data();
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* velocities = plateVelocity3dMetersPerSecond.data();
    double* strainRateOut = outCellStrainRatePerSecond.data();
    const std::size_t chunkSize = (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& stencil = stencils[cellIndex];
                if (stencil.unweightedValid == 0U) {
                    continue;
                }
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto& velocitySelf = velocities[cellIndex];
                const double selfEast = core::computeDotProduct(velocitySelf, east);
                const double selfNorth = core::computeDotProduct(velocitySelf, north);

                double rateEastEast = 0.0;
                double rateEastNorth = 0.0;
                double rateNorthEast = 0.0;
                double rateNorthNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < stencil.neighborCount; ++slot) {
                    const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                    const double cosineAngle = stencil.cosineAngles[slot];
                    const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                    const double deltaNorth =
                        core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                    const double weightEast = stencil.unweightedGradientWeightEast[slot];
                    const double weightNorth = stencil.unweightedGradientWeightNorth[slot];
                    rateEastEast += deltaEast * weightEast;
                    rateEastNorth += deltaEast * weightNorth;
                    rateNorthEast += deltaNorth * weightEast;
                    rateNorthNorth += deltaNorth * weightNorth;
                }
                const double rateShear = 0.5 * (rateEastNorth + rateNorthEast);
                strainRateOut[cellIndex] =
                    std::sqrt(0.5 * (rateEastEast * rateEastEast + rateNorthNorth * rateNorthNorth +
                                     2.0 * rateShear * rateShear));
            }
        });
}

// Computes the intact-plate weighted local surface spin (vorticity Omega_i = 0.5 * (d_E v_N - d_N v_E) = omega . r_i)
// on every Voronoi column using precomputed unweighted stencils on intact cells (uniform weight 1 + 1e-4 cancels
// identically in G^{-1} R) and exact (1 - D_e)^2 + 1e-4 weighted least squares on damaged fault-adjacent cells.
inline void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& outCellVorticityPerSecond, core::WorkQueue* workQueue = nullptr,
    const StaticStrainRateGeometry* cachedGeometry = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellVorticityPerSecond.resize(cellCount);
    std::shared_ptr<const StaticStrainRateGeometry> ownedGeometry;
    if (cachedGeometry == nullptr) {
        ownedGeometry = acquireStaticStrainRateGeometry(grid);
        cachedGeometry = ownedGeometry.get();
    }
    const auto* stencils = cachedGeometry->cellStencils.data();
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* velocities = plateVelocity3dMetersPerSecond.data();
    const double* damageData = edgeDamage.empty() ? nullptr : edgeDamage.data();
    double* vorticityOut = outCellVorticityPerSecond.data();
    const std::size_t chunkSize = (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& stencil = stencils[cellIndex];
                const std::uint8_t neighborCount = stencil.neighborCount;
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto& velocitySelf = velocities[cellIndex];
                const double selfEast = core::computeDotProduct(velocitySelf, east);
                const double selfNorth = core::computeDotProduct(velocitySelf, north);

                bool anyDamagedIncidentEdge = false;
                if (damageData != nullptr) {
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        if (damageData[stencil.edgeIndices[slot]] > 0.0) {
                            anyDamagedIncidentEdge = true;
                            break;
                        }
                    }
                }

                if (!anyDamagedIncidentEdge) {
                    if (stencil.unweightedValid == 0U) {
                        vorticityOut[cellIndex] = 0.0;
                        continue;
                    }
                    double vorticityAccumulator = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                        const double cosineAngle = stencil.cosineAngles[slot];
                        const double deltaEast =
                            core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                        const double deltaNorth =
                            core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                        vorticityAccumulator += deltaNorth * stencil.unweightedGradientWeightEast[slot] -
                                                deltaEast * stencil.unweightedGradientWeightNorth[slot];
                    }
                    vorticityOut[cellIndex] = 0.5 * vorticityAccumulator;
                    continue;
                }

                double gramEastEast = 0.0;
                double gramEastNorth = 0.0;
                double gramNorthNorth = 0.0;
                double rightEastEast = 0.0;
                double rightEastNorth = 0.0;
                double rightNorthEast = 0.0;
                double rightNorthNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double intactFraction = std::clamp(1.0 - damageData[stencil.edgeIndices[slot]], 0.0, 1.0);
                    const double weight = intactFraction * intactFraction + 1.0e-4;
                    const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                    const double cosineAngle = stencil.cosineAngles[slot];
                    const double displacementEast = stencil.displacementEast[slot];
                    const double displacementNorth = stencil.displacementNorth[slot];
                    const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                    const double deltaNorth =
                        core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                    const double weightedEast = weight * displacementEast;
                    const double weightedNorth = weight * displacementNorth;
                    gramEastEast += weightedEast * displacementEast;
                    gramEastNorth += weightedEast * displacementNorth;
                    gramNorthNorth += weightedNorth * displacementNorth;
                    rightEastEast += deltaEast * weightedEast;
                    rightEastNorth += deltaEast * weightedNorth;
                    rightNorthEast += deltaNorth * weightedEast;
                    rightNorthNorth += deltaNorth * weightedNorth;
                }
                const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
                if (!(determinant > 1.0e-18)) {
                    vorticityOut[cellIndex] = 0.0;
                    continue;
                }
                const double inverseDeterminant = 1.0 / determinant;
                const double rateNorthEast =
                    (gramNorthNorth * rightNorthEast - gramEastNorth * rightNorthNorth) * inverseDeterminant;
                const double rateEastNorth =
                    (gramEastEast * rightEastNorth - gramEastNorth * rightEastEast) * inverseDeterminant;
                vorticityOut[cellIndex] = 0.5 * (rateNorthEast - rateEastNorth);
            }
        });
}

// Fast cached Killing-invariant edge strain rate using precomputed StaticEdgeShearEntry (zero trig/cross/div).
[[nodiscard]] inline double computeKillingInvariantEdgeStrainRateFast(
    const StaticEdgeShearEntry& edgeShearGeometry, std::uint32_t firstCell, std::uint32_t secondCell,
    const core::Vector3Double* plateVelocity3dMetersPerSecond, const double* intactCellVorticityPerSecond,
    double normalStrainRatePerSecond) noexcept {
    if (edgeShearGeometry.isValid == 0U) {
        return normalStrainRatePerSecond;
    }
    const core::Vector3Double velocityDifference =
        core::subtractVectors(plateVelocity3dMetersPerSecond[secondCell], plateVelocity3dMetersPerSecond[firstCell]);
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
[[nodiscard]] inline double computeKillingInvariantEdgeStrainRatePerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
    std::span<const double> intactCellVorticityPerSecond, double normalStrainRatePerSecond) noexcept {
    const auto geometry = acquireStaticStrainRateGeometry(grid);
    const auto& edge = grid.edges[edgeIndex];
    return computeKillingInvariantEdgeStrainRateFast(geometry->edgeShearEntries[edgeIndex], edge.firstCellIndex,
                                                     edge.secondCellIndex, plateVelocity3dMetersPerSecond.data(),
                                                     intactCellVorticityPerSecond.data(), normalStrainRatePerSecond);
}

} // namespace derivean::simulation::columnTectonics
