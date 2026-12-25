#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

// Computes coastline-sealed triangle-averaged ocean edge volume fluxes Q_oc[e] = psi_tri[start] - psi_tri[end]
// (exact 0 on coastlines and sum s_{i,e} Q_oc[e] == 0 to machine precision) and Voronoi flux-moment upper-ocean
// velocities divided by H_eff = min(500 m, waterDepth).
inline void populateOceanEdgeFluxesAndVelocities(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 const VoronoiDualEdgeTopology& dualTopology,
                                                 std::span<const double> waterDepthMeters,
                                                 PlanetaryOceanCirculationField& fieldInOut,
                                                 core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    planetColumns::DeterministicChunkBuffer<double> chunkPeakStreamfunction(cellChunkCount, 0.0);
    double* peakPointer = chunkPeakStreamfunction.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localPeak = 0.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (fieldInOut.activeOceanMask[index] == 0U) {
                    fieldInOut.barotropicStreamfunctionCubicMetersPerSecond[index] = 0.0;
                } else {
                    localPeak =
                        std::max(localPeak, std::abs(fieldInOut.barotropicStreamfunctionCubicMetersPerSecond[index]));
                }
            }
            peakPointer[chunkIndex] = localPeak;
        });
    double peakStreamfunction = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        peakStreamfunction = std::max(peakStreamfunction, peakPointer[chunkIndex]);
    }
    fieldInOut.peakGyreTransportSverdrups = peakStreamfunction / sverdrupVolumeTransportCubicMetersPerSecond;

    const std::size_t triangleCount = grid.triangles.size();
    std::vector<double> triangleStreamfunction(triangleCount, 0.0);
    const std::size_t triangleChunkSize = planetColumns::chooseDeterministicColumnChunkSize(triangleCount);
    planetColumns::dispatchDeterministicChunks(
        triangleCount, triangleChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t triangleIndex = beginIndex; triangleIndex < endIndex; ++triangleIndex) {
                const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
                if (fieldInOut.activeOceanMask[vertices[0U]] != 0U && fieldInOut.activeOceanMask[vertices[1U]] != 0U &&
                    fieldInOut.activeOceanMask[vertices[2U]] != 0U) {
                    triangleStreamfunction[triangleIndex] =
                        (fieldInOut.barotropicStreamfunctionCubicMetersPerSecond[vertices[0U]] +
                         fieldInOut.barotropicStreamfunctionCubicMetersPerSecond[vertices[1U]] +
                         fieldInOut.barotropicStreamfunctionCubicMetersPerSecond[vertices[2U]]) /
                        3.0;
                }
            }
        });

    const std::size_t edgeCount = grid.edges.size();
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                const auto& dualEdge = dualTopology.edges[edgeIndex];
                fieldInOut.edgeVolumeFluxCubicMetersPerSecond[edgeIndex] =
                    triangleStreamfunction[dualEdge.counterClockwiseStartTriangleIndex] -
                    triangleStreamfunction[dualEdge.counterClockwiseEndTriangleIndex];
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (fieldInOut.activeOceanMask[index] == 0U) {
                    continue;
                }
                double transportEast = 0.0;
                double transportNorth = 0.0;
                reconstructCellTransportFromEdgeFluxes(grid, fieldInOut.edgeVolumeFluxCubicMetersPerSecond, index,
                                                       transportEast, transportNorth);
                const double effectiveDepthMeters =
                    std::min(oceanThermoclineReferenceDepthMeters, waterDepthMeters[index]);
                fieldInOut.oceanVelocityEastMetersPerSecond[index] = transportEast / effectiveDepthMeters;
                fieldInOut.oceanVelocityNorthMetersPerSecond[index] = transportNorth / effectiveDepthMeters;
            }
        });
}

// Evaluates Ekman (1905) surface transport U_Ek = (r_Ek * tau + tau x (f * n)) / (rho_w * (f^2 + r_Ek^2)),
// ocean-only edge Ekman flux (exact 0 on coastlines), exact zero-sum upwelling w_Ek = (1/A_i) sum s_{i,e} Q_Ek[e],
// and exact zero-sum diagnostic advective ocean heat convergence.
inline void evaluateOceanEkmanUpwellingAndHeatConvergence(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          const planetColumns::PlanetColumns& columns,
                                                          std::span<const core::Vector3Double> surfaceWindStressPascals,
                                                          double planetaryRotationRateRadiansPerSecond,
                                                          PlanetaryOceanCirculationField& fieldInOut,
                                                          core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double ekmanFriction =
        2.0 * std::abs(planetaryRotationRateRadiansPerSecond) * std::sin(ekmanEquatorialDampingLatitudeRadians);

    std::vector<core::Vector3Double> ekmanTransportSquareMetersPerSecond(cellCount, core::Vector3Double{});
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (fieldInOut.activeOceanMask[index] == 0U) {
                    continue;
                }
                const core::Vector3Double& normal = grid.cellDirections[index];
                const double coriolis =
                    2.0 * planetaryRotationRateRadiansPerSecond * std::clamp(normal.coordinateY, -1.0, 1.0);
                const double denominator = referenceSeawaterDensityKilogramsPerCubicMeter *
                                           (coriolis * coriolis + ekmanFriction * ekmanFriction);
                if (!(denominator > 1.0e-30)) {
                    continue;
                }
                const core::Vector3Double& stress = surfaceWindStressPascals[index];
                const core::Vector3Double coriolisNormal = core::scaleVector(normal, coriolis);
                const core::Vector3Double numerator = core::addVectors(
                    core::scaleVector(stress, ekmanFriction), core::computeCrossProduct(stress, coriolisNormal));
                ekmanTransportSquareMetersPerSecond[index] = core::scaleVector(numerator, 1.0 / denominator);
            }
        });

    std::vector<double> ekmanEdgeVolumeFlux(edgeCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                if (fieldInOut.activeOceanMask[edge.firstCellIndex] == 0U ||
                    fieldInOut.activeOceanMask[edge.secondCellIndex] == 0U) {
                    continue;
                }
                const double firstProjection = core::computeDotProduct(
                    ekmanTransportSquareMetersPerSecond[edge.firstCellIndex], edge.outwardTangentFromFirst);
                const double secondProjection = core::computeDotProduct(
                    ekmanTransportSquareMetersPerSecond[edge.secondCellIndex], edge.outwardTangentFromSecond);
                ekmanEdgeVolumeFlux[edgeIndex] =
                    0.5 * (firstProjection - secondProjection) * (edge.edgeArcRadians * planetRadiusMeters);
            }
        });

    constexpr double heatTransportPrefactor = referenceSeawaterDensityKilogramsPerCubicMeter *
                                              seawaterSpecificHeatCapacityJoulesPerKilogramKelvin *
                                              oceanEffectiveHeatTransportFraction;
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (fieldInOut.activeOceanMask[index] == 0U) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                double ekmanDivergenceVolumeRate = 0.0;
                double advectiveTemperatureFlux = 0.0;
                const double selfTemperature = columns.surfaceTemperatureKelvin[index];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                    ekmanDivergenceVolumeRate += sign * ekmanEdgeVolumeFlux[edgeIndex];
                    const double outwardBarotropicFlux =
                        sign * fieldInOut.edgeVolumeFluxCubicMetersPerSecond[edgeIndex];
                    if (outwardBarotropicFlux != 0.0) {
                        const auto& edge = grid.edges[edgeIndex];
                        const std::uint32_t neighborIndex =
                            (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                        const double donorTemperature = (outwardBarotropicFlux >= 0.0)
                                                            ? selfTemperature
                                                            : columns.surfaceTemperatureKelvin[neighborIndex];
                        advectiveTemperatureFlux += outwardBarotropicFlux * donorTemperature;
                    }
                }
                fieldInOut.ekmanUpwellingVelocityMetersPerSecond[index] = ekmanDivergenceVolumeRate / cellArea;
                fieldInOut.oceanHeatConvergenceWattsPerSquareMeter[index] =
                    -(heatTransportPrefactor / cellArea) * advectiveTemperatureFlux;
            }
        });
}

} // namespace derivean::simulation::columnClimate::detail
