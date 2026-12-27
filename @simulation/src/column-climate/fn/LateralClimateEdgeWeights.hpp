#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/fn/TopographicBarrierHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct LateralClimateEdgeTransportWeights {
    std::vector<double> atmosphericDiffusionWattsPerKelvin;
    std::vector<double> atmosphericAdvectionWattsPerKelvin;
    std::vector<double> oceanDiffusionWattsPerKelvin;
    std::vector<double> oceanAdvectionWattsPerKelvin;
};

inline void prepareLateralClimateEdgeTransportWeightsInto(
    const planetColumns::PlanetColumns& columns, const VoronoiDualEdgeTopology& dualTopology,
    const TwoDimensionalSurfaceWindField& surfaceWindField, const PlanetaryOceanCirculationField& oceanCirculationField,
    const LateralClimateSurfaceScan& surfaceScan, bool atmosphereActive, double specificHeatAirJoulesPerKilogramKelvin,
    LateralClimateEdgeTransportWeights& weights, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);

    weights.atmosphericDiffusionWattsPerKelvin.assign(edgeCount, 0.0);
    weights.atmosphericAdvectionWattsPerKelvin.assign(edgeCount, 0.0);
    weights.oceanDiffusionWattsPerKelvin.assign(edgeCount, 0.0);
    weights.oceanAdvectionWattsPerKelvin.assign(edgeCount, 0.0);

    const double surfacePressurePascals =
        atmosphereActive ? std::max(0.0, columns.atmosphere.surfacePressurePascals) : 0.0;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double meanMolarMass = columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0
                                     ? columns.atmosphere.meanMolarMassKilogramsPerMole
                                     : columnAtmosphere::earthReferenceAirMolarMassKilogramsPerMole;
    const double pressureBars = surfacePressurePascals / columnAtmosphere::standardAtmospherePascals;
    const double highPressureTaper =
        pressureBars > atmosphericHighPressureDiffusivityTransitionBars
            ? (1.0 / (1.0 + std::pow((pressureBars - atmosphericHighPressureDiffusivityTransitionBars) /
                                         atmosphericHighPressureDiffusivityScaleBars,
                                     2.0 / 3.0)))
            : 1.0;
    const double baseAtmosphericDiffusivityFactor =
        (surfacePressurePascals / gravity) * atmosphericBaroclinicEddyColumnMassFraction *
        atmosphericEddyThermalDiffusivitySquareMetersPerSecond * highPressureTaper;
    const double wetPlanetMoistureScale = math::evaluateSmoothStep(0.0, oceanWetnessLapseBlendUpperAreaFraction,
                                                                   surfaceScan.surfaceLiquidWaterAreaFraction);
    const double boilingCeilingKelvin =
        surfaceScan.boilingThresholdKelvin > 0.0
            ? std::min(surfaceScan.boilingThresholdKelvin, columnAtmosphere::waterCriticalPointTemperatureKelvin)
            : columnAtmosphere::waterCriticalPointTemperatureKelvin;
    constexpr double waterVaporGasConstant =
        material::universalGasConstantJoulesPerMoleKelvin / columnAtmosphere::waterMolarMassKilogramsPerMole;
    const double molarMassRatio = columnAtmosphere::waterMolarMassKilogramsPerMole / meanMolarMass;

    const bool uniformInsolationControl = columns.parameters.uniformInsolationControl;
    const bool atmosphericAdvectionActive =
        atmosphereActive && !uniformInsolationControl &&
        surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter > 0.0 &&
        surfaceWindField.atmosphericEdgeFluxCubicMetersPerSecond.size() == edgeCount;
    const double atmosphericAdvectiveHeatCapacity =
        atmosphericAdvectionActive
            ? (surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter * specificHeatAirJoulesPerKilogramKelvin *
               atmosphericBoundaryLayerThermalAdvectionFraction)
            : 0.0;
    const bool oceanActive = oceanCirculationField.hasActiveOceanCirculation &&
                             oceanCirculationField.activeOceanMask.size() == columns.columnCount();
    const bool oceanAdvectionActive = oceanActive && !uniformInsolationControl &&
                                      oceanCirculationField.edgeVolumeFluxCubicMetersPerSecond.size() == edgeCount;
    constexpr double oceanVolumetricHeatCapacity =
        referenceSeawaterDensityKilogramsPerCubicMeter * seawaterSpecificHeatCapacityJoulesPerKilogramKelvin;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t firstIndex = edge.firstCellIndex;
                const std::uint32_t secondIndex = edge.secondCellIndex;
                const double geometryFactor = dualTopology.edges[edgeIndex].edgeLengthOverCenterDistance;

                if (baseAtmosphericDiffusivityFactor > 0.0) {
                    double effectiveSpecificHeat = specificHeatAirJoulesPerKilogramKelvin;
                    if (wetPlanetMoistureScale > 0.0) {
                        const double edgeTemperature = 0.5 * (columns.surfaceTemperatureKelvin[firstIndex] +
                                                              columns.surfaceTemperatureKelvin[secondIndex]);
                        if (edgeTemperature > 50.0 && edgeTemperature < boilingCeilingKelvin) {
                            const double subBoilingGate =
                                1.0 - math::evaluateSmoothStep(std::max(200.0, boilingCeilingKelvin - 25.0),
                                                               boilingCeilingKelvin, edgeTemperature);
                            const double saturationPressure =
                                columnAtmosphere::computeWaterSaturationVaporPressurePascals(edgeTemperature);
                            if (std::isfinite(saturationPressure) && saturationPressure > 0.0 && subBoilingGate > 0.0) {
                                const bool firstWet = surfaceScan.waterDepthMeters[firstIndex] > 0.0;
                                const bool secondWet = surfaceScan.waterDepthMeters[secondIndex] > 0.0;
                                const double relativeHumidity =
                                    wetPlanetMoistureScale *
                                    (firstWet && secondWet
                                         ? atmosphericMoistHumidityOverOcean
                                         : ((firstWet || secondWet) ? atmosphericMoistHumidityOverCoast
                                                                    : atmosphericMoistHumidityOverLand));
                                const double saturationMixingRatio =
                                    molarMassRatio * std::min(saturationPressure / surfacePressurePascals, 0.5);
                                const double latentHeat =
                                    columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(
                                        edgeTemperature);
                                const double latentBoost = subBoilingGate * atmosphericWaterVaporScaleHeightRatio *
                                                           relativeHumidity *
                                                           (latentHeat * latentHeat * saturationMixingRatio) /
                                                           (specificHeatAirJoulesPerKilogramKelvin *
                                                            waterVaporGasConstant * edgeTemperature * edgeTemperature);
                                effectiveSpecificHeat *= std::min(atmosphericMoistLatentHeatEnhancementCap,
                                                                  1.0 + std::max(0.0, latentBoost));
                            }
                        }
                    }
                    weights.atmosphericDiffusionWattsPerKelvin[edgeIndex] =
                        baseAtmosphericDiffusivityFactor * effectiveSpecificHeat * geometryFactor *
                        evaluateThermalEdgeDiffusionScale(
                            dualTopology.edges[edgeIndex].baroclinicThermalEdgeDiffusivityScale,
                            surfaceScan.surfaceBoundaryHeightMeters[firstIndex],
                            surfaceScan.surfaceBoundaryHeightMeters[secondIndex], surfaceScan.seaLevelReferenceMeters,
                            uniformInsolationControl);
                }
                if (atmosphericAdvectionActive) {
                    weights.atmosphericAdvectionWattsPerKelvin[edgeIndex] =
                        atmosphericAdvectiveHeatCapacity *
                        surfaceWindField.atmosphericEdgeFluxCubicMetersPerSecond[edgeIndex];
                }
                if (oceanActive && oceanCirculationField.activeOceanMask[firstIndex] != 0U &&
                    oceanCirculationField.activeOceanMask[secondIndex] != 0U) {
                    const double effectiveDepthMeters =
                        std::min({oceanThermoclineReferenceDepthMeters, surfaceScan.waterDepthMeters[firstIndex],
                                  surfaceScan.waterDepthMeters[secondIndex]});
                    const double maximumIceFraction =
                        std::max(std::clamp(columns.surfaceIceFraction[firstIndex], 0.0, 1.0),
                                 std::clamp(columns.surfaceIceFraction[secondIndex], 0.0, 1.0));
                    weights.oceanDiffusionWattsPerKelvin[edgeIndex] =
                        oceanVolumetricHeatCapacity * effectiveDepthMeters *
                        oceanEddyThermalDiffusivitySquareMetersPerSecond * std::max(0.0, 1.0 - maximumIceFraction) *
                        geometryFactor;
                    if (oceanAdvectionActive) {
                        weights.oceanAdvectionWattsPerKelvin[edgeIndex] =
                            oceanVolumetricHeatCapacity * oceanThermoclineHeatTransportFraction *
                            oceanCirculationField.edgeVolumeFluxCubicMetersPerSecond[edgeIndex];
                    }
                }
            }
        });
}

// Assembles invariant advection-diffusion off-diagonal matrix entries and base transport diagonal once before the
// Newton loop so inner Newton iterations only refresh the local radiative/geothermal/upwelling diagonal and RHS.
inline void assembleInvariantLateralHeatMatrixRows(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   const LateralClimateEdgeTransportWeights& edgeWeights,
                                                   SparseVoronoiLinearSystem& newtonSystem,
                                                   std::vector<double>& baseTransportDiagonalOut,
                                                   std::size_t cellChunkSize, core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    newtonSystem.rows.resize(cellCount);
    baseTransportDiagonalOut.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                auto& row = newtonSystem.rows[index];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                row.neighborCount = neighborCount;
                double transportDiagonal = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t neighborIndex =
                        (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                    const double totalDiffusion = edgeWeights.atmosphericDiffusionWattsPerKelvin[edgeIndex] +
                                                  edgeWeights.oceanDiffusionWattsPerKelvin[edgeIndex];
                    const double outwardAtmosphericAdvection =
                        sign * edgeWeights.atmosphericAdvectionWattsPerKelvin[edgeIndex];
                    const double outwardOceanAdvection = sign * edgeWeights.oceanAdvectionWattsPerKelvin[edgeIndex];
                    transportDiagonal += totalDiffusion + std::max(0.0, outwardAtmosphericAdvection) +
                                         std::max(0.0, outwardOceanAdvection);
                    row.neighborCellIndices[slot] = neighborIndex;
                    row.offDiagonalWeights[slot] = -totalDiffusion + std::min(0.0, outwardAtmosphericAdvection) +
                                                   std::min(0.0, outwardOceanAdvection);
                }
                baseTransportDiagonalOut[index] = transportDiagonal;
            }
        });
}

inline void evaluateEdgeHeatFluxPair(const world::voronoiSphere::VoronoiSphereEdge& edge,
                                     const LateralClimateEdgeTransportWeights& weights, std::size_t edgeIndex,
                                     const double* potentialTemperature, const double* lapseCooling,
                                     double& atmosphericFluxWattsOut, double& oceanFluxWattsOut) noexcept {
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    const std::uint32_t firstIndex = edge.firstCellIndex;
    const std::uint32_t secondIndex = edge.secondCellIndex;

    const double firstPotential = potentialTemperature[firstIndex];
    const double secondPotential = potentialTemperature[secondIndex];
    const double atmosphericAdvection = weights.atmosphericAdvectionWattsPerKelvin[edgeIndex];
    const double atmosphericUpwind = (atmosphericAdvection >= 0.0) ? firstPotential : secondPotential;
    atmosphericFluxWattsOut =
        weights.atmosphericDiffusionWattsPerKelvin[edgeIndex] * (firstPotential - secondPotential) +
        atmosphericAdvection * atmosphericUpwind;

    const double oceanDiffusion = weights.oceanDiffusionWattsPerKelvin[edgeIndex];
    const double oceanAdvection = weights.oceanAdvectionWattsPerKelvin[edgeIndex];
    oceanFluxWattsOut = 0.0;
    if (oceanDiffusion != 0.0 || oceanAdvection != 0.0) {
        const double firstTemperature = std::max(cosmicBackground, firstPotential - lapseCooling[firstIndex]);
        const double secondTemperature = std::max(cosmicBackground, secondPotential - lapseCooling[secondIndex]);
        oceanFluxWattsOut = oceanDiffusion * (firstTemperature - secondTemperature) +
                            oceanAdvection * ((oceanAdvection >= 0.0) ? firstTemperature : secondTemperature);
    }
}

inline void populateAllEdgeHeatFluxes(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      const LateralClimateEdgeTransportWeights& edgeWeights,
                                      const std::vector<double>& potentialTemperatureKelvin,
                                      const std::vector<double>& elevationLapseCoolingKelvin,
                                      std::vector<double>& atmosphericEdgeFluxOut,
                                      std::vector<double>& oceanEdgeFluxOut, core::WorkQueue* workQueue) {
    planetColumns::dispatchDeterministicChunks(
        grid.edges.size(), planetColumns::chooseDeterministicEdgeChunkSize(grid.edges.size()), workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                evaluateEdgeHeatFluxPair(grid.edges[edgeIndex], edgeWeights, edgeIndex,
                                         potentialTemperatureKelvin.data(), elevationLapseCoolingKelvin.data(),
                                         atmosphericEdgeFluxOut[edgeIndex], oceanEdgeFluxOut[edgeIndex]);
            }
        });
}

} // namespace derivean::simulation::columnClimate::detail
