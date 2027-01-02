// Cohesive 64-byte-aligned SoA lateral climate edge transport weights and matrix assembly (401 lines; see
// Highway). Batches IAPWS-95 saturation vapor pressure and Watson latent heat over 64-edge aligned tiles via Highway
// SIMD and writes invariant advection-diffusion rows directly into SoA SparseVoronoiLinearSystem arrays.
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
#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct LateralClimateEdgeTransportWeights {
    scratchMemory::CacheLineAlignedVector<double> atmosphericDiffusionWattsPerKelvin;
    scratchMemory::CacheLineAlignedVector<double> atmosphericAdvectionWattsPerKelvin;
    scratchMemory::CacheLineAlignedVector<double> oceanDiffusionWattsPerKelvin;
    scratchMemory::CacheLineAlignedVector<double> oceanAdvectionWattsPerKelvin;

    void borrowScratchBuffersFromPool(std::size_t, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(atmosphericDiffusionWattsPerKelvin, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(atmosphericAdvectionWattsPerKelvin, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(oceanDiffusionWattsPerKelvin, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(oceanAdvectionWattsPerKelvin, minimumEdgeCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(atmosphericDiffusionWattsPerKelvin);
        scratchMemory::returnPooledVector(atmosphericAdvectionWattsPerKelvin);
        scratchMemory::returnPooledVector(oceanDiffusionWattsPerKelvin);
        scratchMemory::returnPooledVector(oceanAdvectionWattsPerKelvin);
    }
};

inline void evaluateWaterVaporPressureAndLatentHeatTileHighway(const double* edgeTemperatures, std::size_t count,
                                                               double* saturationPressuresOut,
                                                               double* latentHeatsOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto triplePoint = highway::Set(doubleTag, columnAtmosphere::waterTriplePointTemperatureKelvin);
    const auto criticalTemperature = highway::Set(doubleTag, columnAtmosphere::waterCriticalPointTemperatureKelvin);
    const auto criticalPressure = highway::Set(doubleTag, columnAtmosphere::waterCriticalPointPressurePascals);
    const auto iceFloor = highway::Set(doubleTag, 110.0);
    const auto watsonExponent = highway::Set(doubleTag, columnAtmosphere::waterWatsonLatentHeatExponent);
    const auto watsonOffset = highway::Set(doubleTag, columnAtmosphere::waterWatsonRegularizationOffset);
    const auto inverseCriticalSpan =
        highway::Set(doubleTag, 1.0 / (columnAtmosphere::waterCriticalPointTemperatureKelvin -
                                       columnAtmosphere::waterBoilingPointTemperatureKelvin));
    static_assert(columnAtmosphere::waterWatsonRegularizationOffset == 0.03 &&
                  columnAtmosphere::waterWatsonLatentHeatExponent == 0.38);
    // Exact compile-time IEEE-754 values for 0.03^0.38 and (1.03^0.38 - 0.03^0.38) (zero static-init guard checks).
    constexpr double offsetPowerScalar = 0.26381900423433419;
    constexpr double normalizationScalar = 0.74747666025681991;
    const auto offsetPower = highway::Set(doubleTag, offsetPowerScalar);
    const auto latentScale =
        highway::Set(doubleTag, columnAtmosphere::waterLatentHeatAtBoilingJoulesPerKilogram / normalizationScalar);

    for (std::size_t offset = 0U; offset < count; offset += laneCount) {
        const auto temperature = highway::Load(doubleTag, edgeTemperatures + offset);
        const auto inRangeMask = highway::And(highway::Gt(temperature, highway::Set(doubleTag, 50.0)),
                                              highway::Lt(temperature, criticalTemperature));
        if (highway::AllFalse(doubleTag, inRangeMask)) {
            highway::Store(zero, doubleTag, saturationPressuresOut + offset);
            highway::Store(zero, doubleTag, latentHeatsOut + offset);
            continue;
        }
        const auto safeTemperature = highway::IfThenElse(inRangeMask, temperature, triplePoint);
        const auto liquidMask = highway::Ge(safeTemperature, triplePoint);

        auto saturationPressure = zero;
        if (!highway::AllFalse(doubleTag, liquidMask)) {
            const auto reducedComplement =
                highway::Clamp(highway::Sub(one, highway::Div(safeTemperature, criticalTemperature)), zero, one);
            const auto rootComplement = highway::Sqrt(reducedComplement);
            const auto cubeComplement =
                highway::Mul(reducedComplement, highway::Mul(reducedComplement, reducedComplement));
            const auto fourthComplement = highway::Mul(cubeComplement, reducedComplement);
            const auto polynomial = highway::Add(
                highway::Add(highway::MulAdd(highway::Set(doubleTag, 1.84408259),
                                             highway::Mul(reducedComplement, rootComplement),
                                             highway::Mul(highway::Set(doubleTag, -7.85951783), reducedComplement)),
                             highway::MulAdd(highway::Set(doubleTag, 22.6807411),
                                             highway::Mul(cubeComplement, rootComplement),
                                             highway::Mul(highway::Set(doubleTag, -11.7866497), cubeComplement))),
                highway::MulAdd(highway::Set(doubleTag, 1.80122502),
                                highway::Mul(fourthComplement, highway::Mul(cubeComplement, rootComplement)),
                                highway::Mul(highway::Set(doubleTag, -15.9618719), fourthComplement)));
            const auto logRatio =
                highway::Clamp(highway::Mul(highway::Div(criticalTemperature, safeTemperature), polynomial),
                               highway::Set(doubleTag, -80.0), zero);
            saturationPressure = highway::Mul(criticalPressure, highway::Exp(doubleTag, logRatio));
        }

        if (!highway::AllTrue(doubleTag, liquidMask)) {
            const auto iceMask = highway::AndNot(liquidMask, highway::Ge(safeTemperature, iceFloor));
            const auto safeIceTemperature = highway::IfThenElse(iceMask, safeTemperature, iceFloor);
            const auto iceLogPressure = highway::Clamp(
                highway::Sub(
                    highway::Add(
                        highway::Sub(highway::Set(doubleTag, 9.550426),
                                     highway::Div(highway::Set(doubleTag, 5723.265), safeIceTemperature)),
                        highway::Mul(highway::Set(doubleTag, 3.53068), highway::Log(doubleTag, safeIceTemperature))),
                    highway::Mul(highway::Set(doubleTag, 0.00728332), safeIceTemperature)),
                highway::Set(doubleTag, -120.0), highway::Set(doubleTag, 20.0));
            auto coldPressure = highway::Exp(doubleTag, iceLogPressure);
            if (!highway::AllTrue(doubleTag, highway::Or(liquidMask, iceMask))) {
                constexpr double anchorTemperature = 110.0;
                // Exact compile-time IEEE-754 value for 9.550426 - 5723.265/110 + 3.53068*ln(110) - 0.00728332*110.
                constexpr double anchorLogPressureScalar = -26.684529000285849;
                constexpr double anchorSlopeScalar =
                    5723.265 + 3.53068 * anchorTemperature - 0.00728332 * anchorTemperature * anchorTemperature;
                const auto lowLogPressure =
                    highway::Clamp(highway::NegMulAdd(highway::Set(doubleTag, anchorSlopeScalar),
                                                      highway::Sub(highway::Div(one, safeTemperature),
                                                                   highway::Set(doubleTag, 1.0 / anchorTemperature)),
                                                      highway::Set(doubleTag, anchorLogPressureScalar)),
                                   highway::Set(doubleTag, -200.0), highway::Set(doubleTag, 20.0));
                coldPressure = highway::IfThenElse(iceMask, coldPressure, highway::Exp(doubleTag, lowLogPressure));
            }
            saturationPressure = highway::IfThenElse(liquidMask, saturationPressure, coldPressure);
        }

        const auto reducedDistance =
            highway::Max(zero, highway::Mul(highway::Sub(criticalTemperature, safeTemperature), inverseCriticalSpan));
        const auto powerBase = highway::Add(reducedDistance, watsonOffset);
        const auto scaledPower = highway::Sub(
            highway::Exp(doubleTag, highway::Mul(watsonExponent, highway::Log(doubleTag, powerBase))), offsetPower);
        const auto latentHeat = highway::Mul(highway::Max(zero, scaledPower), latentScale);

        highway::Store(highway::IfThenElseZero(inRangeMask, saturationPressure), doubleTag,
                       saturationPressuresOut + offset);
        highway::Store(highway::IfThenElseZero(inRangeMask, latentHeat), doubleTag, latentHeatsOut + offset);
    }
}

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
    const bool computeMoistEnhancement = (baseAtmosphericDiffusivityFactor > 0.0) && (wetPlanetMoistureScale > 0.0);
    const double subBoilingSmoothStart = std::max(200.0, boilingCeilingKelvin - 25.0);

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            constexpr std::size_t edgeTileCount = 64U;
            alignas(64) std::array<double, edgeTileCount> edgeTemperatureTile{};
            alignas(64) std::array<double, edgeTileCount> saturationPressureTile{};
            alignas(64) std::array<double, edgeTileCount> latentHeatTile{};

            for (std::size_t tileBegin = beginIndex; tileBegin < endIndex; tileBegin += edgeTileCount) {
                const std::size_t tileCount = std::min(edgeTileCount, endIndex - tileBegin);
                if (computeMoistEnhancement) {
                    for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                        const auto& edge = grid.edges[tileBegin + offset];
                        edgeTemperatureTile[offset] = 0.5 * (columns.surfaceTemperatureKelvin[edge.firstCellIndex] +
                                                             columns.surfaceTemperatureKelvin[edge.secondCellIndex]);
                    }
                    evaluateWaterVaporPressureAndLatentHeatTileHighway(
                        edgeTemperatureTile.data(), tileCount, saturationPressureTile.data(), latentHeatTile.data());
                }

                for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                    const std::size_t edgeIndex = tileBegin + offset;
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t firstIndex = edge.firstCellIndex;
                    const std::uint32_t secondIndex = edge.secondCellIndex;
                    const double geometryFactor = dualTopology.edges[edgeIndex].edgeLengthOverCenterDistance;

                    if (baseAtmosphericDiffusivityFactor > 0.0) {
                        double effectiveSpecificHeat = specificHeatAirJoulesPerKilogramKelvin;
                        if (computeMoistEnhancement) {
                            const double edgeTemperature = edgeTemperatureTile[offset];
                            if (edgeTemperature > 50.0 && edgeTemperature < boilingCeilingKelvin) {
                                const double subBoilingGate =
                                    1.0 - math::evaluateSmoothStep(subBoilingSmoothStart, boilingCeilingKelvin,
                                                                   edgeTemperature);
                                const double saturationPressure = saturationPressureTile[offset];
                                if (std::isfinite(saturationPressure) && saturationPressure > 0.0 &&
                                    subBoilingGate > 0.0) {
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
                                    const double latentHeat = latentHeatTile[offset];
                                    const double latentBoost =
                                        subBoilingGate * atmosphericWaterVaporScaleHeightRatio * relativeHumidity *
                                        (latentHeat * latentHeat * saturationMixingRatio) /
                                        (specificHeatAirJoulesPerKilogramKelvin * waterVaporGasConstant *
                                         edgeTemperature * edgeTemperature);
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
                                surfaceScan.surfaceBoundaryHeightMeters[secondIndex],
                                surfaceScan.seaLevelReferenceMeters, uniformInsolationControl);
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
    newtonSystem.resize(cellCount);
    baseTransportDiagonalOut.resize(cellCount);
    const auto* edgesData = grid.edges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (index + voronoiLargeEdgeGatherPrefetchLookahead < endIndex) {
                    prefetchCellIncidentLargeEdgesLowLocality(grid, index + voronoiLargeEdgeGatherPrefetchLookahead,
                                                              edgesData);
                }
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                newtonSystem.neighborCounts[index] = neighborCount;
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
                    auto& row = newtonSystem.offDiagonalRows[index];
                    row.neighborCellIndices[slot] = neighborIndex;
                    row.offDiagonalWeights[slot] = -totalDiffusion + std::min(0.0, outwardAtmosphericAdvection) +
                                                   std::min(0.0, outwardOceanAdvection);
                }
                newtonSystem.padUnusedNeighborSlots(index, neighborCount);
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
