// Cohesive parallel upper-mantle thermal energy transport owner (375 lines): executes zero-scatter upwind advection
// with Hager & O'Connell Couette plate entrainment, exact combined-rate semigroup vertical overturning & continental
// blanketing, and implicit lateral eddy diffusion via ScreenedHelmholtzSolver with exact zero-sum mantle energy.
#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnMantle {

namespace detail {

struct MantleTransportScratch {
    std::vector<double> chunkVelocitySquaredSums;
    std::vector<double> chunkSolidAngleSums;
    std::vector<core::Vector3Double> plateVelocity3d;
    std::vector<double> edgeMantleFluxSquareMetersPerSecond;
    std::vector<double> edgePlateFluxSquareMetersPerSecond;
    std::vector<double> edgeAdvectionFluxSquareMetersPerSecond;
    std::vector<double> cellMantleDivergencePerSecond;
    std::vector<double> cellPlateDivergencePerSecond;
    std::vector<double> chunkMaximumInflowRate;
    std::vector<double> temperatureDeltaKelvin;
    std::vector<double> chunkEnergyDeltaSums;
    std::vector<double> chunkMantleHeatCapacitySums;
    std::vector<double> temperatureAnomaly;
    std::vector<double> diffusedAnomaly;
};

inline void commitZeroSumMantleTemperatureDelta(planetColumns::PlanetColumns& columns,
                                                std::span<const double> temperatureDeltaKelvin,
                                                std::span<const double> chunkEnergyDeltaSums,
                                                std::span<const double> chunkMantleHeatCapacitySums,
                                                std::size_t cellChunkSize, core::WorkQueue* workQueue) {
    const double totalMantleHeatCapacity =
        std::max(planetColumns::sumDeterministicChunkTotals(chunkMantleHeatCapacitySums), 1.0);
    const double meanTemperatureCorrection =
        planetColumns::sumDeterministicChunkTotals(chunkEnergyDeltaSums) / totalMantleHeatCapacity;
    planetColumns::dispatchDeterministicChunks(
        columns.columnCount(), cellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double localSpecificHeat =
                    planetColumns::mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(
                        columns.mantleTemperatureKelvin[cellIndex]);
                const double energyChange =
                    mantleMass * localSpecificHeat * (temperatureDeltaKelvin[cellIndex] - meanTemperatureCorrection);
                columns.mantleInternalEnergyJoules[cellIndex] += energyChange;
                columns.mantleTemperatureKelvin[cellIndex] =
                    mantleMass > 0.0 ? planetColumns::invertMantleSpecificEnthalpy(
                                           columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                                           .temperatureKelvin
                                     : 0.0;
            }
        });
}

} // namespace detail

// Strictly zero-sum parallel upper-mantle thermal transport (bitwise 1T == NT deterministic via edge-compute +
// cell-gather): O(1) upwind advection with Hager & O'Connell (1981) Couette plate entrainment (v_m + 0.35*v_plate),
// exact combined-rate semigroup overturning (bottom-up 0.5*div(v_m), Dalton et al. 2014; top-down slab cooling & ridge
// upwelling, Tackley 2000; continental blanketing, Gurnis 1988; Coltice et al. 2007), and implicit backward-Euler
// lateral eddy diffusion via parallel ScreenedHelmholtzSolver.
inline void transportMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                         std::span<const core::Vector3Double> mantleVelocity3d,
                                         double meanMantleTemperature, double mantleDepthMeters,
                                         double convectionDepthMeters, double stokesVelocityFactor,
                                         double durationSeconds, ColumnMantleStepSummary& summary,
                                         core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double upperChannelEnergyFraction = std::clamp(convectionDepthMeters / mantleDepthMeters, 0.05, 1.0);

    const double adiabatExponent =
        std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                       planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                       std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) * mantleDepthMeters /
                       mantleSpecificHeat,
                   0.0, 2.5);
    const double lowerMantleAdiabatTemperature = meanMantleTemperature * std::exp(adiabatExponent);
    const double superadiabaticCoreBoundaryJumpKelvin =
        std::max(0.0, columns.core.temperatureKelvin - lowerMantleAdiabatTemperature);
    const double plumeExcessKelvin = coreBoundaryPlumeExcessFraction * superadiabaticCoreBoundaryJumpKelvin;
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    // Reusable heap capacity cache overwritten completely on every transportMantleThermalEnergy call (zero cross-run
    // physical state leakage; eliminates ~6.5 MB/step of temporary allocations and page faults on L6).
    thread_local detail::MantleTransportScratch transportScratch{};
    auto& chunkVelocitySquaredSums = transportScratch.chunkVelocitySquaredSums;
    auto& chunkSolidAngleSums = transportScratch.chunkSolidAngleSums;
    auto& plateVelocity3d = transportScratch.plateVelocity3d;
    auto& edgeMantleFluxSquareMetersPerSecond = transportScratch.edgeMantleFluxSquareMetersPerSecond;
    auto& edgePlateFluxSquareMetersPerSecond = transportScratch.edgePlateFluxSquareMetersPerSecond;
    auto& edgeAdvectionFluxSquareMetersPerSecond = transportScratch.edgeAdvectionFluxSquareMetersPerSecond;
    auto& cellMantleDivergencePerSecond = transportScratch.cellMantleDivergencePerSecond;
    auto& cellPlateDivergencePerSecond = transportScratch.cellPlateDivergencePerSecond;
    auto& chunkMaximumInflowRate = transportScratch.chunkMaximumInflowRate;
    auto& temperatureDeltaKelvin = transportScratch.temperatureDeltaKelvin;
    auto& chunkEnergyDeltaSums = transportScratch.chunkEnergyDeltaSums;
    auto& chunkMantleHeatCapacitySums = transportScratch.chunkMantleHeatCapacitySums;
    auto& temperatureAnomaly = transportScratch.temperatureAnomaly;
    auto& diffusedAnomaly = transportScratch.diffusedAnomaly;

    // True Prandtl mixing-length convective eddy diffusivity kappa_eddy = alpha_eddy * v_rms * D_conv (Tozer 1972;
    // Turcotte & Schubert 2014): maintains temperature-invariant convective Peclet number (~16) across hot Archean
    // (1850-1900 K) and modern (1600 K) mantles without erasing Dalton et al. (2014) lateral thermal anomalies.
    chunkVelocitySquaredSums.resize(cellChunkCount);
    chunkSolidAngleSums.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localVelocitySquared{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const auto& velocity = mantleVelocity3d[cellIndex];
                const double speedSquared = core::computeDotProduct(velocity, velocity);
                world::accumulate(localVelocitySquared, solidAngle * speedSquared);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkVelocitySquaredSums[chunkIndex] = world::combined(localVelocitySquared);
            chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngleSums), 1.0e-12);
    const double rootMeanSquareMantleSpeedMetersPerSecond = std::sqrt(
        std::max(0.0, planetColumns::sumDeterministicChunkTotals(chunkVelocitySquaredSums) / totalSolidAngle));
    const double convectiveMixingDiffusivity =
        eddyThermalDiffusivityMixingFactor * rootMeanSquareMantleSpeedMetersPerSecond * convectionDepthMeters;
    const double wholeMantleStabilityDiffusivity =
        wholeMantleLinearStabilityDiffusivityFactor * stokesVelocityFactor * plumeExcessKelvin;
    const double lateralDiffusivitySquareMetersPerSecond =
        molecularMantleThermalDiffusivitySquareMetersPerSecond +
        std::max(convectiveMixingDiffusivity, wholeMantleStabilityDiffusivity);

    plateVelocity3d.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                plateVelocity3d[cellIndex] =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.plateVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.plateVelocityNorthMetersPerSecond[cellIndex]));
            }
        });

    edgeMantleFluxSquareMetersPerSecond.resize(edgeCount);
    edgePlateFluxSquareMetersPerSecond.resize(edgeCount);
    edgeAdvectionFluxSquareMetersPerSecond.resize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;

                const double mantleNormalVelocity =
                    0.5 * (core::computeDotProduct(mantleVelocity3d[first], edge.outwardTangentFromFirst) -
                           core::computeDotProduct(mantleVelocity3d[second], edge.outwardTangentFromSecond));
                const double plateNormalVelocity =
                    0.5 * (core::computeDotProduct(plateVelocity3d[first], edge.outwardTangentFromFirst) -
                           core::computeDotProduct(plateVelocity3d[second], edge.outwardTangentFromSecond));
                const double advectionNormalVelocity =
                    mantleNormalVelocity + upperChannelCouettePlateEntrainmentFraction * plateNormalVelocity;
                edgeMantleFluxSquareMetersPerSecond[edgeIndex] = mantleNormalVelocity * edge.edgeLengthMeters;
                edgePlateFluxSquareMetersPerSecond[edgeIndex] = plateNormalVelocity * edge.edgeLengthMeters;
                edgeAdvectionFluxSquareMetersPerSecond[edgeIndex] = advectionNormalVelocity * edge.edgeLengthMeters;
            }
        });

    cellMantleDivergencePerSecond.resize(cellCount);
    cellPlateDivergencePerSecond.resize(cellCount);
    chunkMaximumInflowRate.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumInflow = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double mantleFluxSum = 0.0;
                double plateFluxSum = 0.0;
                double incomingFluxSum = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    mantleFluxSum += sign * edgeMantleFluxSquareMetersPerSecond[edgeIndex];
                    plateFluxSum += sign * edgePlateFluxSquareMetersPerSecond[edgeIndex];
                    const double signedAdvectionFlux = sign * edgeAdvectionFluxSquareMetersPerSecond[edgeIndex];
                    if (signedAdvectionFlux < 0.0) {
                        incomingFluxSum += -signedAdvectionFlux;
                    }
                }
                cellMantleDivergencePerSecond[cellIndex] = mantleFluxSum * inverseArea;
                cellPlateDivergencePerSecond[cellIndex] = plateFluxSum * inverseArea;
                localMaximumInflow = std::max(localMaximumInflow, incomingFluxSum * inverseArea);
            }
            chunkMaximumInflowRate[chunkIndex] = localMaximumInflow;
        });

    double maximumAdvectiveInflowRatePerSecond = 0.0;
    for (const double value : chunkMaximumInflowRate) {
        maximumAdvectiveInflowRatePerSecond = std::max(maximumAdvectiveInflowRatePerSecond, value);
    }

    const double rawSubsteps =
        std::ceil((maximumAdvectiveInflowRatePerSecond * durationSeconds) / mantleAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumMantleAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);

    temperatureDeltaKelvin.resize(cellCount);
    chunkEnergyDeltaSums.resize(cellChunkCount);
    chunkMantleHeatCapacitySums.resize(cellChunkCount);

    // 1. Substepped O(1) monotone cell-gather upwind advection + combined bottom-up & top-down vertical overturning.
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localEnergyDelta{};
                world::CompensatedSum localMantleHeatCapacity{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double selfTemperature = columns.mantleTemperatureKelvin[cellIndex];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    double incomingWeight = 0.0;
                    double rawAdvectionDelta = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        const double signedFlux = sign * edgeAdvectionFluxSquareMetersPerSecond[edgeIndex];
                        if (signedFlux < 0.0) {
                            const auto& edge = grid.edges[edgeIndex];
                            const std::uint32_t upwind =
                                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                            const double weight =
                                upperChannelEnergyFraction * (-signedFlux) * substepDuration * inverseArea;
                            incomingWeight += weight;
                            rawAdvectionDelta += weight * (columns.mantleTemperatureKelvin[upwind] - selfTemperature);
                        }
                    }

                    const double inflowScale = incomingWeight > 0.90 ? (0.90 / incomingWeight) : 1.0;
                    double deltaTemperature = rawAdvectionDelta * inflowScale;
                    const double currentTemperature = selfTemperature + deltaTemperature;

                    if (plumeExcessKelvin > 0.0) {
                        const double mantleDivergence = cellMantleDivergencePerSecond[cellIndex];
                        const double plateDivergence = cellPlateDivergencePerSecond[cellIndex];
                        const double felsicRatio =
                            columns.felsicThicknessMeters[cellIndex] / continentalBlanketingHalfThicknessMeters;
                        const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                        // Continental thermal blanketing (Gurnis 1988; Coltice et al. 2007): matures over ~300-500 Myr
                        // Wilson-cycle residence beneath thick 25-35 km supercontinents without prematurely blowing
                        // apart young 8-12 km island arcs into diffuse plumes.
                        double warmRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                        double coolRate = 0.0;
                        if (mantleDivergence > 0.0) {
                            warmRate += 0.5 * mantleDivergence;
                        } else if (mantleDivergence < 0.0) {
                            coolRate += 0.5 * std::abs(mantleDivergence) * (1.0 - blanketingFactor);
                        }

                        const double lithosphereChannelRatio = std::clamp(
                            columns.lithosphereThicknessMeters[cellIndex] / std::max(convectionDepthMeters, 1000.0),
                            0.01, 0.5);
                        if (plateDivergence < 0.0) {
                            const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                            if (slabLoad > 0.0) {
                                const double slabSubductionWeight = slabLoad / (slabLoad + 1.0e6);
                                const double slabMeanDeficitKelvin =
                                    0.5 *
                                    std::max(0.0, currentTemperature - columns.surfaceTemperatureKelvin[cellIndex]);
                                const double thermalContrastRatio =
                                    std::clamp(slabMeanDeficitKelvin / std::max(plumeExcessKelvin, 10.0), 0.5, 6.0);
                                coolRate += std::abs(plateDivergence) * lithosphereChannelRatio * slabSubductionWeight *
                                            thermalContrastRatio * (1.0 - blanketingFactor);
                            }
                        } else if (plateDivergence > 0.0) {
                            warmRate += 2.0 * plateDivergence * lithosphereChannelRatio;
                        }

                        const double combinedRate = warmRate + coolRate;
                        if (combinedRate > 0.0) {
                            const double effectiveTarget =
                                meanMantleTemperature + plumeExcessKelvin * ((warmRate - coolRate) / combinedRate);
                            const double relaxationFraction =
                                1.0 - std::exp(-upperChannelEnergyFraction * combinedRate * substepDuration);
                            deltaTemperature += relaxationFraction * (effectiveTarget - currentTemperature);
                        }
                    }

                    temperatureDeltaKelvin[cellIndex] = deltaTemperature;
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                    const double localSpecificHeat =
                        planetColumns::mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(selfTemperature);
                    const double localHeatCapacity = mantleMass * localSpecificHeat;
                    world::accumulate(localMantleHeatCapacity, localHeatCapacity);
                    world::accumulate(localEnergyDelta, localHeatCapacity * deltaTemperature);
                }
                chunkMantleHeatCapacitySums[chunkIndex] = world::combined(localMantleHeatCapacity);
                chunkEnergyDeltaSums[chunkIndex] = world::combined(localEnergyDelta);
            });
        detail::commitZeroSumMantleTemperatureDelta(columns, temperatureDeltaKelvin, chunkEnergyDeltaSums,
                                                    chunkMantleHeatCapacitySums, cellChunkSize, workQueue);
    }

    // 2. Unconditionally stable implicit backward-Euler lateral eddy diffusion via parallel ScreenedHelmholtzSolver.
    const double diffusionLengthSquared =
        upperChannelEnergyFraction * lateralDiffusivitySquareMetersPerSecond * durationSeconds;
    if (diffusionLengthSquared > 1.0) {
        temperatureAnomaly.resize(cellCount);
        diffusedAnomaly.resize(cellCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double anomaly = columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
                    temperatureAnomaly[cellIndex] = anomaly;
                    diffusedAnomaly[cellIndex] = anomaly;
                }
            });
        static_cast<void>(solveScreenedHelmholtzScalar(grid, std::sqrt(diffusionLengthSquared), temperatureAnomaly,
                                                       diffusedAnomaly, true, workQueue));

        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localEnergyDelta{};
                world::CompensatedSum localMantleHeatCapacity{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double deltaTemperature = diffusedAnomaly[cellIndex] - temperatureAnomaly[cellIndex];
                    temperatureDeltaKelvin[cellIndex] = deltaTemperature;
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                    const double localSpecificHeat =
                        planetColumns::mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(
                            columns.mantleTemperatureKelvin[cellIndex]);
                    const double localHeatCapacity = mantleMass * localSpecificHeat;
                    world::accumulate(localMantleHeatCapacity, localHeatCapacity);
                    world::accumulate(localEnergyDelta, localHeatCapacity * deltaTemperature);
                }
                chunkMantleHeatCapacitySums[chunkIndex] = world::combined(localMantleHeatCapacity);
                chunkEnergyDeltaSums[chunkIndex] = world::combined(localEnergyDelta);
            });
        detail::commitZeroSumMantleTemperatureDelta(columns, temperatureDeltaKelvin, chunkEnergyDeltaSums,
                                                    chunkMantleHeatCapacitySums, cellChunkSize, workQueue);
    }
}

} // namespace derivean::simulation::columnMantle
