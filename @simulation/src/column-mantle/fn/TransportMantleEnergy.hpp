// Cohesive parallel upper-mantle conservative thermal energy transport owner (657 lines): executes pairwise
// antisymmetric finite-volume upwind advection with Hager & O'Connell Couette plate entrainment and Boussinesq lower-
// mantle return balance, internally-heated + CMB vertical overturning & continental blanketing with passive ambient
// mid-ocean ridge upwelling, and mass-weighted implicit lateral eddy diffusion with exact antisymmetric edge fluxes.
#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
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
    std::vector<double> chunkSurfaceTemperatureSums;
    std::vector<double> chunkMantleMassSums;
    std::vector<double> chunkMantleEnergySums;
    std::vector<double> chunkSurfaceAreaSums;
    std::vector<core::Vector3Double> plateVelocity3d;
    std::vector<double> specificEnthalpyJoulesPerKilogram;
    std::vector<double> edgeMantleFluxSquareMetersPerSecond;
    std::vector<double> edgePlateFluxSquareMetersPerSecond;
    std::vector<double> edgeAdvectionMassRateKilogramsPerSecond;
    std::vector<double> edgeMassExchangeKilograms;
    std::vector<double> edgeEnergyFluxJoules;
    std::vector<double> cellMantleDivergencePerSecond;
    std::vector<double> cellPlateDivergencePerSecond;
    std::vector<double> cellMaximumAdvectiveRatePerSecond;
    std::vector<double> cellAdvectionFluxScale;
    std::vector<double> cellVerticalReturnMassKilograms;
    std::vector<double> cellRawSourceEnergyDeltaJoules;
    std::vector<double> cellMassWeightsSquareMeters;
    std::vector<double> enthalpyAnomalyInputJoulesPerKilogram;
    std::vector<double> diffusedEnthalpyAnomalyJoulesPerKilogram;
    std::vector<double> chunkMaximumAdvectiveRate;
    std::vector<double> chunkDownwellingMassSums;
    std::vector<double> chunkDownwellingEnthalpyAnomalySums;
    std::vector<double> chunkRawSourceEnergySums;
    std::vector<double> chunkMaximumAbsoluteRawSource;
    std::vector<double> chunkMinimumPositivityScale;
    std::vector<double> chunkMaximumAbsoluteAnomaly;
};

[[nodiscard]] inline double gatherAntisymmetricCellEnergyDelta(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                               std::span<const double> edgeEnergyFluxJoules,
                                                               std::size_t cellIndex) noexcept {
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    double energyDelta = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
        energyDelta -= sign * edgeEnergyFluxJoules[edgeIndex];
    }
    return energyDelta;
}

} // namespace detail

// Strictly conservative parallel upper-mantle thermal energy transport (bitwise 1T == NT deterministic via
// edge-compute + fixed-slot cell-gather):
// 1. Pairwise antisymmetric finite-volume upwind advection with Hager & O'Connell (1981) Couette plate entrainment
//    (v_m + 0.35*v_plate) and incompressible 2-layer Boussinesq lower-mantle return balance (strict maximum principle
//    and machine-precision zero global drift without global temperature corrections).
// 2. Local zero-mean vertical overturning source: CMB plumes (Dalton et al. 2014), internally-heated downwelling &
//    subducted slab cooling (active even when CMB superadiabatic jump == 0), Wilson-cycle continental blanketing
//    (Gurnis 1988; Coltice et al. 2007), and passive ambient mid-ocean ridge upwelling (zero artificial plume heating).
// 3. Conservative mass-weighted implicit lateral eddy diffusion solved via ScreenedHelmholtzSolver and committed via
//    exact pairwise antisymmetric edge energy fluxes so sum(E_mantle) is conserved to ~1e-16 without global rebalance.
inline void transportMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                         std::span<const core::Vector3Double> mantleVelocity3d,
                                         double mantleDepthMeters, double convectionDepthMeters,
                                         double stokesVelocityFactor, double durationSeconds,
                                         ColumnMantleStepSummary& summary, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double upperChannelEnergyFraction = std::clamp(convectionDepthMeters / mantleDepthMeters, 0.05, 1.0);
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    // Reusable heap capacity cache overwritten completely on every transportMantleThermalEnergy call (zero cross-run
    // physical state leakage; avoids temporary allocations and page faults on L6).
    thread_local detail::MantleTransportScratch transportScratch{};
    auto& chunkVelocitySquaredSums = transportScratch.chunkVelocitySquaredSums;
    auto& chunkSolidAngleSums = transportScratch.chunkSolidAngleSums;
    auto& chunkSurfaceTemperatureSums = transportScratch.chunkSurfaceTemperatureSums;
    auto& chunkMantleMassSums = transportScratch.chunkMantleMassSums;
    auto& chunkMantleEnergySums = transportScratch.chunkMantleEnergySums;
    auto& chunkSurfaceAreaSums = transportScratch.chunkSurfaceAreaSums;
    auto& plateVelocity3d = transportScratch.plateVelocity3d;
    auto& specificEnthalpyJoulesPerKilogram = transportScratch.specificEnthalpyJoulesPerKilogram;
    auto& edgeMantleFluxSquareMetersPerSecond = transportScratch.edgeMantleFluxSquareMetersPerSecond;
    auto& edgePlateFluxSquareMetersPerSecond = transportScratch.edgePlateFluxSquareMetersPerSecond;
    auto& edgeAdvectionMassRateKilogramsPerSecond = transportScratch.edgeAdvectionMassRateKilogramsPerSecond;
    auto& edgeMassExchangeKilograms = transportScratch.edgeMassExchangeKilograms;
    auto& edgeEnergyFluxJoules = transportScratch.edgeEnergyFluxJoules;
    auto& cellMantleDivergencePerSecond = transportScratch.cellMantleDivergencePerSecond;
    auto& cellPlateDivergencePerSecond = transportScratch.cellPlateDivergencePerSecond;
    auto& cellMaximumAdvectiveRatePerSecond = transportScratch.cellMaximumAdvectiveRatePerSecond;
    auto& cellAdvectionFluxScale = transportScratch.cellAdvectionFluxScale;
    auto& cellVerticalReturnMassKilograms = transportScratch.cellVerticalReturnMassKilograms;
    auto& cellRawSourceEnergyDeltaJoules = transportScratch.cellRawSourceEnergyDeltaJoules;
    auto& cellMassWeightsSquareMeters = transportScratch.cellMassWeightsSquareMeters;
    auto& enthalpyAnomalyInputJoulesPerKilogram = transportScratch.enthalpyAnomalyInputJoulesPerKilogram;
    auto& diffusedEnthalpyAnomalyJoulesPerKilogram = transportScratch.diffusedEnthalpyAnomalyJoulesPerKilogram;
    auto& chunkMaximumAdvectiveRate = transportScratch.chunkMaximumAdvectiveRate;
    auto& chunkDownwellingMassSums = transportScratch.chunkDownwellingMassSums;
    auto& chunkDownwellingEnthalpyAnomalySums = transportScratch.chunkDownwellingEnthalpyAnomalySums;
    auto& chunkRawSourceEnergySums = transportScratch.chunkRawSourceEnergySums;
    auto& chunkMaximumAbsoluteRawSource = transportScratch.chunkMaximumAbsoluteRawSource;
    auto& chunkMinimumPositivityScale = transportScratch.chunkMinimumPositivityScale;
    auto& chunkMaximumAbsoluteAnomaly = transportScratch.chunkMaximumAbsoluteAnomaly;

    chunkVelocitySquaredSums.resize(cellChunkCount);
    chunkSolidAngleSums.resize(cellChunkCount);
    chunkSurfaceTemperatureSums.resize(cellChunkCount);
    chunkMantleMassSums.resize(cellChunkCount);
    chunkMantleEnergySums.resize(cellChunkCount);
    chunkSurfaceAreaSums.resize(cellChunkCount);
    plateVelocity3d.resize(cellCount);
    specificEnthalpyJoulesPerKilogram.resize(cellCount);

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localVelocitySquared{};
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localSurfaceTemperature{};
            world::CompensatedSum localMantleMass{};
            world::CompensatedSum localMantleEnergy{};
            world::CompensatedSum localSurfaceArea{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const auto& velocity = mantleVelocity3d[cellIndex];
                world::accumulate(localVelocitySquared, solidAngle * core::computeDotProduct(velocity, velocity));
                world::accumulate(localSolidAngle, solidAngle);
                world::accumulate(localSurfaceTemperature, solidAngle * columns.surfaceTemperatureKelvin[cellIndex]);

                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double mantleEnergy = columns.mantleInternalEnergyJoules[cellIndex];
                world::accumulate(localMantleMass, mantleMass);
                world::accumulate(localMantleEnergy, mantleEnergy);
                world::accumulate(localSurfaceArea, grid.cellAreasSquareMeters[cellIndex]);

                specificEnthalpyJoulesPerKilogram[cellIndex] = mantleMass > 0.0 ? (mantleEnergy / mantleMass) : 0.0;
                plateVelocity3d[cellIndex] =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.plateVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.plateVelocityNorthMetersPerSecond[cellIndex]));
            }
            chunkVelocitySquaredSums[chunkIndex] = world::combined(localVelocitySquared);
            chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
            chunkSurfaceTemperatureSums[chunkIndex] = world::combined(localSurfaceTemperature);
            chunkMantleMassSums[chunkIndex] = world::combined(localMantleMass);
            chunkMantleEnergySums[chunkIndex] = world::combined(localMantleEnergy);
            chunkSurfaceAreaSums[chunkIndex] = world::combined(localSurfaceArea);
        });

    const double totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngleSums), 1.0e-12);
    const double totalMantleMass = planetColumns::sumDeterministicChunkTotals(chunkMantleMassSums);
    const double totalMantleEnergy = planetColumns::sumDeterministicChunkTotals(chunkMantleEnergySums);
    const double totalSurfaceArea = std::max(planetColumns::sumDeterministicChunkTotals(chunkSurfaceAreaSums), 1.0);
    const double meanSpecificEnthalpyJoulesPerKilogram =
        totalMantleMass > 0.0 ? (totalMantleEnergy / totalMantleMass) : 0.0;
    const double enthalpyMeanMantleTemperatureKelvin =
        planetColumns::invertMantleSpecificEnthalpy(meanSpecificEnthalpyJoulesPerKilogram).temperatureKelvin;
    const double meanSurfaceTemperatureKelvin =
        planetColumns::sumDeterministicChunkTotals(chunkSurfaceTemperatureSums) / totalSolidAngle;
    const double meanMantleMassPerSquareMeter = totalMantleMass / totalSurfaceArea;

    // Separate CMB-driven bottom-up plume excess from internally heated convective thermal scale so slab cooling,
    // mantle downwelling, and Wilson-cycle continental blanketing remain active when coreSuperadiabaticJump <= 0
    // (dropping identically to 0 K on an isothermal planet with no core superheat).
    const double adiabatExponent =
        std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                       planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                       std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) * mantleDepthMeters /
                       mantleSpecificHeat,
                   0.0, 2.5);
    const double lowerMantleAdiabatTemperature = enthalpyMeanMantleTemperatureKelvin * std::exp(adiabatExponent);
    const double superadiabaticCoreBoundaryJumpKelvin =
        std::max(0.0, columns.core.temperatureKelvin - lowerMantleAdiabatTemperature);
    const double bottomPlumeExcessKelvin = coreBoundaryPlumeExcessFraction * superadiabaticCoreBoundaryJumpKelvin;
    const double internalConvectionScaleKelvin =
        internalConvectionTemperatureScaleFraction *
        std::max(0.0, enthalpyMeanMantleTemperatureKelvin - meanSurfaceTemperatureKelvin);
    const double effectiveConvectionExcessKelvin = std::max(bottomPlumeExcessKelvin, internalConvectionScaleKelvin);
    const double upwellingReturnExcessKelvin =
        std::max(bottomPlumeExcessKelvin, internalConvectionUpwellingReturnFraction * internalConvectionScaleKelvin);

    // True Prandtl mixing-length convective eddy diffusivity kappa_eddy = alpha_eddy * v_rms * D_conv (Tozer 1972;
    // Turcotte & Schubert 2014): maintains temperature-invariant convective Peclet number across hot Archean and
    // modern mantles without erasing Dalton et al. (2014) lateral thermal anomalies.
    const double rootMeanSquareMantleSpeedMetersPerSecond = std::sqrt(
        std::max(0.0, planetColumns::sumDeterministicChunkTotals(chunkVelocitySquaredSums) / totalSolidAngle));
    const double convectiveMixingDiffusivity =
        eddyThermalDiffusivityMixingFactor * rootMeanSquareMantleSpeedMetersPerSecond * convectionDepthMeters;
    const double wholeMantleStabilityDiffusivity =
        wholeMantleLinearStabilityDiffusivityFactor * stokesVelocityFactor * effectiveConvectionExcessKelvin;
    const double lateralDiffusivitySquareMetersPerSecond =
        molecularMantleThermalDiffusivitySquareMetersPerSecond +
        std::max(convectiveMixingDiffusivity, wholeMantleStabilityDiffusivity);

    edgeMantleFluxSquareMetersPerSecond.resize(edgeCount);
    edgePlateFluxSquareMetersPerSecond.resize(edgeCount);
    edgeAdvectionMassRateKilogramsPerSecond.resize(edgeCount);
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
                const double advectionAreaFlux = advectionNormalVelocity * edge.edgeLengthMeters;
                const std::uint32_t donorCell = (advectionAreaFlux >= 0.0) ? first : second;
                const double donorArea = std::max(grid.cellAreasSquareMeters[donorCell], 1.0);

                edgeMantleFluxSquareMetersPerSecond[edgeIndex] = mantleNormalVelocity * edge.edgeLengthMeters;
                edgePlateFluxSquareMetersPerSecond[edgeIndex] = plateNormalVelocity * edge.edgeLengthMeters;
                const bool bothEndpointsHaveMantleMass =
                    (columns.mantleMassKilograms[first] > 0.0) && (columns.mantleMassKilograms[second] > 0.0);
                edgeAdvectionMassRateKilogramsPerSecond[edgeIndex] =
                    bothEndpointsHaveMantleMass
                        ? (upperChannelEnergyFraction * (columns.mantleMassKilograms[donorCell] / donorArea) *
                           advectionAreaFlux)
                        : 0.0;
            }
        });

    cellMantleDivergencePerSecond.resize(cellCount);
    cellPlateDivergencePerSecond.resize(cellCount);
    cellMaximumAdvectiveRatePerSecond.resize(cellCount);
    chunkMaximumAdvectiveRate.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double mantleFluxSum = 0.0;
                double plateFluxSum = 0.0;
                double outgoingMassRate = 0.0;
                double incomingMassRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    mantleFluxSum += sign * edgeMantleFluxSquareMetersPerSecond[edgeIndex];
                    plateFluxSum += sign * edgePlateFluxSquareMetersPerSecond[edgeIndex];
                    const double signedMassRate = sign * edgeAdvectionMassRateKilogramsPerSecond[edgeIndex];
                    if (signedMassRate > 0.0) {
                        outgoingMassRate += signedMassRate;
                    } else {
                        incomingMassRate += -signedMassRate;
                    }
                }
                cellMantleDivergencePerSecond[cellIndex] = mantleFluxSum * inverseArea;
                cellPlateDivergencePerSecond[cellIndex] = plateFluxSum * inverseArea;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double cellExchangeRate =
                    mantleMass > 0.0 ? (std::max(outgoingMassRate, incomingMassRate) / mantleMass) : 0.0;
                cellMaximumAdvectiveRatePerSecond[cellIndex] = cellExchangeRate;
                localMaximumRate = std::max(localMaximumRate, cellExchangeRate);
            }
            chunkMaximumAdvectiveRate[chunkIndex] = localMaximumRate;
        });

    double maximumAdvectiveRatePerSecond = 0.0;
    for (const double value : chunkMaximumAdvectiveRate) {
        maximumAdvectiveRatePerSecond = std::max(maximumAdvectiveRatePerSecond, value);
    }

    const double rawSubsteps = std::ceil((maximumAdvectiveRatePerSecond * durationSeconds) / mantleAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumMantleAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);

    const bool hasHorizontalAdvection = (maximumAdvectiveRatePerSecond > 0.0);
    double downwellingMassSumKilograms = 0.0;
    if (hasHorizontalAdvection) {
        const bool requiresFluxLimiting =
            (maximumAdvectiveRatePerSecond * substepDuration) > maximumMantleAdvectionSubstepFraction;
        if (requiresFluxLimiting) {
            cellAdvectionFluxScale.resize(cellCount);
            planetColumns::dispatchDeterministicChunks(
                cellCount, cellChunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double substepFraction = cellMaximumAdvectiveRatePerSecond[cellIndex] * substepDuration;
                        cellAdvectionFluxScale[cellIndex] =
                            substepFraction > maximumMantleAdvectionSubstepFraction
                                ? (maximumMantleAdvectionSubstepFraction / substepFraction)
                                : 1.0;
                    }
                });
        }

        edgeMassExchangeKilograms.resize(edgeCount);
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    double exchangeScale = 1.0;
                    if (requiresFluxLimiting) {
                        const auto& edge = grid.edges[edgeIndex];
                        exchangeScale = std::min(cellAdvectionFluxScale[edge.firstCellIndex],
                                                 cellAdvectionFluxScale[edge.secondCellIndex]);
                    }
                    edgeMassExchangeKilograms[edgeIndex] =
                        edgeAdvectionMassRateKilogramsPerSecond[edgeIndex] * substepDuration * exchangeScale;
                }
            });

        cellVerticalReturnMassKilograms.resize(cellCount);
        chunkDownwellingMassSums.resize(cellChunkCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDownwellingMass{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    double netHorizontalOutflowMass = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        netHorizontalOutflowMass += sign * edgeMassExchangeKilograms[edgeIndex];
                    }
                    cellVerticalReturnMassKilograms[cellIndex] = netHorizontalOutflowMass;
                    if (netHorizontalOutflowMass < 0.0) {
                        world::accumulate(localDownwellingMass, -netHorizontalOutflowMass);
                    }
                }
                chunkDownwellingMassSums[chunkIndex] = world::combined(localDownwellingMass);
            });
        downwellingMassSumKilograms = planetColumns::sumDeterministicChunkTotals(chunkDownwellingMassSums);
    }

    edgeEnergyFluxJoules.resize(edgeCount);
    chunkDownwellingEnthalpyAnomalySums.resize(cellChunkCount);
    cellRawSourceEnergyDeltaJoules.resize(cellCount);
    chunkRawSourceEnergySums.resize(cellChunkCount);
    chunkMaximumAbsoluteRawSource.resize(cellChunkCount);
    chunkMinimumPositivityScale.resize(cellChunkCount);

    bool modifiedMantleEnergy = false;

    // 1. Substepped strictly conservative upwind advection + local zero-mean vertical overturning & blanketing.
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (hasHorizontalAdvection) {
            double returnSpecificEnthalpyJoulesPerKilogram = meanSpecificEnthalpyJoulesPerKilogram;
            if (downwellingMassSumKilograms > 0.0) {
                planetColumns::dispatchDeterministicChunks(
                    cellCount, cellChunkSize, workQueue,
                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                        world::CompensatedSum localDownwellingEnthalpyAnomaly{};
                        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                            const double verticalReturnMass = cellVerticalReturnMassKilograms[cellIndex];
                            if (verticalReturnMass < 0.0) {
                                world::accumulate(localDownwellingEnthalpyAnomaly,
                                                  (-verticalReturnMass) *
                                                      (specificEnthalpyJoulesPerKilogram[cellIndex] -
                                                       meanSpecificEnthalpyJoulesPerKilogram));
                            }
                        }
                        chunkDownwellingEnthalpyAnomalySums[chunkIndex] =
                            world::combined(localDownwellingEnthalpyAnomaly);
                    });
                returnSpecificEnthalpyJoulesPerKilogram =
                    meanSpecificEnthalpyJoulesPerKilogram +
                    (planetColumns::sumDeterministicChunkTotals(chunkDownwellingEnthalpyAnomalySums) /
                     downwellingMassSumKilograms);
            }

            planetColumns::dispatchDeterministicChunks(
                edgeCount, edgeChunkSize, workQueue,
                [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                    for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                        const auto& edge = grid.edges[edgeIndex];
                        const double massExchange = edgeMassExchangeKilograms[edgeIndex];
                        const std::uint32_t upwindCell =
                            (massExchange >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                        edgeEnergyFluxJoules[edgeIndex] =
                            massExchange *
                            (specificEnthalpyJoulesPerKilogram[upwindCell] - returnSpecificEnthalpyJoulesPerKilogram);
                    }
                });

            planetColumns::dispatchDeterministicChunks(
                cellCount, cellChunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        double energyDelta =
                            detail::gatherAntisymmetricCellEnergyDelta(grid, edgeEnergyFluxJoules, cellIndex);
                        const double verticalReturnMass = cellVerticalReturnMassKilograms[cellIndex];
                        if (verticalReturnMass < 0.0) {
                            energyDelta -= (-verticalReturnMass) * (specificEnthalpyJoulesPerKilogram[cellIndex] -
                                                                    returnSpecificEnthalpyJoulesPerKilogram);
                        }
                        const double updatedEnergy = columns.mantleInternalEnergyJoules[cellIndex] + energyDelta;
                        columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                        const double mantleMass = columns.mantleMassKilograms[cellIndex];
                        specificEnthalpyJoulesPerKilogram[cellIndex] =
                            mantleMass > 0.0 ? (updatedEnergy / mantleMass) : 0.0;
                    }
                });
            modifiedMantleEnergy = true;
        }

        if (effectiveConvectionExcessKelvin > 0.0) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, cellChunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localRawSourceSum{};
                    double localMaximumAbsoluteRawSource = 0.0;
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double currentEnthalpy = specificEnthalpyJoulesPerKilogram[cellIndex];
                        const double currentTemperature =
                            planetColumns::invertMantleSpecificEnthalpy(currentEnthalpy).temperatureKelvin;
                        const double mantleDivergence = cellMantleDivergencePerSecond[cellIndex];
                        const double plateDivergence = cellPlateDivergencePerSecond[cellIndex];
                        const double felsicRatio =
                            columns.felsicThicknessMeters[cellIndex] / continentalBlanketingHalfThicknessMeters;
                        const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                        // Continental thermal blanketing (Gurnis 1988; Coltice et al. 2007): matures over ~350 Myr
                        // Wilson-cycle residence beneath thick supercontinents, active even without a CMB jump.
                        const double blanketingRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                        double totalRate = blanketingRate;
                        double weightedTargetAnomalyKelvin = blanketingRate * effectiveConvectionExcessKelvin;

                        if (mantleDivergence > 0.0) {
                            const double upwellingRate = 0.5 * mantleDivergence;
                            totalRate += upwellingRate;
                            weightedTargetAnomalyKelvin += upwellingRate * upwellingReturnExcessKelvin;
                        } else if (mantleDivergence < 0.0) {
                            const double downwellingRate = 0.5 * std::abs(mantleDivergence) * (1.0 - blanketingFactor);
                            totalRate += downwellingRate;
                            weightedTargetAnomalyKelvin -= downwellingRate * effectiveConvectionExcessKelvin;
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
                                const double thermalContrastRatio = std::clamp(
                                    slabMeanDeficitKelvin / std::max(effectiveConvectionExcessKelvin, 10.0), 0.5, 6.0);
                                const double slabCoolingRate = std::abs(plateDivergence) * lithosphereChannelRatio *
                                                               slabSubductionWeight * thermalContrastRatio *
                                                               (1.0 - blanketingFactor);
                                totalRate += slabCoolingRate;
                                weightedTargetAnomalyKelvin -= slabCoolingRate * effectiveConvectionExcessKelvin;
                            }
                        } else if (plateDivergence > 0.0) {
                            // Passive mid-ocean ridge divergence upwells ambient meanMantleTemperature (zero CMB
                            // plume excess; Dalton, Langmuir & Gale 2014).
                            totalRate += 2.0 * plateDivergence * lithosphereChannelRatio;
                        }

                        double rawEnergyDelta = 0.0;
                        if (totalRate > 0.0) {
                            const double effectiveTargetTemperature = std::max(
                                1.0, enthalpyMeanMantleTemperatureKelvin + (weightedTargetAnomalyKelvin / totalRate));
                            const double targetSpecificEnthalpy =
                                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(effectiveTargetTemperature);
                            const double relaxationFraction =
                                -std::expm1(-upperChannelEnergyFraction * totalRate * substepDuration);
                            rawEnergyDelta = columns.mantleMassKilograms[cellIndex] * relaxationFraction *
                                             (targetSpecificEnthalpy - currentEnthalpy);
                        }
                        cellRawSourceEnergyDeltaJoules[cellIndex] = rawEnergyDelta;
                        world::accumulate(localRawSourceSum, rawEnergyDelta);
                        localMaximumAbsoluteRawSource =
                            std::max(localMaximumAbsoluteRawSource, std::abs(rawEnergyDelta));
                    }
                    chunkRawSourceEnergySums[chunkIndex] = world::combined(localRawSourceSum);
                    chunkMaximumAbsoluteRawSource[chunkIndex] = localMaximumAbsoluteRawSource;
                });

            double maximumAbsoluteRawSource = 0.0;
            for (const double value : chunkMaximumAbsoluteRawSource) {
                maximumAbsoluteRawSource = std::max(maximumAbsoluteRawSource, value);
            }
            if (maximumAbsoluteRawSource > 0.0 && totalMantleMass > 0.0) {
                const double meanSourceSpecificEnergyOffset =
                    planetColumns::sumDeterministicChunkTotals(chunkRawSourceEnergySums) / totalMantleMass;
                planetColumns::dispatchDeterministicChunks(
                    cellCount, cellChunkSize, workQueue,
                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                        double localScale = 1.0;
                        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                            const double balancedDelta =
                                cellRawSourceEnergyDeltaJoules[cellIndex] -
                                columns.mantleMassKilograms[cellIndex] * meanSourceSpecificEnergyOffset;
                            if (balancedDelta < 0.0) {
                                const double maximumRemovableEnergy =
                                    std::max(0.0, 0.95 * columns.mantleInternalEnergyJoules[cellIndex]);
                                if (-balancedDelta > maximumRemovableEnergy) {
                                    localScale = std::min(localScale, maximumRemovableEnergy / (-balancedDelta));
                                }
                            }
                        }
                        chunkMinimumPositivityScale[chunkIndex] = localScale;
                    });
                double positivityScale = 1.0;
                for (const double value : chunkMinimumPositivityScale) {
                    positivityScale = std::min(positivityScale, value);
                }

                planetColumns::dispatchDeterministicChunks(
                    cellCount, cellChunkSize, workQueue,
                    [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                            const double balancedDelta =
                                cellRawSourceEnergyDeltaJoules[cellIndex] -
                                columns.mantleMassKilograms[cellIndex] * meanSourceSpecificEnergyOffset;
                            const double updatedEnergy =
                                columns.mantleInternalEnergyJoules[cellIndex] + positivityScale * balancedDelta;
                            columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                            const double mantleMass = columns.mantleMassKilograms[cellIndex];
                            specificEnthalpyJoulesPerKilogram[cellIndex] =
                                mantleMass > 0.0 ? (updatedEnergy / mantleMass) : 0.0;
                        }
                    });
                modifiedMantleEnergy = true;
            }
        }
    }

    // 2. Strictly conservative mass-weighted implicit lateral eddy diffusion committed via exact antisymmetric fluxes.
    bool ranConservativeDiffusion = false;
    const double diffusionLengthSquared =
        upperChannelEnergyFraction * lateralDiffusivitySquareMetersPerSecond * durationSeconds;
    if (diffusionLengthSquared > 1.0 && meanMantleMassPerSquareMeter > 0.0) {
        cellMassWeightsSquareMeters.resize(cellCount);
        enthalpyAnomalyInputJoulesPerKilogram.resize(cellCount);
        diffusedEnthalpyAnomalyJoulesPerKilogram.resize(cellCount);
        chunkMaximumAbsoluteAnomaly.resize(cellChunkCount);
        const double inverseMeanMassPerSquareMeter = 1.0 / meanMantleMassPerSquareMeter;

        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localMaximumAbsoluteAnomaly = 0.0;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    cellMassWeightsSquareMeters[cellIndex] =
                        columns.mantleMassKilograms[cellIndex] * inverseMeanMassPerSquareMeter;
                    const double anomaly =
                        specificEnthalpyJoulesPerKilogram[cellIndex] - meanSpecificEnthalpyJoulesPerKilogram;
                    enthalpyAnomalyInputJoulesPerKilogram[cellIndex] = anomaly;
                    diffusedEnthalpyAnomalyJoulesPerKilogram[cellIndex] = anomaly;
                    localMaximumAbsoluteAnomaly = std::max(localMaximumAbsoluteAnomaly, std::abs(anomaly));
                }
                chunkMaximumAbsoluteAnomaly[chunkIndex] = localMaximumAbsoluteAnomaly;
            });

        double maximumAbsoluteAnomaly = 0.0;
        for (const double value : chunkMaximumAbsoluteAnomaly) {
            maximumAbsoluteAnomaly = std::max(maximumAbsoluteAnomaly, value);
        }

        if (maximumAbsoluteAnomaly > 1.0e-12 * std::max(meanSpecificEnthalpyJoulesPerKilogram, 1.0)) {
            static_cast<void>(sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
                grid, cellMassWeightsSquareMeters, std::sqrt(diffusionLengthSquared),
                enthalpyAnomalyInputJoulesPerKilogram, diffusedEnthalpyAnomalyJoulesPerKilogram, true, workQueue,
                conservativeDiffusionRelativeTolerance));

            const double edgeConductanceScaleKilograms = meanMantleMassPerSquareMeter * diffusionLengthSquared;
            planetColumns::dispatchDeterministicChunks(
                edgeCount, edgeChunkSize, workQueue,
                [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                    for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                        const auto& edge = grid.edges[edgeIndex];
                        if (!(columns.mantleMassKilograms[edge.firstCellIndex] > 0.0) ||
                            !(columns.mantleMassKilograms[edge.secondCellIndex] > 0.0)) {
                            edgeEnergyFluxJoules[edgeIndex] = 0.0;
                            continue;
                        }
                        const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
                        edgeEnergyFluxJoules[edgeIndex] =
                            (edgeConductanceScaleKilograms * geometricFactor) *
                            (diffusedEnthalpyAnomalyJoulesPerKilogram[edge.firstCellIndex] -
                             diffusedEnthalpyAnomalyJoulesPerKilogram[edge.secondCellIndex]);
                    }
                });

            planetColumns::dispatchDeterministicChunks(
                cellCount, cellChunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double energyDelta =
                            detail::gatherAntisymmetricCellEnergyDelta(grid, edgeEnergyFluxJoules, cellIndex);
                        const double updatedEnergy = columns.mantleInternalEnergyJoules[cellIndex] + energyDelta;
                        columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                        const double mantleMass = columns.mantleMassKilograms[cellIndex];
                        columns.mantleTemperatureKelvin[cellIndex] =
                            mantleMass > 0.0 ? planetColumns::invertMantleSpecificEnthalpy(updatedEnergy / mantleMass)
                                                   .temperatureKelvin
                                             : 0.0;
                    }
                });
            ranConservativeDiffusion = true;
            modifiedMantleEnergy = true;
        }
    }

    if (modifiedMantleEnergy && !ranConservativeDiffusion) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                    columns.mantleTemperatureKelvin[cellIndex] =
                        mantleMass > 0.0 ? planetColumns::invertMantleSpecificEnthalpy(
                                               columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                                               .temperatureKelvin
                                         : 0.0;
                }
            });
    }
}

} // namespace derivean::simulation::columnMantle
