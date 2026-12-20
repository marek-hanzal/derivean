// Cohesive parallel sparse Jacobi crustal differentiation owner (~662 lines): mid-ocean ridge decompression basalt
// emplacement, convergent subduction basalt recycling, Kay & Kay (1993) / Krystopowicz & Currie (2013) lower-crustal
// eclogite delamination, Bedard (2006) / Condie (2005) fractal Archean plume TTG proto-craton nucleation, broad
// Stern (2002) overriding-plate arc melt routing via live local buoyancy relief and CompactTectonicsGeometry O(1)
// reverse-slot gather (1T == NT exact), and symmetric ridge elastic-strain reset with exact mass/energy conservation.
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct CrustalDifferentiationWorkspace {
    std::vector<double> baseBasaltDelta;
    std::vector<double> baseFelsicDelta;
    std::vector<double> baseMantleDelta;
    std::vector<double> baseCrustEnergyDelta;
    std::vector<double> baseMantleEnergyDelta;
    std::vector<double> cellFreshRidgeFraction;
    std::vector<double> cellSubductionFelsicRecycleFraction;
    std::vector<double> cellArcFelsicMass;
    std::vector<double> cellCrustSpecificEnergy;
    std::vector<double> cellMantleSpecificEnergy;
    std::vector<double> cellIncomingArcLimiter;
    std::vector<std::array<double, 6U>> cellRawOverridingShare;
    std::vector<std::uint8_t> cellBaseActivityFlags; // 0 = inactive, 1 = ridge, 2 = subduction
    std::vector<std::uint8_t> cellHasOverridingArc;  // 0 = none, 1 = distributes positive overriding arc flux
    std::vector<std::uint8_t> chunkHasActiveArc;
    std::vector<std::uint8_t> chunkHasFreshRidge;
    std::vector<double> chunkRidgeEmplaced;
    std::vector<double> chunkBasaltRecycled;
    std::vector<double> chunkArcProduced;
    std::vector<double> chunkOverflowRecycled;

    void resize(std::uint32_t cellCount, std::size_t chunkCount) {
        if (baseBasaltDelta.size() != cellCount) {
            baseBasaltDelta.resize(cellCount);
            baseFelsicDelta.resize(cellCount);
            baseMantleDelta.resize(cellCount);
            baseCrustEnergyDelta.resize(cellCount);
            baseMantleEnergyDelta.resize(cellCount);
            cellFreshRidgeFraction.resize(cellCount);
            cellSubductionFelsicRecycleFraction.resize(cellCount);
            cellArcFelsicMass.resize(cellCount);
            cellCrustSpecificEnergy.resize(cellCount);
            cellMantleSpecificEnergy.resize(cellCount);
            cellIncomingArcLimiter.resize(cellCount);
            cellRawOverridingShare.resize(cellCount);
            cellBaseActivityFlags.resize(cellCount);
            cellHasOverridingArc.resize(cellCount);
        }
        if (chunkRidgeEmplaced.size() != chunkCount) {
            chunkHasActiveArc.resize(chunkCount);
            chunkHasFreshRidge.resize(chunkCount);
            chunkRidgeEmplaced.resize(chunkCount);
            chunkBasaltRecycled.resize(chunkCount);
            chunkArcProduced.resize(chunkCount);
            chunkOverflowRecycled.resize(chunkCount);
        }
    }
};

inline void recomputeColumnCrustAndMantleTemperaturesWithInverseArea(planetColumns::PlanetColumns& columns,
                                                                     std::uint32_t cellIndex,
                                                                     double inverseAreaPerSquareMeter) noexcept {
    const double mantleMass = columns.mantleMassKilograms[cellIndex];
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double crustMass = basaltMass + felsicMass;

    columns.mantleTemperatureKelvin[cellIndex] =
        columns.mantleInternalEnergyJoules[cellIndex] /
        std::max(mantleMass * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    columns.basaltThicknessMeters[cellIndex] =
        (basaltMass * inverseAreaPerSquareMeter) / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    columns.felsicThicknessMeters[cellIndex] =
        (felsicMass * inverseAreaPerSquareMeter) / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    if (crustMass > 0.0) {
        const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
        const auto state = planetColumns::invertCrustSpecificEnthalpy(
            columns.crustInternalEnergyJoules[cellIndex] / crustMass, felsicFraction);
        columns.crustTemperatureKelvin[cellIndex] = state.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = state.liquidFraction;
    }
}

inline void recomputeColumnCrustAndMantleTemperatures(planetColumns::PlanetColumns& columns,
                                                      std::uint32_t cellIndex) noexcept {
    const double inverseArea = 1.0 / std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, cellIndex, inverseArea);
}

// Standalone Pass 4 helper: symmetric elastic-strain reset across newly emplaced mid-ocean ridge crust using
// compact 8-byte edge endpoints (20x smaller than VoronoiSphereEdge).
inline void applyFreshRidgeElasticStrainReset(planetColumns::PlanetColumns& columns,
                                              const CompactTectonicsGeometry& compactGeometry,
                                              const CrustalDifferentiationWorkspace& workspace,
                                              core::WorkQueue* workQueue = nullptr) {
    const std::size_t edgeCount = columns.edgeCount();
    const auto* endpointsPointer = compactGeometry.edgeEndpoints.data();
    const double* freshRidgePointer = workspace.cellFreshRidgeFraction.data();
    double* elasticStrainPointer = columns.edgeElasticStrain.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto endpoints = endpointsPointer[edgeIndex];
                const double freshRidge =
                    0.5 * (freshRidgePointer[endpoints.firstCellIndex] + freshRidgePointer[endpoints.secondCellIndex]);
                if (freshRidge > 0.0) {
                    elasticStrainPointer[edgeIndex] *= (1.0 - freshRidge);
                }
            }
        });
}

// Parallel order-independent sparse Jacobi differentiation pass (White, McKenzie & O'Nions 1992; Rapp & Watson 1995;
// Moyen & Martin 2012; Ito & Kennedy 1971; Stern 2002; Cloos 1993; Clift & Vannucchi 2004; Stern & Scholl 2010).
// Returns true iff at least one column emplaced fresh ridge crust (so caller can lag or invoke Pass 4 strain reset).
inline bool differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                               double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary,
                                               core::WorkQueue* workQueue = nullptr,
                                               const CompactTectonicsGeometry* externalGeometry = nullptr,
                                               bool applyElasticStrainResetImmediately = true,
                                               double archeanTtgRateFactor = 0.0) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    workspace.resize(cellCount, cellChunkCount);

    std::shared_ptr<const CompactTectonicsGeometry> ownedGeometry;
    const CompactTectonicsGeometry* compactGeometry = externalGeometry;
    if (compactGeometry == nullptr) {
        ownedGeometry = acquireCompactTectonicsGeometry(grid);
        compactGeometry = ownedGeometry.get();
    }

    const double meanMantleTemperature =
        archeanTtgRateFactor > 0.0
            ? planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.mantleTemperatureKelvin, 1600.0, workQueue)
            : 1600.0;
    const auto evaluateSmoothStep = [](double value) noexcept -> double {
        const double clamped = std::clamp(value, 0.0, 1.0);
        return clamped * clamped * (3.0 - 2.0 * clamped);
    };

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = equilibriumRidgeBasaltThicknessMeters;
    const double zeroLiquidSolidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(0.0);

    const std::uint32_t* incidentNeighbors = compactGeometry->cellIncidentNeighbors.data();
    const std::uint8_t* incidentReverseSlots = compactGeometry->cellIncidentReverseSlots.data();

    // Pass 1 (Cells): Sparse read-only evaluation of ridge emplacement, subduction recycling, and raw arc shares.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRidgeEmplaced{};
            world::CompensatedSum localBasaltRecycled{};
            std::uint8_t localHasActiveArc = 0U;
            std::uint8_t localHasFreshRidge = 0U;

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellBaseActivityFlags[cellIndex] = 0U;
                workspace.cellHasOverridingArc[cellIndex] = 0U;
                workspace.cellFreshRidgeFraction[cellIndex] = 0.0;

                const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
                const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
                const double totalCrustThickness = basaltThickness + felsicThickness;
                const double lithosphereThickness = columns.lithosphereThicknessMeters[cellIndex];

                if (ridgeRateFactor > 0.0 && totalCrustThickness < equilibriumRidgeBasaltThicknessMeters &&
                    lithosphereThickness > 1000.0) {
                    const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double missingThickness = equilibriumRidgeBasaltThicknessMeters - totalCrustThickness;
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                    const double emplacedMass =
                        std::min(ridgeRateFactor * missingThickness * basaltDensity * area, 0.10 * mantleMass);
                    if (emplacedMass > 0.0) {
                        const double mantleSpecificEnergy =
                            columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0);
                        const double transferredEnergy = emplacedMass * mantleSpecificEnergy;
                        workspace.baseBasaltDelta[cellIndex] = emplacedMass;
                        workspace.baseFelsicDelta[cellIndex] = 0.0;
                        workspace.baseMantleDelta[cellIndex] = -emplacedMass;
                        workspace.baseCrustEnergyDelta[cellIndex] = transferredEnergy;
                        workspace.baseMantleEnergyDelta[cellIndex] = -transferredEnergy;
                        workspace.cellSubductionFelsicRecycleFraction[cellIndex] = 0.0;
                        workspace.cellArcFelsicMass[cellIndex] = 0.0;
                        workspace.cellBaseActivityFlags[cellIndex] = 1U;
                        world::accumulate(localRidgeEmplaced, emplacedMass);

                        const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                        columns.felsicMassKilograms[cellIndex] + emplacedMass;
                        const double freshRidgeFraction =
                            std::clamp(emplacedMass / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
                        workspace.cellFreshRidgeFraction[cellIndex] = freshRidgeFraction;
                        if (freshRidgeFraction > 0.0) {
                            localHasFreshRidge = 1U;
                        }
                    }
                    continue;
                }

                const double eclogiteMaturityFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
                const double effectiveThreshold =
                    lowerCrustEclogiteAnatexisBasaltThresholdMeters +
                    eclogiteMaturityFraction *
                        (subductionRecyclingBasaltThresholdMeters - lowerCrustEclogiteAnatexisBasaltThresholdMeters);
                const bool needsBasaltSubduction =
                    (subductionRateFactor > 0.0) && (basaltThickness > effectiveThreshold);
                const bool needsFelsicDelamination =
                    (subductionRateFactor > 0.0) && (felsicThickness > lowerCrustDelaminationFelsicThresholdMeters);

                if (!needsBasaltSubduction && !needsFelsicDelamination) {
                    // Hot Archean plume / oceanic-plateau TTG proto-craton nucleation (Bedard 2006; Condie 2005;
                    // Moyen & Martin 2012): strictly gated by hot Archean mantle (> 1750 K), buoyant thermal upwelling
                    // (> +15 K above global mean), and positive fractal lithosphereFabric (> 0.12), yielding irregular
                    // chunky Archean shields conservatively from mantle mass and shutting off as the mantle cools.
                    if (archeanTtgRateFactor > 0.0 && lithosphereThickness > 8'000.0) {
                        const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                        const double archeanTemperatureGate =
                            evaluateSmoothStep((mantleTemperature - archeanTtgMinimumMantleTemperatureKelvin) /
                                               archeanTtgTemperatureRampKelvin);
                        const double plumeUpwellingGate = evaluateSmoothStep(
                            ((mantleTemperature - meanMantleTemperature) - archeanTtgPlumeExcessThresholdKelvin) /
                            archeanTtgPlumeExcessRampKelvin);
                        const double fabricGate = evaluateSmoothStep(
                            (columns.lithosphereFabric[cellIndex] - archeanTtgFabricThreshold) / archeanTtgFabricRamp);
                        const double combinedGate = archeanTemperatureGate * plumeUpwellingGate * fabricGate;
                        if (combinedGate > 1.0e-4) {
                            const double targetTtgThickness = archeanTtgTargetThicknessMeters * fabricGate;
                            if (felsicThickness < targetTtgThickness) {
                                const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
                                const double solidFraction =
                                    liquidFraction == 0.0
                                        ? zeroLiquidSolidFraction
                                        : (1.0 - columnThermal::smoothMeltMobilityFactor(liquidFraction));
                                if (solidFraction > 0.25) {
                                    const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                                    const double missingThickness = targetTtgThickness - felsicThickness;
                                    const double differentiatedMass =
                                        std::min(archeanTtgRateFactor * combinedGate * solidFraction *
                                                     missingThickness * felsicDensity * area,
                                                 0.05 * mantleMass);
                                    if (differentiatedMass > 0.0) {
                                        const double mantleSpecificEnergy =
                                            columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0);
                                        const double transferredEnergy = differentiatedMass * mantleSpecificEnergy;
                                        workspace.baseBasaltDelta[cellIndex] = 0.0;
                                        workspace.baseFelsicDelta[cellIndex] = differentiatedMass;
                                        workspace.baseMantleDelta[cellIndex] = -differentiatedMass;
                                        workspace.baseCrustEnergyDelta[cellIndex] = transferredEnergy;
                                        workspace.baseMantleEnergyDelta[cellIndex] = -transferredEnergy;
                                        workspace.cellSubductionFelsicRecycleFraction[cellIndex] = 0.0;
                                        workspace.cellArcFelsicMass[cellIndex] = 0.0;
                                        workspace.cellBaseActivityFlags[cellIndex] = 3U;
                                    }
                                }
                            }
                        }
                    }
                    continue;
                }

                const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
                const double solidFraction = liquidFraction == 0.0
                                                 ? zeroLiquidSolidFraction
                                                 : (1.0 - columnThermal::smoothMeltMobilityFactor(liquidFraction));
                if (!(solidFraction > 0.05)) {
                    continue;
                }

                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
                const double preSubductionFelsicMass = columns.felsicMassKilograms[cellIndex];
                double totalSubductedBasalt = 0.0;
                if (needsBasaltSubduction) {
                    const double excessThickness = basaltThickness - effectiveThreshold;
                    totalSubductedBasalt =
                        std::min(preSubductionBasaltMass,
                                 subductionRateFactor * solidFraction * excessThickness * basaltDensity * area);
                }

                const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                const double slabLoadCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
                const double deepAnatexisScale =
                    std::clamp((basaltThickness - 0.85 * lowerCrustEclogiteAnatexisBasaltThresholdMeters) /
                                   std::max(0.25 * lowerCrustEclogiteAnatexisBasaltThresholdMeters, 1.0),
                               0.0, 1.0);
                const double deepAnatexisWeight =
                    deepAnatexisScale * deepAnatexisScale * (3.0 - 2.0 * deepAnatexisScale);
                const double effectiveArcConversion =
                    subductionArcFelsicConversionFraction * std::max(slabLoadCoupling, deepAnatexisWeight);
                const double arcFelsicMass = effectiveArcConversion * totalSubductedBasalt;
                const double recycledToMantleMass = totalSubductedBasalt - arcFelsicMass;
                const double preSubductionCrustMass = preSubductionBasaltMass + preSubductionFelsicMass;
                const double crustSpecificEnergy =
                    preSubductionCrustMass > 0.0
                        ? (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass)
                        : 0.0;

                const double subductedBasaltFraction = totalSubductedBasalt / std::max(preSubductionBasaltMass, 1.0);
                constexpr double subductableVeneerThicknessLimitMeters = 2'500.0;
                double veneerSubductability = 0.0;
                if (needsBasaltSubduction && felsicThickness < subductableVeneerThicknessLimitMeters) {
                    const double thinFraction = (subductableVeneerThicknessLimitMeters - felsicThickness) /
                                                subductableVeneerThicknessLimitMeters;
                    veneerSubductability = thinFraction * thinFraction * eclogiteMaturityFraction;
                }
                const double subductionFelsicRecycleFraction =
                    needsBasaltSubduction
                        ? std::clamp(std::max(subductedBasaltFraction * slabLoadCoupling,
                                              0.15 * subductionRateFactor * solidFraction * veneerSubductability),
                                     0.0, 0.95)
                        : 0.0;
                double recycledFelsicMass = preSubductionFelsicMass * subductionFelsicRecycleFraction;

                // Kay & Kay (1993) / Houseman & Molnar (1997) / Krystopowicz & Currie (2013) conservative nonlinear
                // Rayleigh-Taylor lower-crustal eclogite delamination above 48 km felsic crust (~55 km total crust):
                // dt-invariant exponential step accelerating quadratically with excess root thickness so even intense
                // L6 head-on collisions cap physically near ~7-9.5 km instead of piling up 15-20+ km 1-cell walls.
                if (needsFelsicDelamination) {
                    const double excessDelaminationMeters =
                        felsicThickness - lowerCrustDelaminationFelsicThresholdMeters;
                    const double normalizedExcess =
                        excessDelaminationMeters / lowerCrustDelaminationNonlinearExcessScaleMeters;
                    const double baseRetention = std::clamp(1.0 - subductionRateFactor, 1.0e-12, 1.0);
                    const double nonlinearDelaminationRate =
                        1.0 - std::pow(baseRetention, 1.0 + 2.0 * normalizedExcess * normalizedExcess);
                    const double delaminatedFelsicMass = std::min(
                        std::max(0.0, preSubductionFelsicMass - recycledFelsicMass),
                        nonlinearDelaminationRate * solidFraction * excessDelaminationMeters * felsicDensity * area);
                    recycledFelsicMass += delaminatedFelsicMass;
                }
                if (!(totalSubductedBasalt > 0.0) && !(recycledFelsicMass > 0.0)) {
                    continue;
                }
                const double felsicRecycleFraction =
                    preSubductionFelsicMass > 0.0 ? std::clamp(recycledFelsicMass / preSubductionFelsicMass, 0.0, 0.95)
                                                  : 0.0;
                const double recycledEnergy = (recycledToMantleMass + recycledFelsicMass) * crustSpecificEnergy;

                workspace.baseBasaltDelta[cellIndex] = -totalSubductedBasalt;
                workspace.baseFelsicDelta[cellIndex] = -recycledFelsicMass;
                workspace.cellSubductionFelsicRecycleFraction[cellIndex] = felsicRecycleFraction;
                workspace.baseMantleDelta[cellIndex] = recycledToMantleMass + recycledFelsicMass;
                workspace.baseCrustEnergyDelta[cellIndex] = -recycledEnergy;
                workspace.baseMantleEnergyDelta[cellIndex] = recycledEnergy;
                workspace.cellArcFelsicMass[cellIndex] = arcFelsicMass;
                workspace.cellCrustSpecificEnergy[cellIndex] = crustSpecificEnergy;
                workspace.cellBaseActivityFlags[cellIndex] = 2U;
                world::accumulate(localBasaltRecycled, recycledToMantleMass);

                const auto computeLiveLocalBuoyancyHeightMeters = [&](std::uint32_t index) noexcept -> double {
                    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
                    constexpr double basaltBuoyancyFactor =
                        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity;
                    constexpr double felsicBuoyancyFactor =
                        (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity;
                    const double thermalSubsidence = 0.5 * planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                                     std::max(0.0, columns.mantleTemperatureKelvin[index] -
                                                                       columns.surfaceTemperatureKelvin[index]) *
                                                     columns.lithosphereThicknessMeters[index];
                    const double keelLift =
                        (planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter / mantleDensity) *
                        columns.cratonicKeelThicknessMeters[index];
                    return basaltBuoyancyFactor * columns.basaltThicknessMeters[index] +
                           felsicBuoyancyFactor * columns.felsicThicknessMeters[index] -
                           std::max(0.0, thermalSubsidence - keelLift);
                };

                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                double overridingWeightSum = 0.0;
                std::array<double, 6U> overridingWeights{};
                const double selfBuoyancyHeight =
                    computeLiveLocalBuoyancyHeightMeters(static_cast<std::uint32_t>(cellIndex));
                const double slabLoadScale = std::max(slabLoad, 1.0e5);

                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = incidentNeighbors[baseSlot + slot];
                    const double buoyancyAdvantage =
                        std::max(0.0, slabLoad - columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex]);
                    const double elevationAdvantage =
                        std::max(0.0, computeLiveLocalBuoyancyHeightMeters(neighborIndex) - selfBuoyancyHeight);
                    const double overridingBaseWeight = buoyancyAdvantage / slabLoadScale + elevationAdvantage / 1000.0;
                    const double neighborFelsic = columns.felsicThicknessMeters[neighborIndex];
                    // Bounded saturating continental focus (<= 3x) with hydrostatic magmatic arc ceiling at 36 km
                    // felsic (~43 km total arc crust; Profeta et al. 2015; Jagoutz & Kelemen 2015; Ryan 1987) spreads
                    // volcanic-arc magmatism across the overriding margin instead of building 14+ km single-cell arcs.
                    const double continentalFocus =
                        overridingBaseWeight > 0.0 ? (1.0 + 2.0 * (neighborFelsic / (neighborFelsic + 8'000.0))) : 0.0;
                    const double capacityTaper = std::clamp((maximumArcMagmaticFelsicThicknessMeters - neighborFelsic) /
                                                                maximumArcMagmaticFelsicThicknessMeters,
                                                            0.0, 1.0);
                    const double weight = overridingBaseWeight * continentalFocus * capacityTaper;
                    overridingWeights[slot] = weight;
                    overridingWeightSum += weight;
                }
                if (overridingWeightSum > 0.0 && arcFelsicMass > 0.0) {
                    // Emplace 100% of subduction volcanic-arc magma onto the overriding plate wedge (Stern 2002)
                    // rather than dumping un-routed remainder onto the subducting oceanic trench floor.
                    auto& rawShares = workspace.cellRawOverridingShare[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        rawShares[slot] = arcFelsicMass * (overridingWeights[slot] / overridingWeightSum);
                    }
                    workspace.cellHasOverridingArc[cellIndex] = 1U;
                    localHasActiveArc = 1U;
                }
            }

            workspace.chunkHasActiveArc[chunkIndex] = localHasActiveArc;
            workspace.chunkHasFreshRidge[chunkIndex] = localHasFreshRidge;
            workspace.chunkRidgeEmplaced[chunkIndex] = world::combined(localRidgeEmplaced);
            workspace.chunkBasaltRecycled[chunkIndex] = world::combined(localBasaltRecycled);
        });

    bool hasAnyActiveArc = false;
    bool hasAnyFreshRidge = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        hasAnyActiveArc = hasAnyActiveArc || (workspace.chunkHasActiveArc[chunkIndex] != 0U);
        hasAnyFreshRidge = hasAnyFreshRidge || (workspace.chunkHasFreshRidge[chunkIndex] != 0U);
    }

    // Pass 2 (Cells, skipped if no active overriding arc): O(1) reverse-slot gather of incoming arc shares.
    if (hasAnyActiveArc) {
        const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const std::uint32_t receiver = static_cast<std::uint32_t>(cellIndex);
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[receiver];
                    const std::size_t baseSlot = cellIndex * 6U;
                    double totalIncoming = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t sender = incidentNeighbors[baseSlot + slot];
                        if (hasArcPointer[sender] == 0U) {
                            continue;
                        }
                        const std::uint8_t reverseSlot = incidentReverseSlots[baseSlot + slot];
                        totalIncoming += workspace.cellRawOverridingShare[sender][reverseSlot];
                    }
                    if (!(totalIncoming > 0.0)) {
                        workspace.cellIncomingArcLimiter[receiver] = 1.0;
                        continue;
                    }
                    const double receiverArea = std::max(grid.cellAreasSquareMeters[receiver], 1.0);
                    const double receiverCapacity = std::max(0.0, maximumArcMagmaticFelsicThicknessMeters -
                                                                      columns.felsicThicknessMeters[receiver]) *
                                                    felsicDensity * receiverArea;
                    const double mantleMass = columns.mantleMassKilograms[receiver];
                    const double maximumIncoming = std::min(receiverCapacity, 0.10 * mantleMass);
                    workspace.cellIncomingArcLimiter[receiver] =
                        totalIncoming > maximumIncoming ? (maximumIncoming / totalIncoming) : 1.0;
                    workspace.cellMantleSpecificEnergy[receiver] =
                        columns.mantleInternalEnergyJoules[receiver] / std::max(mantleMass, 1.0);
                }
            });
    }

    // Pass 3 (Cells): Gather finalized outgoing + incoming arc transfers and atomically commit active columns.
    const std::uint8_t* baseFlagsPointer = workspace.cellBaseActivityFlags.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArcProduced{};
            world::CompensatedSum localOverflowRecycled{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t selfCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t baseFlag = baseFlagsPointer[selfCell];

                double basaltChange = 0.0;
                double felsicChange = 0.0;
                double mantleChange = 0.0;
                double crustEnergyChange = 0.0;
                double mantleEnergyChange = 0.0;
                double freshRidgeFraction = 0.0;
                double recycleFraction = 0.0;

                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[selfCell];
                const std::size_t baseSlot = cellIndex * 6U;

                if (baseFlag != 0U) {
                    basaltChange = workspace.baseBasaltDelta[selfCell];
                    felsicChange = workspace.baseFelsicDelta[selfCell];
                    mantleChange = workspace.baseMantleDelta[selfCell];
                    crustEnergyChange = workspace.baseCrustEnergyDelta[selfCell];
                    mantleEnergyChange = workspace.baseMantleEnergyDelta[selfCell];
                    if (baseFlag == 1U) {
                        freshRidgeFraction = workspace.cellFreshRidgeFraction[selfCell];
                    } else if (baseFlag == 2U) {
                        recycleFraction = workspace.cellSubductionFelsicRecycleFraction[selfCell];
                        const double arcFelsicMass = workspace.cellArcFelsicMass[selfCell];
                        if (arcFelsicMass > 0.0) {
                            const double selfCrustSpecificEnergy = workspace.cellCrustSpecificEnergy[selfCell];
                            double distributedMass = 0.0;
                            if (hasArcPointer[selfCell] != 0U) {
                                const auto& rawShares = workspace.cellRawOverridingShare[selfCell];
                                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                                    const double rawShare = rawShares[slot];
                                    if (!(rawShare > 0.0)) {
                                        continue;
                                    }
                                    const std::uint32_t neighbor = incidentNeighbors[baseSlot + slot];
                                    const double share = rawShare * workspace.cellIncomingArcLimiter[neighbor];
                                    if (!(share > 0.0)) {
                                        continue;
                                    }
                                    mantleChange += share;
                                    crustEnergyChange -= share * selfCrustSpecificEnergy;
                                    mantleEnergyChange += share * workspace.cellMantleSpecificEnergy[neighbor];
                                    distributedMass += share;
                                }
                            }
                            const double area = std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                            const double localCapacity = std::max(0.0, maximumArcMagmaticFelsicThicknessMeters -
                                                                           columns.felsicThicknessMeters[selfCell]) *
                                                         felsicDensity * area;
                            const double remainingArc = std::max(0.0, arcFelsicMass - distributedMass);
                            // Emplace local anatectic felsic melt ONLY inside already-thickened crust (> 12 km,
                            // lower-crustal delamination/anatexis; Moyen & Martin 2012); any un-routed trench excess
                            // on thin oceanic crust recycles cleanly into the mantle rather than painting a buoyant
                            // felsic veneer onto the subducting ocean floor (Stern 2002; Rapp & Watson 1995).
                            const bool hasLocalAnatecticRoot = columns.felsicThicknessMeters[selfCell] > 12'000.0;
                            const double localFelsic =
                                hasLocalAnatecticRoot ? std::min(remainingArc, localCapacity) : 0.0;
                            const double overflowToMantle = remainingArc - localFelsic;
                            felsicChange += localFelsic;
                            if (overflowToMantle > 0.0) {
                                const double overflowEnergy = overflowToMantle * selfCrustSpecificEnergy;
                                mantleChange += overflowToMantle;
                                crustEnergyChange -= overflowEnergy;
                                mantleEnergyChange += overflowEnergy;
                                world::accumulate(localOverflowRecycled, overflowToMantle);
                            }
                            world::accumulate(localArcProduced, distributedMass + localFelsic);
                        }
                    } else if (baseFlag == 3U) {
                        world::accumulate(localArcProduced, felsicChange);
                    }
                }

                // Gather finalized incoming overriding arc shares via O(1) reverse slot using immutable Pass-1/2 data.
                if (hasAnyActiveArc) {
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t sender = incidentNeighbors[baseSlot + slot];
                        if (hasArcPointer[sender] == 0U) {
                            continue;
                        }
                        const std::uint8_t reverseSlot = incidentReverseSlots[baseSlot + slot];
                        const double rawShare = workspace.cellRawOverridingShare[sender][reverseSlot];
                        if (!(rawShare > 0.0)) {
                            continue;
                        }
                        const double share = rawShare * workspace.cellIncomingArcLimiter[selfCell];
                        if (share > 0.0) {
                            felsicChange += share;
                            mantleChange -= share;
                            crustEnergyChange += share * workspace.cellCrustSpecificEnergy[sender];
                            mantleEnergyChange -= share * workspace.cellMantleSpecificEnergy[selfCell];
                        }
                    }
                }

                if (basaltChange == 0.0 && felsicChange == 0.0 && mantleChange == 0.0 && freshRidgeFraction == 0.0 &&
                    recycleFraction == 0.0) {
                    continue;
                }

                columns.basaltMassKilograms[selfCell] =
                    std::max(0.0, columns.basaltMassKilograms[selfCell] + basaltChange);
                columns.felsicMassKilograms[selfCell] =
                    std::max(0.0, columns.felsicMassKilograms[selfCell] + felsicChange);
                columns.mantleMassKilograms[selfCell] =
                    std::max(1.0, columns.mantleMassKilograms[selfCell] + mantleChange);
                columns.crustInternalEnergyJoules[selfCell] =
                    std::max(0.0, columns.crustInternalEnergyJoules[selfCell] + crustEnergyChange);
                columns.mantleInternalEnergyJoules[selfCell] =
                    std::max(1.0, columns.mantleInternalEnergyJoules[selfCell] + mantleEnergyChange);

                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                if (freshRidgeFraction > 0.0) {
                    const double updatedCrustMassPerArea =
                        (columns.basaltMassKilograms[selfCell] + columns.felsicMassKilograms[selfCell]) * inverseArea;
                    columns.crustAgeSeconds[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.brittleDamage[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] =
                        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] *
                            (1.0 - freshRidgeFraction) +
                        updatedCrustMassPerArea * freshRidgeFraction;
                    columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.lithosphereThicknessMeters[selfCell] =
                        std::max(minimumLithosphereMeters,
                                 columns.lithosphereThicknessMeters[selfCell] * (1.0 - freshRidgeFraction) +
                                     youngRidgeLithosphereThicknessMeters * freshRidgeFraction);
                }
                if (recycleFraction > 0.0) {
                    columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - recycleFraction);
                }
                if (felsicChange > 0.0) {
                    const double addedFelsicMeters = (felsicChange * inverseArea) / felsicDensity;
                    const double newFelsicMeters =
                        (columns.felsicMassKilograms[selfCell] * inverseArea) / felsicDensity;
                    const double updatedCrustMass =
                        columns.basaltMassKilograms[selfCell] + columns.felsicMassKilograms[selfCell];
                    // Magmatic arc emplacement partitions ~50% into deep Moho underplating (locally compensated;
                    // Watts 2001 Ch. 5) and ~50% into upper-crustal volcanic edifice loading that flexes the plate.
                    const double underplateBlend =
                        0.5 * std::clamp(felsicChange / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
                    const double updatedCrustMassPerArea = updatedCrustMass * inverseArea;
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] =
                        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] * (1.0 - underplateBlend) +
                        updatedCrustMassPerArea * underplateBlend;
                    const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
                    const double maturityWeight =
                        (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
                    columns.cratonicKeelThicknessMeters[selfCell] =
                        std::min(maximumCratonicKeelThicknessMeters,
                                 columns.cratonicKeelThicknessMeters[selfCell] +
                                     cratonicKeelPerFelsicThicknessRatio * maturityWeight * addedFelsicMeters);
                }
                recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, selfCell, inverseArea);
                columns.slabPullLoadKilogramsPerSquareMeter[selfCell] =
                    computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, selfCell);
            }
            workspace.chunkArcProduced[chunkIndex] = world::combined(localArcProduced);
            workspace.chunkOverflowRecycled[chunkIndex] = world::combined(localOverflowRecycled);
        });

    summary.ridgeBasaltEmplacedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkRidgeEmplaced);
    summary.subductedBasaltRecycledKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBasaltRecycled) +
        planetColumns::sumDeterministicChunkTotals(workspace.chunkOverflowRecycled);
    summary.arcFelsicProducedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkArcProduced);

    if (applyElasticStrainResetImmediately && hasAnyFreshRidge) {
        applyFreshRidgeElasticStrainReset(columns, *compactGeometry, workspace, workQueue);
    }
    return hasAnyFreshRidge;
}

} // namespace derivean::simulation::columnTectonics
