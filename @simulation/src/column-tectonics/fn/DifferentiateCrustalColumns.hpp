// Cohesive parallel sparse Jacobi crustal differentiation owner (928 lines): mid-ocean ridge decompression mafic
// emplacement, local EOS adiabatic decompression melting beneath buoyant mantle upwellings & thinned rifts (White &
// McKenzie 1995; McKenzie & Bickle 1988; Katz et al. 2003), semigroup-invariant subduction recycling with monotonic
// intact-vs-boundary mobility, Kay & Kay (1993) / Houseman & Molnar (1997) / Krystopowicz & Currie (2013) nonlinear
// RT lower-crustal eclogite delamination, Bedard (2006) / Condie (2005) fractal Archean TTG proto-craton nucleation,
// and backstop-confined Stern (2002) / Profeta et al. (2015) overriding-plate arc melt routing via live local buoyancy
// relief and O(1) reverse-slot gather (1T == NT exact, exact conservation).
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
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
    static constexpr std::uint8_t activityRidgeBit = 1U << 0U;
    static constexpr std::uint8_t activitySubductionBit = 1U << 1U;
    static constexpr std::uint8_t activityArcheanTtgBit = 1U << 2U;
    static constexpr std::uint8_t activityDecompressionMeltBit = 1U << 3U;

    std::vector<double> baseBasaltDelta;
    std::vector<double> baseFelsicDelta;
    std::vector<double> baseMantleDelta;
    std::vector<double> baseCrustEnergyDelta;
    std::vector<double> baseMantleEnergyDelta;
    std::vector<double> cellFreshRidgeFraction;
    std::vector<double> cellDecompressionMeltMass;
    std::vector<double> cellArcheanTtgMass;
    std::vector<double> cellSubductionFelsicRecycleFraction;
    std::vector<double> cellSurfaceRecycleFraction;
    std::vector<double> cellArcFelsicMass;
    std::vector<double> cellSelfArcCeilingMeters;
    std::vector<double> cellCrustSpecificEnergy;
    std::vector<double> cellMantleSpecificEnergy;
    std::vector<double> cellIncomingArcLimiter;
    std::vector<std::array<double, 6U>> cellRawOverridingShare;
    std::vector<std::uint8_t> cellBaseActivityFlags; // Bitmask of activity*Bit flags
    std::vector<std::uint8_t> cellHasOverridingArc;  // 0 = none, 1 = distributes positive overriding arc flux
    std::vector<std::uint8_t> chunkHasActiveArc;
    std::vector<double> chunkRidgeEmplaced;
    std::vector<double> chunkDecompressionMeltEmplaced;
    std::vector<double> chunkAmbientReferenceWeightedTemperature;
    std::vector<double> chunkAmbientReferenceWeight;
    std::vector<double> chunkBasaltRecycled;
    std::vector<double> chunkArcProduced;
    std::vector<double> chunkArcheanTtgProduced;
    std::vector<double> chunkOverflowRecycled;

    void resize(std::uint32_t cellCount, std::size_t chunkCount) {
        if (baseBasaltDelta.size() != cellCount) {
            baseBasaltDelta.resize(cellCount);
            baseFelsicDelta.resize(cellCount);
            baseMantleDelta.resize(cellCount);
            baseCrustEnergyDelta.resize(cellCount);
            baseMantleEnergyDelta.resize(cellCount);
            cellFreshRidgeFraction.resize(cellCount);
            cellDecompressionMeltMass.resize(cellCount);
            cellArcheanTtgMass.resize(cellCount);
            cellSubductionFelsicRecycleFraction.resize(cellCount);
            cellSurfaceRecycleFraction.resize(cellCount);
            cellArcFelsicMass.resize(cellCount);
            cellSelfArcCeilingMeters.resize(cellCount);
            cellCrustSpecificEnergy.resize(cellCount);
            cellMantleSpecificEnergy.resize(cellCount);
            cellIncomingArcLimiter.resize(cellCount);
            cellRawOverridingShare.resize(cellCount);
            cellBaseActivityFlags.resize(cellCount);
            cellHasOverridingArc.resize(cellCount);
        }
        if (chunkRidgeEmplaced.size() != chunkCount) {
            chunkHasActiveArc.resize(chunkCount);
            chunkRidgeEmplaced.resize(chunkCount);
            chunkDecompressionMeltEmplaced.resize(chunkCount);
            chunkAmbientReferenceWeightedTemperature.resize(chunkCount);
            chunkAmbientReferenceWeight.resize(chunkCount);
            chunkBasaltRecycled.resize(chunkCount);
            chunkArcProduced.resize(chunkCount);
            chunkArcheanTtgProduced.resize(chunkCount);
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
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;

    columns.mantleTemperatureKelvin[cellIndex] =
        mantleMass > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                  .temperatureKelvin
            : 0.0;
    columns.basaltThicknessMeters[cellIndex] =
        (basaltMass * inverseAreaPerSquareMeter) / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    columns.felsicThicknessMeters[cellIndex] =
        (felsicMass * inverseAreaPerSquareMeter) / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    if (crustMass > 0.0) {
        const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
        const double ironFraction = std::clamp(surfaceIronMass / crustMass, 0.0, 1.0);
        const auto state = planetColumns::invertCrustSpecificEnthalpy(
            columns.crustInternalEnergyJoules[cellIndex] / crustMass, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[cellIndex] = state.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = state.liquidFraction;
    }
}

inline void recomputeColumnCrustAndMantleTemperatures(planetColumns::PlanetColumns& columns,
                                                      std::uint32_t cellIndex) noexcept {
    const double inverseArea = 1.0 / std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, cellIndex, inverseArea);
}

// Parallel order-independent sparse Jacobi differentiation pass (White, McKenzie & O'Nions 1992; White & McKenzie
// 1995; McKenzie & Bickle 1988; Katz, Spiegelman & Langmuir 2003; Rapp & Watson 1995; Moyen & Martin 2012; Ito &
// Kennedy 1971; Stern 2002; Profeta et al. 2015; Cloos 1993; Clift & Vannucchi 2004; Stern & Scholl 2010; Detrick &
// Crough 1978).
inline void differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                               double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary,
                                               core::WorkQueue* workQueue = nullptr,
                                               const CompactTectonicsGeometry* externalGeometry = nullptr,
                                               double archeanTtgRateFactor = 0.0,
                                               double decompressionMeltRateFactor = 0.0,
                                               ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr) {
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

    double meanMantleTemperature = 1600.0;
    double ambientReferenceMantleTemperature = 1600.0;
    if (archeanTtgRateFactor > 0.0 || decompressionMeltRateFactor > 0.0) {
        meanMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);
        if (decompressionMeltRateFactor > 0.0) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localWeightedTemperature{};
                    world::CompensatedSum localWeight{};
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double felsicRatio =
                            columns.felsicThicknessMeters[cellIndex] / decompressionAmbientReferenceFelsicScaleMeters;
                        const double smoothWeight =
                            grid.cellSolidAnglesSteradians[cellIndex] / (1.0 + felsicRatio * felsicRatio);
                        world::accumulate(localWeightedTemperature,
                                          smoothWeight * columns.mantleTemperatureKelvin[cellIndex]);
                        world::accumulate(localWeight, smoothWeight);
                    }
                    workspace.chunkAmbientReferenceWeightedTemperature[chunkIndex] =
                        world::combined(localWeightedTemperature);
                    workspace.chunkAmbientReferenceWeight[chunkIndex] = world::combined(localWeight);
                });
            const double totalReferenceWeight =
                planetColumns::sumDeterministicChunkTotals(workspace.chunkAmbientReferenceWeight);
            ambientReferenceMantleTemperature =
                totalReferenceWeight > 0.0
                    ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkAmbientReferenceWeightedTemperature) /
                       totalReferenceWeight)
                    : meanMantleTemperature;
        }
    }
    const auto evaluateSmoothStep = [](double value) noexcept -> double {
        const double clamped = std::clamp(value, 0.0, 1.0);
        return clamped * clamped * (3.0 - 2.0 * clamped);
    };

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = equilibriumRidgeBasaltThicknessMeters;
    const double surfaceGravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double zeroLiquidSolidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(0.0);

    const std::uint32_t* incidentNeighbors = compactGeometry->cellIncidentNeighbors.data();
    const std::uint8_t* incidentReverseSlots = compactGeometry->cellIncidentReverseSlots.data();
    const auto computeNeighborMeanFelsicMeters = [&](std::uint32_t columnIndex) noexcept -> double {
        const std::uint8_t count = grid.cellPolygonVertexCounts[columnIndex];
        if (count == 0U) {
            return 0.0;
        }
        const std::size_t base = static_cast<std::size_t>(columnIndex) * 6U;
        double sumMeters = 0.0;
        for (std::uint8_t slot = 0U; slot < count; ++slot) {
            sumMeters += columns.felsicThicknessMeters[incidentNeighbors[base + slot]];
        }
        return sumMeters / static_cast<double>(count);
    };

    // Pass 1 (Cells): Sparse read-only evaluation of ridge/decompression melt, TTG, subduction recycling, and arcs.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRidgeEmplaced{};
            world::CompensatedSum localDecompressionEmplaced{};
            world::CompensatedSum localBasaltRecycled{};
            std::uint8_t localHasActiveArc = 0U;

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellBaseActivityFlags[cellIndex] = 0U;
                workspace.cellHasOverridingArc[cellIndex] = 0U;
                workspace.cellFreshRidgeFraction[cellIndex] = 0.0;
                workspace.cellDecompressionMeltMass[cellIndex] = 0.0;
                workspace.cellArcheanTtgMass[cellIndex] = 0.0;
                workspace.cellSubductionFelsicRecycleFraction[cellIndex] = 0.0;
                workspace.cellSurfaceRecycleFraction[cellIndex] = 0.0;
                workspace.cellArcFelsicMass[cellIndex] = 0.0;
                workspace.cellSelfArcCeilingMeters[cellIndex] = 0.0;

                const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
                const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
                const double totalCrustThickness = basaltThickness + felsicThickness;
                const double lithosphereThickness = columns.lithosphereThicknessMeters[cellIndex];
                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double mantleSpecificEnergy =
                    columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0);

                double localBasaltDelta = 0.0;
                double localFelsicDelta = 0.0;
                double localMantleDelta = 0.0;
                double localCrustEnergyDelta = 0.0;
                double localMantleEnergyDelta = 0.0;
                std::uint8_t activityMask = 0U;

                // 1. Passive mid-ocean ridge decompression replenishment gated strictly on physical adiabatic
                //    decompression melting of upwelling mantle at (T_m, H_ridge, g) (McKenzie & Bickle 1988; White,
                //    McKenzie & O'Nions 1992; Stolper et al. 1981): cold sub-solidus planets (e.g. 1000 K Moon/Mars)
                //    produce exact 0 m ridge basalt while 1600 K Earth mantle generates ~7 km oceanic basalt crust.
                double postRidgeBasaltThickness = basaltThickness;
                if (ridgeRateFactor > 0.0 && totalCrustThickness < equilibriumRidgeBasaltThicknessMeters &&
                    lithosphereThickness > 1000.0) {
                    const double physicalRidgeMeltMeters = computeAdiabaticDecompressionMeltMeters(
                        columns.mantleTemperatureKelvin[cellIndex], youngRidgeLithosphereThicknessMeters,
                        basaltThickness, felsicThickness, surfaceGravity);
                    const double ridgeTargetBasaltThicknessMeters =
                        std::min(equilibriumRidgeBasaltThicknessMeters, physicalRidgeMeltMeters);
                    if (totalCrustThickness < ridgeTargetBasaltThicknessMeters) {
                        const double missingThickness = ridgeTargetBasaltThicknessMeters - totalCrustThickness;
                        const double emplacedMass =
                            std::min(ridgeRateFactor * missingThickness * basaltDensity * area, 0.10 * mantleMass);
                        if (emplacedMass > 0.0) {
                            const double transferredEnergy = emplacedMass * mantleSpecificEnergy;
                            localBasaltDelta += emplacedMass;
                            localMantleDelta -= emplacedMass;
                            localCrustEnergyDelta += transferredEnergy;
                            localMantleEnergyDelta -= transferredEnergy;
                            activityMask |= CrustalDifferentiationWorkspace::activityRidgeBit;
                            world::accumulate(localRidgeEmplaced, emplacedMass);

                            const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                            columns.felsicMassKilograms[cellIndex] +
                                                            columns.surfaceIronMassKilograms[cellIndex] + emplacedMass;
                            workspace.cellFreshRidgeFraction[cellIndex] =
                                std::clamp(emplacedMass / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
                            postRidgeBasaltThickness += (emplacedMass / area) / basaltDensity;
                        }
                    }
                }

                const double eclogiteMaturityFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
                const double effectiveThreshold =
                    lowerCrustEclogiteAnatexisBasaltThresholdMeters +
                    eclogiteMaturityFraction *
                        (subductionRecyclingBasaltThresholdMeters - lowerCrustEclogiteAnatexisBasaltThresholdMeters);
                const double effectiveThermalLid =
                    lithosphereThickness + columns.cratonicKeelThicknessMeters[cellIndex];
                const double decompressionExcessMeters =
                    (decompressionMeltRateFactor > 0.0 && lithosphereThickness > 1000.0)
                        ? computeBuoyantDecompressionMeltExcessMeters(
                              columns.mantleTemperatureKelvin[cellIndex], ambientReferenceMantleTemperature,
                              effectiveThermalLid, basaltThickness, felsicThickness, surfaceGravity)
                        : 0.0;
                const double baselineRidgeBasaltMeters =
                    std::max(0.0, equilibriumRidgeBasaltThicknessMeters - felsicThickness);
                const double decompressionTargetBasaltMeters =
                    decompressionExcessMeters > 0.0 ? (baselineRidgeBasaltMeters + decompressionExcessMeters) : 0.0;
                const double effectiveRecyclingThreshold =
                    std::max(effectiveThreshold, decompressionTargetBasaltMeters);
                const bool needsBasaltSubduction =
                    (subductionRateFactor > 0.0) && (basaltThickness > effectiveRecyclingThreshold);
                const bool needsFelsicDelamination =
                    (subductionRateFactor > 0.0) && (felsicThickness > lowerCrustDelaminationFelsicThresholdMeters);

                const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
                const double solidFraction = liquidFraction == 0.0
                                                 ? zeroLiquidSolidFraction
                                                 : (1.0 - columnThermal::smoothMeltMobilityFactor(liquidFraction));

                // 2. Buoyant mantle-upwelling & thinned-rift adiabatic decompression melting (White & McKenzie 1995;
                //    McKenzie & Bickle 1988; Katz et al. 2003): evaluated jointly with ridge replenishment (zero 7 km
                //    rift cliff), strictly zero when sub-solidus, and semigroup-invariant in solidFraction.
                if (!needsBasaltSubduction && !needsFelsicDelamination) {
                    const double missingDecompressionBasalt =
                        decompressionExcessMeters > 0.0
                            ? std::min(decompressionExcessMeters,
                                       std::max(0.0, decompressionTargetBasaltMeters - postRidgeBasaltThickness))
                            : 0.0;
                    if (missingDecompressionBasalt > 0.0 && solidFraction > 0.10) {
                        const double remainingMantleMass = std::max(0.0, mantleMass + localMantleDelta);
                        const double decompressionRetention =
                            std::clamp(1.0 - decompressionMeltRateFactor, 1.0e-12, 1.0);
                        const double effectiveDecompressionFraction =
                            1.0 - std::pow(decompressionRetention, solidFraction);
                        const double emplacedMass =
                            std::min(effectiveDecompressionFraction * missingDecompressionBasalt * basaltDensity * area,
                                     0.05 * remainingMantleMass);
                        if (emplacedMass > 0.0) {
                            const double transferredEnergy = emplacedMass * mantleSpecificEnergy;
                            localBasaltDelta += emplacedMass;
                            localMantleDelta -= emplacedMass;
                            localCrustEnergyDelta += transferredEnergy;
                            localMantleEnergyDelta -= transferredEnergy;
                            workspace.cellDecompressionMeltMass[cellIndex] = emplacedMass;
                            activityMask |= CrustalDifferentiationWorkspace::activityDecompressionMeltBit;
                            world::accumulate(localDecompressionEmplaced, emplacedMass);
                        }
                    }
                }

                // 3. Hot early-Archean upwelling TTG proto-craton nucleation (Bedard 2006; Condie 2005; Moyen &
                //    Martin 2012): strictly gated by hot Archean mantle (> 1810 K), buoyant upwelling (> +25 K above
                //    global mean), and sharp fractal fabric peaks (> 0.40). Evaluated independently of
                //    needsBasaltSubduction so relaxing Archean mafic plateaus never starve proto-craton growth.
                if (!needsFelsicDelamination && archeanTtgRateFactor > 0.0 && lithosphereThickness > 8'000.0 &&
                    solidFraction > 0.25) {
                    const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                    const double archeanTemperatureGate =
                        evaluateSmoothStep((mantleTemperature - archeanTtgMinimumMantleTemperatureKelvin) /
                                           archeanTtgTemperatureRampKelvin);
                    const double plumeUpwellingGate = evaluateSmoothStep(
                        ((mantleTemperature - meanMantleTemperature) - archeanTtgPlumeExcessThresholdKelvin) /
                        archeanTtgPlumeExcessRampKelvin);
                    const double fabricValue = columns.lithosphereFabric[cellIndex];
                    const double fabricGate =
                        evaluateSmoothStep((fabricValue - archeanTtgFabricThreshold) / archeanTtgFabricRamp);
                    // Require a physical mafic basalt precursor for Archean TTG partial melting (Bedard 2006; Moyen &
                    // Martin 2012): smoothly scales from exact 0.0 at 0 m basalt to 1.0 across a mature mafic plateau.
                    const double basaltPrecursorGate =
                        evaluateSmoothStep(basaltThickness / archeanTtgBasaltPrecursorSaturationMeters);
                    const double combinedGate =
                        archeanTemperatureGate * plumeUpwellingGate * fabricGate * basaltPrecursorGate;
                    if (combinedGate > 1.0e-4) {
                        const double fractalExcess = std::clamp((fabricValue - archeanTtgFabricThreshold) /
                                                                    std::max(1.0 - archeanTtgFabricThreshold, 0.1),
                                                                0.0, 1.0);
                        const double targetTtgThickness =
                            archeanTtgTargetThicknessMeters * fabricGate * (0.45 + 0.55 * fractalExcess);
                        if (felsicThickness < targetTtgThickness) {
                            const double remainingMantleMass = std::max(0.0, mantleMass + localMantleDelta);
                            const double missingThickness = targetTtgThickness - felsicThickness;
                            const double differentiatedMass =
                                std::min(archeanTtgRateFactor * combinedGate * solidFraction * missingThickness *
                                             felsicDensity * area,
                                         0.05 * remainingMantleMass);
                            if (differentiatedMass > 0.0) {
                                const double transferredEnergy = differentiatedMass * mantleSpecificEnergy;
                                localFelsicDelta += differentiatedMass;
                                localMantleDelta -= differentiatedMass;
                                localCrustEnergyDelta += transferredEnergy;
                                localMantleEnergyDelta -= transferredEnergy;
                                workspace.cellArcheanTtgMass[cellIndex] = differentiatedMass;
                                activityMask |= CrustalDifferentiationWorkspace::activityArcheanTtgBit;
                            }
                        }
                    }
                }

                // 4. Convergent subduction recycling, deep-Moho eclogite anatexis, and nonlinear RT delamination.
                if ((needsBasaltSubduction || needsFelsicDelamination) && solidFraction > 0.05) {
                    const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
                    const double preSubductionFelsicMass = columns.felsicMassKilograms[cellIndex];
                    const double baseRetention = std::clamp(1.0 - subductionRateFactor, 1.0e-12, 1.0);
                    double totalSubductedBasalt = 0.0;
                    if (needsBasaltSubduction) {
                        const double excessThickness = basaltThickness - effectiveRecyclingThreshold;
                        const double startMobility =
                            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], totalCrustThickness);
                        const double minimumPossibleTotalCrust = std::max(0.0, totalCrustThickness - excessThickness);
                        const double endMobility =
                            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], minimumPossibleTotalCrust);
                        double remainingExcessMeters = excessThickness;
                        if (std::abs(endMobility - startMobility) <= 1.0e-12) {
                            remainingExcessMeters *= std::pow(baseRetention, startMobility * solidFraction);
                        } else {
                            // 4-stage 2nd-order exponential-midpoint sub-integration across the 24-34 km deep-Moho
                            // mobility ramp keeps 1x5 Myr vs 4x1.25 Myr substep drift below ~30 m (~3 m isostatic).
                            constexpr std::uint32_t stageCount = 4U;
                            const double stageExponentScale = solidFraction / static_cast<double>(stageCount);
                            const double fixedBaseCrust = totalCrustThickness - excessThickness;
                            for (std::uint32_t stage = 0U; stage < stageCount; ++stage) {
                                const double stageMobility = computeCrustRecyclingMobility(
                                    columns.brittleDamage[cellIndex], fixedBaseCrust + remainingExcessMeters);
                                const double midpointExcess =
                                    remainingExcessMeters *
                                    std::pow(baseRetention, 0.5 * stageMobility * stageExponentScale);
                                const double midpointMobility = computeCrustRecyclingMobility(
                                    columns.brittleDamage[cellIndex], fixedBaseCrust + midpointExcess);
                                remainingExcessMeters *= std::pow(baseRetention, midpointMobility * stageExponentScale);
                            }
                        }
                        const double removedExcessMeters = std::max(0.0, excessThickness - remainingExcessMeters);
                        totalSubductedBasalt =
                            std::min(preSubductionBasaltMass, removedExcessMeters * basaltDensity * area);
                    }

                    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                    const double slabLoadCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
                    const double damageRatio =
                        std::clamp(columns.brittleDamage[cellIndex] / recyclingBoundaryDamageScale, 0.0, 1.0);
                    const double boundaryDamageWeight = damageRatio * damageRatio * (3.0 - 2.0 * damageRatio);
                    // Gate mafic arc/anatectic felsic differentiation strictly on (a) damaged convergent plate
                    // boundaries (subducting slab pull OR thickened > 9.35-12.1 km basalt in active Archean/Proterozoic
                    // convergent zones, both multiplied by boundaryDamageWeight) OR (b) deep eclogite Moho pressure
                    // (> 24-34 km total crust, ~0.68-0.95 GPa; Rapp & Watson 1995), so intact drifting 10-19 km oceanic
                    // plateaus (damage == 0, totalCrust < 24 km) produce exact 0.0 spurious arc felsic and keels.
                    const double boundaryBasaltAnatexisScale =
                        std::clamp((basaltThickness - 0.85 * lowerCrustEclogiteAnatexisBasaltThresholdMeters) /
                                       std::max(0.25 * lowerCrustEclogiteAnatexisBasaltThresholdMeters, 1.0),
                                   0.0, 1.0);
                    const double boundaryBasaltAnatexisWeight = boundaryDamageWeight * boundaryBasaltAnatexisScale *
                                                                boundaryBasaltAnatexisScale *
                                                                (3.0 - 2.0 * boundaryBasaltAnatexisScale);
                    const double deepMohoAnatexisScale =
                        std::clamp((totalCrustThickness - deepMohoEclogiteTotalCrustThresholdMeters) /
                                       std::max(deepMohoEclogiteTotalCrustRampMeters, 1.0),
                                   0.0, 1.0);
                    const double deepAnatexisWeight =
                        deepMohoAnatexisScale * deepMohoAnatexisScale * (3.0 - 2.0 * deepMohoAnatexisScale);
                    const double effectiveArcConversion =
                        subductionArcFelsicConversionFraction *
                        std::max(std::max(slabLoadCoupling * boundaryDamageWeight, boundaryBasaltAnatexisWeight),
                                 deepAnatexisWeight);
                    const double arcFelsicMass = effectiveArcConversion * totalSubductedBasalt;
                    const double recycledToMantleMass = totalSubductedBasalt - arcFelsicMass;
                    const double preSubductionCrustMass =
                        preSubductionBasaltMass + preSubductionFelsicMass + columns.surfaceIronMassKilograms[cellIndex];
                    const double crustSpecificEnergy =
                        preSubductionCrustMass > 0.0
                            ? (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass)
                            : 0.0;

                    const double subductedBasaltFraction =
                        totalSubductedBasalt / std::max(preSubductionBasaltMass, 1.0);
                    constexpr double subductableVeneerThicknessLimitMeters = 2'500.0;
                    double veneerSubductability = 0.0;
                    if (needsBasaltSubduction && felsicThickness < subductableVeneerThicknessLimitMeters) {
                        const double thinFraction = (subductableVeneerThicknessLimitMeters - felsicThickness) /
                                                    subductableVeneerThicknessLimitMeters;
                        // Pelagic veneer subduction requires active slab negative buoyancy or a damaged convergent
                        // boundary so intact Archean upwelling proto-cratons are not recycled into the mantle.
                        veneerSubductability = thinFraction * thinFraction * eclogiteMaturityFraction *
                                               std::max(slabLoadCoupling, boundaryDamageWeight);
                    }
                    const double subductionFelsicRecycleFraction =
                        needsBasaltSubduction
                            ? std::clamp(std::max(subductedBasaltFraction * slabLoadCoupling,
                                                  0.15 * subductionRateFactor * solidFraction * veneerSubductability),
                                         0.0, 0.95)
                            : 0.0;
                    double recycledFelsicMass = preSubductionFelsicMass * subductionFelsicRecycleFraction;

                    // Kay & Kay (1993) / Houseman & Molnar (1997) / Krystopowicz & Currie (2013) conservative nonlinear
                    // Rayleigh-Taylor lower-crustal eclogite delamination above 48 km felsic crust (~55 km total
                    // crust): exact closed-form Bernoulli ODE solution for dx/du = -x * (1 + 2*(x/S)^2) with
                    // u = f_solid*dt/tau, strictly semigroup-invariant to advection substepCount.
                    if (needsFelsicDelamination) {
                        const double excessDelaminationMeters =
                            felsicThickness - lowerCrustDelaminationFelsicThresholdMeters;
                        const double normalizedExcess =
                            excessDelaminationMeters / lowerCrustDelaminationNonlinearExcessScaleMeters;
                        const double decayFactor = std::pow(baseRetention, solidFraction);
                        const double decayFactorSquared = decayFactor * decayFactor;
                        const double remainingExcessMeters =
                            (excessDelaminationMeters * decayFactor) /
                            std::sqrt(1.0 + 2.0 * normalizedExcess * normalizedExcess * (1.0 - decayFactorSquared));
                        const double removedExcessMeters =
                            std::max(0.0, excessDelaminationMeters - remainingExcessMeters);
                        const double delaminatedFelsicMass =
                            std::min(std::max(0.0, preSubductionFelsicMass - recycledFelsicMass),
                                     removedExcessMeters * felsicDensity * area);
                        recycledFelsicMass += delaminatedFelsicMass;
                    }
                    if (totalSubductedBasalt > 0.0 || recycledFelsicMass > 0.0) {
                        const double felsicRecycleFraction =
                            preSubductionFelsicMass > 0.0
                                ? std::clamp(recycledFelsicMass / preSubductionFelsicMass, 0.0, 0.95)
                                : 0.0;
                        const double recycledEnergy = (recycledToMantleMass + recycledFelsicMass) * crustSpecificEnergy;

                        localBasaltDelta -= totalSubductedBasalt;
                        localFelsicDelta -= recycledFelsicMass;
                        localMantleDelta += recycledToMantleMass + recycledFelsicMass;
                        localCrustEnergyDelta -= recycledEnergy;
                        localMantleEnergyDelta += recycledEnergy;
                        workspace.cellSubductionFelsicRecycleFraction[cellIndex] = felsicRecycleFraction;
                        workspace.cellSurfaceRecycleFraction[cellIndex] = std::clamp(
                            (totalSubductedBasalt + recycledFelsicMass) / std::max(preSubductionCrustMass, 1.0), 0.0,
                            1.0);
                        workspace.cellArcFelsicMass[cellIndex] = arcFelsicMass;
                        workspace.cellSelfArcCeilingMeters[cellIndex] =
                            arcFelsicMass > 0.0
                                ? computeConfinedMagmaticFelsicCeilingMeters(
                                      computeNeighborMeanFelsicMeters(static_cast<std::uint32_t>(cellIndex)))
                                : 0.0;
                        workspace.cellCrustSpecificEnergy[cellIndex] = crustSpecificEnergy;
                        activityMask |= CrustalDifferentiationWorkspace::activitySubductionBit;
                        world::accumulate(localBasaltRecycled, recycledToMantleMass);

                        const auto computeLiveLocalBuoyancyHeightMeters = [&](std::uint32_t index) noexcept -> double {
                            constexpr double mantleDensity =
                                planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
                            constexpr double basaltBuoyancyFactor =
                                (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) /
                                mantleDensity;
                            constexpr double felsicBuoyancyFactor =
                                (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) /
                                mantleDensity;
                            const double thermalSubsidence =
                                0.5 * planetColumns::mantleThermalExpansionCoefficientPerKelvin *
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
                            const double overridingBaseWeight =
                                buoyancyAdvantage / slabLoadScale + elevationAdvantage / 1000.0;
                            const double neighborFelsic = columns.felsicThicknessMeters[neighborIndex];
                            const double neighborArcCeilingMeters = computeConfinedMagmaticFelsicCeilingMeters(
                                computeNeighborMeanFelsicMeters(neighborIndex));
                            // Bounded saturating continental focus (<= 3x) with lateral-backstop-confined hydrostatic
                            // magmatic ceiling (18 km unconfined -> 30 km continental margin; Stern 2002; Profeta et
                            // al. 2015; Ryan 1987) prevents isolated 1-cell oceanic arcs from towering to +7.5 km.
                            const double continentalFocus =
                                overridingBaseWeight > 0.0 ? (1.0 + 2.0 * (neighborFelsic / (neighborFelsic + 8'000.0)))
                                                           : 0.0;
                            const double capacityTaper = std::clamp((neighborArcCeilingMeters - neighborFelsic) /
                                                                        std::max(neighborArcCeilingMeters, 1.0),
                                                                    0.0, 1.0);
                            const double weight = overridingBaseWeight * continentalFocus * capacityTaper;
                            overridingWeights[slot] = weight;
                            overridingWeightSum += weight;
                        }
                        if (overridingWeightSum > 0.0 && arcFelsicMass > 0.0) {
                            // Emplace 100% of subduction volcanic-arc magma onto the overriding plate wedge (Stern
                            // 2002) rather than dumping un-routed remainder onto the subducting oceanic trench floor.
                            auto& rawShares = workspace.cellRawOverridingShare[cellIndex];
                            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                                rawShares[slot] = arcFelsicMass * (overridingWeights[slot] / overridingWeightSum);
                            }
                            workspace.cellHasOverridingArc[cellIndex] = 1U;
                            localHasActiveArc = 1U;
                        }
                    }
                }

                if (activityMask != 0U) {
                    workspace.baseBasaltDelta[cellIndex] = localBasaltDelta;
                    workspace.baseFelsicDelta[cellIndex] = localFelsicDelta;
                    workspace.baseMantleDelta[cellIndex] = localMantleDelta;
                    workspace.baseCrustEnergyDelta[cellIndex] = localCrustEnergyDelta;
                    workspace.baseMantleEnergyDelta[cellIndex] = localMantleEnergyDelta;
                    workspace.cellBaseActivityFlags[cellIndex] = activityMask;
                }
            }

            workspace.chunkHasActiveArc[chunkIndex] = localHasActiveArc;
            workspace.chunkRidgeEmplaced[chunkIndex] = world::combined(localRidgeEmplaced);
            workspace.chunkDecompressionMeltEmplaced[chunkIndex] = world::combined(localDecompressionEmplaced);
            workspace.chunkBasaltRecycled[chunkIndex] = world::combined(localBasaltRecycled);
        });

    bool hasAnyActiveArc = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        hasAnyActiveArc = hasAnyActiveArc || (workspace.chunkHasActiveArc[chunkIndex] != 0U);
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
                    const double receiverArcCeilingMeters =
                        computeConfinedMagmaticFelsicCeilingMeters(computeNeighborMeanFelsicMeters(receiver));
                    const double receiverCapacity =
                        std::max(0.0, (receiverArcCeilingMeters - columns.felsicThicknessMeters[receiver]) *
                                              felsicDensity * receiverArea -
                                          workspace.cellArcheanTtgMass[receiver]);
                    const double mantleMass = columns.mantleMassKilograms[receiver];
                    const double maximumIncoming = std::min(receiverCapacity, 0.10 * mantleMass);
                    workspace.cellIncomingArcLimiter[receiver] =
                        totalIncoming > maximumIncoming ? (maximumIncoming / totalIncoming) : 1.0;
                    workspace.cellMantleSpecificEnergy[receiver] =
                        columns.mantleInternalEnergyJoules[receiver] / std::max(mantleMass, 1.0);
                }
            });
    }

    // Pass 3 (Cells): Gather finalized incoming + outgoing arc transfers jointly under one ceiling and atomically
    // commit.
    const std::uint8_t* baseFlagsPointer = workspace.cellBaseActivityFlags.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArcProduced{};
            world::CompensatedSum localArcheanTtgProduced{};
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
                double decompressionMeltMass = 0.0;
                double recycleFraction = 0.0;
                double surfaceRecycleFraction = 0.0;
                double incomingArcFelsicMass = 0.0;
                double archeanTtgMass = 0.0;

                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[selfCell];
                const std::size_t baseSlot = cellIndex * 6U;

                // Gather finalized incoming overriding arc shares FIRST so local anatexis shares the same remaining
                // magmatic ceiling capacity without double-counting receiverCapacity.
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
                            // Credit overriding-plate volcanic arc felsic magma with hot mantle-wedge magmatic
                            // enthalpy (drawn conservatively from receiver's mantle reservoir: deltaCrustE +
                            // deltaMantleE == 0 identically) rather than cold ~400 K subducted slab crust enthalpy.
                            const double magmaticArcEnergyJoules = share * workspace.cellMantleSpecificEnergy[selfCell];
                            incomingArcFelsicMass += share;
                            felsicChange += share;
                            mantleChange -= share;
                            crustEnergyChange += magmaticArcEnergyJoules;
                            mantleEnergyChange -= magmaticArcEnergyJoules;
                        }
                    }
                }

                if (baseFlag != 0U) {
                    basaltChange += workspace.baseBasaltDelta[selfCell];
                    felsicChange += workspace.baseFelsicDelta[selfCell];
                    mantleChange += workspace.baseMantleDelta[selfCell];
                    crustEnergyChange += workspace.baseCrustEnergyDelta[selfCell];
                    mantleEnergyChange += workspace.baseMantleEnergyDelta[selfCell];
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityRidgeBit) != 0U) {
                        freshRidgeFraction = workspace.cellFreshRidgeFraction[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityDecompressionMeltBit) != 0U) {
                        decompressionMeltMass = workspace.cellDecompressionMeltMass[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityArcheanTtgBit) != 0U) {
                        archeanTtgMass = workspace.cellArcheanTtgMass[selfCell];
                        world::accumulate(localArcheanTtgProduced, archeanTtgMass);
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activitySubductionBit) != 0U) {
                        recycleFraction = workspace.cellSubductionFelsicRecycleFraction[selfCell];
                        surfaceRecycleFraction = workspace.cellSurfaceRecycleFraction[selfCell];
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
                                    // Cold subducted slab basalt sinks into sender's mantle carrying its own slab
                                    // enthalpy (exact cell-local energy conservation: deltaCrustE + deltaMantleE == 0).
                                    const double subductedSlabEnergyJoules = share * selfCrustSpecificEnergy;
                                    mantleChange += share;
                                    crustEnergyChange -= subductedSlabEnergyJoules;
                                    mantleEnergyChange += subductedSlabEnergyJoules;
                                    distributedMass += share;
                                }
                            }
                            const double area = std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                            const double selfArcCeilingMeters = workspace.cellSelfArcCeilingMeters[selfCell];
                            const double localCapacity =
                                std::max(0.0, selfArcCeilingMeters - columns.felsicThicknessMeters[selfCell]) *
                                felsicDensity * area;
                            const double remainingLocalCapacity = std::max(
                                0.0, localCapacity - incomingArcFelsicMass - workspace.cellArcheanTtgMass[selfCell]);
                            const double remainingArc = std::max(0.0, arcFelsicMass - distributedMass);
                            // Emplace local anatectic felsic melt ONLY inside already-thickened crust (> 12 km,
                            // lower-crustal delamination/anatexis; Moyen & Martin 2012); any un-routed trench excess
                            // on thin oceanic crust recycles cleanly into the mantle rather than painting a buoyant
                            // felsic veneer onto the subducting ocean floor (Stern 2002; Rapp & Watson 1995).
                            const bool hasLocalAnatecticRoot = columns.felsicThicknessMeters[selfCell] > 12'000.0;
                            const double localFelsic =
                                hasLocalAnatecticRoot ? std::min(remainingArc, remainingLocalCapacity) : 0.0;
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
                    }
                }

                if (basaltChange == 0.0 && felsicChange == 0.0 && mantleChange == 0.0 && freshRidgeFraction == 0.0 &&
                    decompressionMeltMass == 0.0 && recycleFraction == 0.0) {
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
                const double updatedCrustMassPerArea =
                    (columns.basaltMassKilograms[selfCell] + columns.felsicMassKilograms[selfCell] +
                     columns.surfaceIronMassKilograms[selfCell]) *
                    inverseArea;
                const double addedDecompressionMassPerArea = decompressionMeltMass * inverseArea;
                const double addedMantleFelsicMassPerArea = (incomingArcFelsicMass + archeanTtgMass) * inverseArea;
                if (freshRidgeFraction > 0.0) {
                    const double postRidgeCrustMassPerArea = std::max(
                        0.0, updatedCrustMassPerArea - addedDecompressionMassPerArea - addedMantleFelsicMassPerArea);
                    const double preRidgeCrustMassPerArea = postRidgeCrustMassPerArea * (1.0 - freshRidgeFraction);
                    const double priorUnrelaxedResidual =
                        preRidgeCrustMassPerArea - columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell];
                    columns.crustAgeSeconds[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.brittleDamage[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] =
                        std::max(0.0, postRidgeCrustMassPerArea - priorUnrelaxedResidual * (1.0 - freshRidgeFraction));
                    columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - freshRidgeFraction);
                    columns.lithosphereThicknessMeters[selfCell] =
                        std::max(minimumLithosphereMeters,
                                 columns.lithosphereThicknessMeters[selfCell] * (1.0 - freshRidgeFraction) +
                                     youngRidgeLithosphereThicknessMeters * freshRidgeFraction);
                }
                if (decompressionMeltMass > 0.0) {
                    // Adiabatic decompression melt partitions strictly 35% into locally compensated Moho underplating
                    // and 65% into unrelaxed surface volcanic edifice load flexing a Watts (2001) moat, preserving any
                    // pre-existing Weissel & Karner (1989) flexural rift unloading (R_0 > M_0) continuously at
                    // decompressionMeltMass -> 0^+, with exact semigroup-invariant conductive swell lid thinning
                    // toward 25 km (Detrick & Crough 1978).
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] +=
                        decompressionMeltUnderplateFraction * addedDecompressionMassPerArea;
                    if (columns.lithosphereThicknessMeters[selfCell] >
                        decompressionMeltLithosphereThinningFloorMeters) {
                        const double addedDecompressionBasaltMeters = addedDecompressionMassPerArea / basaltDensity;
                        const double rejuvenationRetention = std::exp(
                            -addedDecompressionBasaltMeters / decompressionMeltLithosphereRejuvenationScaleMeters);
                        columns.lithosphereThicknessMeters[selfCell] =
                            decompressionMeltLithosphereThinningFloorMeters +
                            (columns.lithosphereThicknessMeters[selfCell] -
                             decompressionMeltLithosphereThinningFloorMeters) *
                                rejuvenationRetention;
                    }
                }
                if (recycleFraction > 0.0) {
                    columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - recycleFraction);
                }
                if (felsicChange > 0.0) {
                    const double addedFelsicMeters = (felsicChange * inverseArea) / felsicDensity;
                    const double newFelsicMeters =
                        (columns.felsicMassKilograms[selfCell] * inverseArea) / felsicDensity;
                    // Net mantle-derived magmatic arc / TTG emplacement (excluding in-place basalt-to-felsic anatexis
                    // whose mass is already accounted in pre-existing relaxed crust) partitions ~50% into deep Moho
                    // underplating (locally compensated; Watts 2001 Ch. 5) and ~50% into upper-crustal volcanic edifice
                    // loading that flexes the plate.
                    if (addedMantleFelsicMassPerArea > 0.0) {
                        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] +=
                            0.5 * addedMantleFelsicMassPerArea;
                    }
                    const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
                    const double maturityWeight =
                        (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
                    columns.cratonicKeelThicknessMeters[selfCell] =
                        std::min(maximumCratonicKeelThicknessMeters,
                                 columns.cratonicKeelThicknessMeters[selfCell] +
                                     cratonicKeelPerFelsicThicknessRatio * maturityWeight * addedFelsicMeters);
                }
                if (surfaceResurfacingOut != nullptr &&
                    selfCell < surfaceResurfacingOut->cellStepResurfacingFraction.size()) {
                    const double substepSurvival = (1.0 - std::clamp(freshRidgeFraction, 0.0, 1.0)) *
                                                   (1.0 - std::clamp(surfaceRecycleFraction, 0.0, 1.0));
                    if (substepSurvival < 1.0) {
                        const double priorSurvival = std::clamp(
                            1.0 - static_cast<double>(surfaceResurfacingOut->cellStepResurfacingFraction[selfCell]),
                            0.0, 1.0);
                        surfaceResurfacingOut->cellStepResurfacingFraction[selfCell] =
                            static_cast<float>(std::clamp(1.0 - priorSurvival * substepSurvival, 0.0, 1.0));
                    }
                    double eruptiveBurialMeters = 0.0;
                    if (decompressionMeltMass > 0.0) {
                        eruptiveBurialMeters += (1.0 - decompressionMeltUnderplateFraction) *
                                                (addedDecompressionMassPerArea / basaltDensity);
                    }
                    if (felsicChange > 0.0) {
                        eruptiveBurialMeters += 0.5 * ((felsicChange * inverseArea) / felsicDensity);
                    }
                    if (eruptiveBurialMeters > 0.0 &&
                        selfCell < surfaceResurfacingOut->cellStepEruptiveBurialMeters.size()) {
                        surfaceResurfacingOut->cellStepEruptiveBurialMeters[selfCell] = static_cast<float>(
                            static_cast<double>(surfaceResurfacingOut->cellStepEruptiveBurialMeters[selfCell]) +
                            eruptiveBurialMeters);
                    }
                }
                recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, selfCell, inverseArea);
                columns.slabPullLoadKilogramsPerSquareMeter[selfCell] =
                    computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, selfCell);
            }
            workspace.chunkArcProduced[chunkIndex] = world::combined(localArcProduced);
            workspace.chunkArcheanTtgProduced[chunkIndex] = world::combined(localArcheanTtgProduced);
            workspace.chunkOverflowRecycled[chunkIndex] = world::combined(localOverflowRecycled);
        });

    summary.ridgeBasaltEmplacedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkRidgeEmplaced);
    summary.decompressionMeltEmplacedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkDecompressionMeltEmplaced);
    summary.subductedBasaltRecycledKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBasaltRecycled) +
        planetColumns::sumDeterministicChunkTotals(workspace.chunkOverflowRecycled);
    summary.arcFelsicProducedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkArcProduced);
    summary.archeanTtgFelsicProducedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkArcheanTtgProduced);
}

} // namespace derivean::simulation::columnTectonics
