// Cohesive single-column volcanic ascent substep integrator (~368 lines): dense-species melt extraction,
// restite-conserving petrologic differentiation, unified crustal overburden tracking, substep-invariant continuous
// eruption first time moment, Airy basal crust return, and compatibility wrapper for single-column tests.
#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/BuoyantMeltPetrologyHelpers.hpp"
#include "crustal-tectonics/fn/EvaluateBuoyantMeltColumnRate.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::uint32_t maximumBuoyantMeltColumnSubsteps = 512U;

// Exact continuous-flux first time moment offset s_bar in [0, substepDuration] for exponential drainage
// dV/dt ~ exp(-lambda * s) over [0, substepDuration] (algebraically invariant across N = 1, 2, 4, ... substeps),
// reducing continuously to exact interval midpoint 0.5 * substepDuration for constant or rate-clipped flux.
[[nodiscard]] double computeSubstepMeanReleaseOffsetSeconds(double drainageRatePerSecond, double substepDurationSeconds,
                                                            bool fluxWasClipped) noexcept {
    if (!(substepDurationSeconds > 0.0)) {
        return 0.0;
    }
    if (fluxWasClipped || !(drainageRatePerSecond > 0.0) || !std::isfinite(drainageRatePerSecond)) {
        return 0.5 * substepDurationSeconds;
    }
    const double dimensionlessDecay = drainageRatePerSecond * substepDurationSeconds;
    if (dimensionlessDecay <= 1.0e-2) {
        const double decaySquared = dimensionlessDecay * dimensionlessDecay;
        const double decayCubed = decaySquared * dimensionlessDecay;
        const double decayFifth = decayCubed * decaySquared;
        const double meanFraction = 0.5 - (dimensionlessDecay / 12.0) + (decayCubed / 720.0) - (decayFifth / 30240.0);
        return std::clamp(meanFraction, 0.0, 0.5) * substepDurationSeconds;
    }
    const double exponentialTail = dimensionlessDecay > 700.0 ? 0.0 : std::exp(-dimensionlessDecay);
    const double oneMinusTail = -std::expm1(-dimensionlessDecay);
    const double meanFraction =
        (oneMinusTail > 0.0) ? ((1.0 / dimensionlessDecay) - (exponentialTail / oneMinusTail)) : 0.5;
    return std::clamp(meanFraction, 0.0, 0.5) * substepDurationSeconds;
}

void syncCellSpeciesMassesToFields(world::MaterialFields& fields, std::uint32_t cellIndex,
                                   std::span<const std::uint32_t> componentKeys, std::span<const double> initialMasses,
                                   std::span<const double> finalMasses) {
    for (std::size_t slot = 0U; slot < componentKeys.size(); ++slot) {
        const double delta = finalMasses[slot] - initialMasses[slot];
        if (delta != 0.0) {
            static_cast<void>(matter::adjustCellComponentMass(fields, cellIndex, componentKeys[slot], delta));
        }
    }
}

} // namespace

BuoyantMeltColumnOutcome advanceBuoyantMeltColumnWithDenseSpecies(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<double> sourceSpeciesMassesKilograms,
    std::span<double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const BuoyantMeltColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    BuoyantMeltColumnScratch& scratch) {
    BuoyantMeltColumnOutcome outcome{};
    const std::uint32_t sourceCell = context.primarySourceCellIndex;
    const std::uint32_t surfaceCell = context.surfaceCellIndex;
    const std::size_t speciesCount = catalog.entries.size();
    const double initialSurfaceVolume = fields.volumeCubicMeters[surfaceCell];
    const double initialSourceVolume = fields.volumeCubicMeters[sourceCell];
    const double minimumLocalSourceVolume = defaultMinimumLocalCellVolumeRetentionFraction * initialSourceVolume;

    const auto initialSample = evaluateDenseBuoyantMeltColumnRate(
        fields, states, catalog, sourceSpeciesMassesKilograms, surfaceSpeciesMassesKilograms, columnDiagnostics,
        context, configuration, minimumLocalSourceVolume, true, scratch);
    if (!(initialSample.darcyEruptionSpeedMetersPerSecond > 0.0) ||
        !(initialSample.excessMeltVolumeCubicMeters > 0.0)) {
        return outcome;
    }

    const auto& grid = *fields.grid;
    const double initialSurfaceArea = world::radialFaceAreaSquareMeters(
        grid.cellSolidAnglesSteradians[context.columnIndex], fields.surfaceRadiusMeters[context.columnIndex]);
    const double rawFullStepVolume =
        initialSample.darcyEruptionSpeedMetersPerSecond * initialSurfaceArea * context.durationSeconds;

    const double volumeSubsteps =
        initialSurfaceVolume > 0.0 ? (rawFullStepVolume / (0.015 * initialSurfaceVolume)) : 1.0;
    const double overburdenSubsteps =
        initialSurfaceArea > 0.0 ? (rawFullStepVolume / (500.0 * initialSurfaceArea)) : 1.0;
    const double temperatureDropEstimate =
        initialSourceVolume > 0.0
            ? ((rawFullStepVolume / initialSourceVolume) *
               std::max(initialSample.meltProbe.sourceTemperatureKelvin - states[surfaceCell].temperatureKelvin, 0.0))
            : 0.0;
    const double localThermalStepTarget = std::max(0.05 * initialSample.meltProbe.meltingBandWidthKelvin, 15.0);
    const double thermalSubsteps = temperatureDropEstimate / localThermalStepTarget;
    const std::uint32_t adaptiveSubstepCount = static_cast<std::uint32_t>(
        std::clamp(std::ceil(std::max({volumeSubsteps, thermalSubsteps, overburdenSubsteps})), 1.0,
                   static_cast<double>(maximumBuoyantMeltColumnSubsteps)));
    const std::uint32_t substepCount =
        context.forcedSubstepCount > 0U ? std::clamp(context.forcedSubstepCount, 1U, maximumBuoyantMeltColumnSubsteps)
                                        : adaptiveSubstepCount;
    const double substepDurationSeconds = context.durationSeconds / static_cast<double>(substepCount);
    BuoyantMeltColumnContext liveContext = context;
    crustalSurface::CrustalColumnThicknessBreakdown liveCrustBreakdown{};
    const bool hasAuthoritativeCrustThickness = liveContext.authoritativeCrustThicknessMeters >= 0.0;
    if (hasAuthoritativeCrustThickness) {
        const double totalInitialCrust = std::max(liveContext.authoritativeCrustThicknessMeters, 0.0);
        const double initialLowerCrust =
            liveContext.authoritativeLowerCrustThicknessMeters >= 0.0
                ? std::clamp(liveContext.authoritativeLowerCrustThicknessMeters, 0.0, totalInitialCrust)
                : totalInitialCrust;
        liveCrustBreakdown = crustalSurface::CrustalColumnThicknessBreakdown{
            .lowerCrustThicknessMeters = initialLowerCrust,
            .upperAndSurfaceThicknessMeters = std::max(totalInitialCrust - initialLowerCrust, 0.0),
        };
    }

    double preEruptionSurfaceMass = 0.0;
    for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
        preEruptionSurfaceMass += surfaceSpeciesMassesKilograms[slot];
    }
    const double basalCrustSpecificEnergy =
        preEruptionSurfaceMass > 0.0 ? (fields.internalEnergyJoules[surfaceCell] / preEruptionSurfaceMass) : 0.0;

    const double maximumSurfaceExchangeFraction =
        std::clamp(configuration.maximumVolcanicSurfaceExchangeFraction, 0.01, 0.49);
    const double maximumSourceMeltFraction =
        std::clamp(configuration.maximumVolcanicSourceMeltExtractionFraction, 0.01, 0.90);
    const double sourcePressurePascals = std::max(0.0, states[sourceCell].pressurePascals);

    scratch.depositedMassBySpeciesKilograms.assign(speciesCount, 0.0);
    scratch.surfaceSnapshotMassesKilograms.resize(speciesCount);
    double weightedMagmaTemperatureSum = 0.0;
    double weightedRemainingCoolingDurationSum = 0.0;
    double timingWeightVolumeSum = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double returnedBasalVolumeCubicMeters = 0.0;
    double basalCrustRetentionFactor = 1.0;

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        const auto sample =
            (substep == 0U)
                ? initialSample
                : evaluateDenseBuoyantMeltColumnRate(fields, states, catalog, sourceSpeciesMassesKilograms,
                                                     surfaceSpeciesMassesKilograms, columnDiagnostics, liveContext,
                                                     configuration, minimumLocalSourceVolume, true, scratch);
        if (!(sample.darcyEruptionSpeedMetersPerSecond > 0.0) || !(sample.excessMeltVolumeCubicMeters > 0.0)) {
            break;
        }

        const double surfaceArea = world::radialFaceAreaSquareMeters(
            grid.cellSolidAnglesSteradians[context.columnIndex], fields.surfaceRadiusMeters[context.columnIndex]);
        const double currentSurfaceVolume = fields.volumeCubicMeters[surfaceCell];
        const double currentSourceVolume = fields.volumeCubicMeters[sourceCell];
        const double availableSourceVolume = std::max(0.0, currentSourceVolume - minimumLocalSourceVolume);
        const double drainageRatePerSecond =
            (sample.darcyEruptionSpeedMetersPerSecond * surfaceArea) / sample.excessMeltVolumeCubicMeters;
        const double extractionFraction = -std::expm1(-drainageRatePerSecond * substepDurationSeconds);
        const double requestedSubstepVolume = sample.excessMeltVolumeCubicMeters * extractionFraction;

        const double sourceBeforeEnergy = fields.internalEnergyJoules[sourceCell];
        const double surfaceBeforeEnergy = fields.internalEnergyJoules[surfaceCell];
        const std::size_t probedSpeciesCount = scratch.probeSpeciesSlots.size();
        double totalLiquidEnergy = 0.0;
        for (std::size_t index = 0U; index < probedSpeciesCount; ++index) {
            totalLiquidEnergy +=
                scratch.probeLiquidMassesKilograms[index] * scratch.probeLiquidSpecificEnergiesJoulesPerKilogram[index];
        }
        const double energySafeLiquidVolume =
            totalLiquidEnergy > 0.0
                ? (sample.meltProbe.liquidVolumeCubicMeters *
                   std::min(1.0, (maximumSurfaceExchangeFraction * sourceBeforeEnergy) / totalLiquidEnergy))
                : 0.0;
        const double maximumSubstepVolume =
            std::min({maximumSurfaceExchangeFraction * currentSurfaceVolume,
                      maximumSourceMeltFraction * sample.meltProbe.liquidVolumeCubicMeters, availableSourceVolume,
                      energySafeLiquidVolume});
        const double substepEruptVolume = std::min(requestedSubstepVolume, maximumSubstepVolume);
        const bool substepFluxClipped = (requestedSubstepVolume > substepEruptVolume);
        if (substepFluxClipped) {
            outcome.clippedVolumeCubicMeters += requestedSubstepVolume - substepEruptVolume;
        }
        if (!(substepEruptVolume > 0.0)) {
            break;
        }

        double surfaceSnapshotMass = 0.0;
        for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
            const double mass = surfaceSpeciesMassesKilograms[slot];
            scratch.surfaceSnapshotMassesKilograms[slot] = mass;
            surfaceSnapshotMass += mass;
        }

        const double meltFractionOfLiquid = substepEruptVolume / sample.meltProbe.liquidVolumeCubicMeters;
        double eruptedMass = 0.0;
        double eruptedEnergy = 0.0;
        double actualSubstepEruptVolume = 0.0;
        double substepRefractoryVolume = 0.0;
        double substepRestiteMass = 0.0;
        for (std::size_t index = 0U; index < probedSpeciesCount; ++index) {
            const std::uint32_t speciesSlot = scratch.probeSpeciesSlots[index];
            const double speciesLiquidMass = scratch.probeLiquidMassesKilograms[index];
            const double speciesLiquidVolume = scratch.probeLiquidVolumesCubicMeters[index];
            const double exsolutionBoost = catalog.entries[speciesSlot].exsolutionPartitionBoost;
            const double rawDeltaMass = exsolutionBoost * meltFractionOfLiquid * speciesLiquidMass;
            const double cappedDeltaMass = std::min(rawDeltaMass, 0.5 * speciesLiquidMass);
            if (cappedDeltaMass > 0.0) {
                const ExtractedMeltDepositOutcome depositOutcome = depositDenseExtractedMeltWithDifferentiation(
                    catalog, sourceSpeciesMassesKilograms, surfaceSpeciesMassesKilograms, speciesSlot, cappedDeltaMass,
                    sourcePressurePascals, scratch.depositedMassBySpeciesKilograms);
                substepRestiteMass += depositOutcome.returnedRestiteMassKilograms;
                if (depositOutcome.ascendedMassKilograms > 0.0) {
                    eruptedMass += depositOutcome.ascendedMassKilograms;
                    eruptedEnergy += depositOutcome.ascendedMassKilograms *
                                     scratch.probeLiquidSpecificEnergiesJoulesPerKilogram[index];
                    if (speciesLiquidMass > 0.0 && speciesLiquidVolume > 0.0) {
                        actualSubstepEruptVolume +=
                            depositOutcome.ascendedMassKilograms * (speciesLiquidVolume / speciesLiquidMass);
                    }
                    substepRefractoryVolume += depositOutcome.ascendedRefractoryVolumeCubicMeters;
                }
            }
        }
        outcome.returnedRestiteMassKilograms += substepRestiteMass;
        if (!(eruptedMass > 0.0) || !(actualSubstepEruptVolume > 0.0)) {
            break;
        }

        const double crustalDensity = std::max(states[surfaceCell].densityKilogramsPerCubicMeter, 1.0);
        const double sourceDensity = std::max(sample.meltProbe.sourceBulkDensityKilogramsPerCubicMeter, crustalDensity);
        const double airyReturnRatio = std::clamp(crustalDensity / sourceDensity, 0.0, 1.0);
        const double returnVolumeTarget = airyReturnRatio * actualSubstepEruptVolume;
        const double energySafeReturnFraction = (surfaceSnapshotMass * basalCrustSpecificEnergy > 0.0)
                                                    ? ((maximumSurfaceExchangeFraction * surfaceBeforeEnergy) /
                                                       (surfaceSnapshotMass * basalCrustSpecificEnergy))
                                                    : maximumSurfaceExchangeFraction;
        const double maximumAllowedReturnFraction = std::min(maximumSurfaceExchangeFraction, energySafeReturnFraction);
        const double unconstrainedReturnFraction =
            currentSurfaceVolume > 0.0 ? (returnVolumeTarget / currentSurfaceVolume) : 0.0;
        const bool returnFractionClamped =
            !(currentSurfaceVolume > 0.0) || (unconstrainedReturnFraction > maximumAllowedReturnFraction);
        const double returnFraction = currentSurfaceVolume > 0.0
                                          ? std::clamp(unconstrainedReturnFraction, 0.0, maximumAllowedReturnFraction)
                                          : 0.0;
        double returnedMass = 0.0;
        if (returnFraction > 0.0) {
            for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
                const double snapshotMass = scratch.surfaceSnapshotMassesKilograms[slot];
                if (!(snapshotMass > 0.0)) {
                    continue;
                }
                const double deltaReturn = returnFraction * snapshotMass;
                if (deltaReturn > 0.0 && deltaReturn < surfaceSpeciesMassesKilograms[slot]) {
                    surfaceSpeciesMassesKilograms[slot] -= deltaReturn;
                    sourceSpeciesMassesKilograms[slot] += deltaReturn;
                    returnedMass += deltaReturn;
                }
            }
        }
        const double returnedEnergy = returnedMass * basalCrustSpecificEnergy;

        // Compute exact unconstrained isostatic radial volume delta as v * (1 - airyReturnRatio) so full compensation
        // (airyReturnRatio == 1) yields bit-exact 0.0 instead of floating-point roundoff from v - (v / V) * V.
        const double actualReturnVolume =
            returnFractionClamped ? (returnFraction * currentSurfaceVolume) : returnVolumeTarget;
        const double netSubstepRadialVolumeDelta =
            returnFractionClamped ? std::max(0.0, actualSubstepEruptVolume - actualReturnVolume)
                                  : (actualSubstepEruptVolume * std::max(0.0, 1.0 - airyReturnRatio));
        fields.internalEnergyJoules[sourceCell] += returnedEnergy - eruptedEnergy;
        fields.internalEnergyJoules[surfaceCell] += eruptedEnergy - returnedEnergy;
        restackBuoyantMeltColumnVolumes(fields, context.columnIndex, sourceCell, surfaceCell,
                                        netSubstepRadialVolumeDelta);

        outcome.energyResidualJoules += (fields.internalEnergyJoules[sourceCell] - sourceBeforeEnergy) +
                                        (fields.internalEnergyJoules[surfaceCell] - surfaceBeforeEnergy);
        outcome.eruptedMassKilograms += eruptedMass;
        outcome.eruptedVolumeCubicMeters += actualSubstepEruptVolume;
        outcome.eruptedRefractoryVolumeCubicMeters += substepRefractoryVolume;
        returnedBasalVolumeCubicMeters += actualReturnVolume;
        netRadialVolumeDeltaCubicMeters += netSubstepRadialVolumeDelta;
        basalCrustRetentionFactor *= std::clamp(1.0 - returnFraction, 0.0, 1.0);
        if (hasAuthoritativeCrustThickness && surfaceArea > 0.0) {
            liveCrustBreakdown = crustalSurface::applyVolcanicBasalReturnAndEmplacementToColumnThickness(
                liveCrustBreakdown, returnFraction, substepRefractoryVolume / surfaceArea);
            liveContext.authoritativeCrustThicknessMeters = liveCrustBreakdown.totalThicknessMeters();
            liveContext.authoritativeLowerCrustThicknessMeters = liveCrustBreakdown.lowerCrustThicknessMeters;
        }
        const double substepTimingWeight =
            substepRefractoryVolume > 0.0 ? substepRefractoryVolume : actualSubstepEruptVolume;
        const double substepStartSeconds = static_cast<double>(substep) * substepDurationSeconds;
        const double substepMeanReleaseTimeSeconds =
            substepStartSeconds +
            computeSubstepMeanReleaseOffsetSeconds(drainageRatePerSecond, substepDurationSeconds, substepFluxClipped);
        const double substepRemainingCoolingSeconds =
            std::clamp(context.durationSeconds - substepMeanReleaseTimeSeconds, 0.0, context.durationSeconds);
        weightedMagmaTemperatureSum += substepTimingWeight * sample.meltProbe.sourceTemperatureKelvin;
        weightedRemainingCoolingDurationSum += substepTimingWeight * substepRemainingCoolingSeconds;
        timingWeightVolumeSum += substepTimingWeight;
        outcome.massTransferred = true;
    }

    outcome.returnedBasalVolumeCubicMeters = returnedBasalVolumeCubicMeters;
    outcome.netRadialVolumeDeltaCubicMeters = netRadialVolumeDeltaCubicMeters;
    if (outcome.eruptedVolumeCubicMeters > 0.0 && timingWeightVolumeSum > 0.0) {
        outcome.eruptedMagmaTemperatureKelvin = weightedMagmaTemperatureSum / timingWeightVolumeSum;
        outcome.remainingCoolingDurationSeconds = weightedRemainingCoolingDurationSum / timingWeightVolumeSum;
        const double cumulativeBasalReturnFraction = std::clamp(1.0 - basalCrustRetentionFactor, 0.0, 0.49);
        populateSurfaceFluidSourceRecordFromDense(
            outcome.surfaceFluidSource, context.columnIndex, catalog, scratch.depositedMassBySpeciesKilograms,
            outcome.eruptedVolumeCubicMeters, outcome.netRadialVolumeDeltaCubicMeters, cumulativeBasalReturnFraction,
            outcome.eruptedMagmaTemperatureKelvin, outcome.remainingCoolingDurationSeconds,
            crustalSurface::SurfaceFluidSourceTimingMode::continuousIntervalFlux);
        outcome.eruptedRefractoryVolumeCubicMeters = outcome.surfaceFluidSource.emergingFluidVolumeCubicMeters;
    }
    return outcome;
}

BuoyantMeltColumnOutcome advanceBuoyantMeltColumn(world::MaterialFields& fields,
                                                  std::span<const thermodynamics::ThermodynamicState> states,
                                                  std::span<const thermodynamics::ComponentLaw> laws,
                                                  const TectonicColumnDiagnostics& columnDiagnostics,
                                                  const BuoyantMeltColumnContext& context,
                                                  const CrustalTectonicsConfiguration& configuration) {
    std::vector<std::uint32_t> observedKeys;
    for (const auto& entry : world::componentsAt(fields, context.primarySourceCellIndex)) {
        observedKeys.push_back(entry.component);
    }
    for (const auto& entry : world::componentsAt(fields, context.surfaceCellIndex)) {
        observedKeys.push_back(entry.component);
    }
    const BuoyantMeltSpeciesCatalog catalog = buildBuoyantMeltSpeciesCatalog(observedKeys, laws);
    const std::size_t speciesCount = catalog.componentKeys.size();
    std::vector<double> sourceMasses(speciesCount, 0.0);
    std::vector<double> surfaceMasses(speciesCount, 0.0);
    for (const auto& entry : world::componentsAt(fields, context.primarySourceCellIndex)) {
        const auto iterator = std::ranges::lower_bound(catalog.componentKeys, entry.component);
        if (iterator != catalog.componentKeys.end() && *iterator == entry.component) {
            sourceMasses[static_cast<std::size_t>(iterator - catalog.componentKeys.begin())] = entry.kilograms;
        }
    }
    for (const auto& entry : world::componentsAt(fields, context.surfaceCellIndex)) {
        const auto iterator = std::ranges::lower_bound(catalog.componentKeys, entry.component);
        if (iterator != catalog.componentKeys.end() && *iterator == entry.component) {
            surfaceMasses[static_cast<std::size_t>(iterator - catalog.componentKeys.begin())] = entry.kilograms;
        }
    }
    const std::vector<double> initialSourceMasses = sourceMasses;
    const std::vector<double> initialSurfaceMasses = surfaceMasses;

    BuoyantMeltColumnScratch scratch{};
    BuoyantMeltColumnOutcome outcome = advanceBuoyantMeltColumnWithDenseSpecies(
        fields, states, catalog, sourceMasses, surfaceMasses, columnDiagnostics, context, configuration, scratch);
    if (outcome.massTransferred) {
        syncCellSpeciesMassesToFields(fields, context.primarySourceCellIndex, catalog.componentKeys,
                                      initialSourceMasses, sourceMasses);
        syncCellSpeciesMassesToFields(fields, context.surfaceCellIndex, catalog.componentKeys, initialSurfaceMasses,
                                      surfaceMasses);
    }
    return outcome;
}

} // namespace derivean::simulation::crustalTectonics
