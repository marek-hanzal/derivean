#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/EvaluateVolcanicColumnRate.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "crustal-tectonics/fn/VolcanicPetrologyHelpers.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::uint32_t maximumVolcanicColumnSubsteps = 512U;

} // namespace

VolcanicColumnOutcome advanceVolcanicColumn(world::MaterialFields& fields,
                                            std::span<const thermodynamics::ThermodynamicState> states,
                                            std::span<const thermodynamics::ComponentLaw> laws,
                                            const TectonicColumnDiagnostics& columnDiagnostics,
                                            const VolcanicColumnContext& context,
                                            const CrustalTectonicsConfiguration& configuration) {
    VolcanicColumnOutcome outcome{};
    const std::uint32_t sourceCell = context.primarySourceCellIndex;
    const std::uint32_t surfaceCell = context.surfaceCellIndex;
    const double initialSurfaceVolume = fields.volumeCubicMeters[surfaceCell];
    const double initialSourceVolume = fields.volumeCubicMeters[sourceCell];
    const double minimumLocalSourceVolume = defaultMinimumLocalCellVolumeRetentionFraction * initialSourceVolume;

    const auto initialSample = evaluateVolcanicColumnRate(fields, states, laws, columnDiagnostics, context,
                                                          configuration, minimumLocalSourceVolume, true);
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
    const double temperatureDropEstimate =
        initialSourceVolume > 0.0
            ? ((rawFullStepVolume / initialSourceVolume) *
               std::max(initialSample.meltProbe.sourceTemperatureKelvin - states[surfaceCell].temperatureKelvin, 0.0))
            : 0.0;
    const double localThermalStepTarget = std::max(0.05 * initialSample.meltProbe.meltingBandWidthKelvin, 15.0);
    const double thermalSubsteps = temperatureDropEstimate / localThermalStepTarget;
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        std::ceil(std::max(volumeSubsteps, thermalSubsteps)), 1.0, static_cast<double>(maximumVolcanicColumnSubsteps)));
    const double substepDurationSeconds = context.durationSeconds / static_cast<double>(substepCount);

    double preEruptionSurfaceMass = 0.0;
    for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
        preEruptionSurfaceMass += entry.kilograms;
    }
    const double basalCrustSpecificEnergy =
        preEruptionSurfaceMass > 0.0 ? (fields.internalEnergyJoules[surfaceCell] / preEruptionSurfaceMass) : 0.0;

    const double maximumSurfaceExchangeFraction =
        std::clamp(configuration.maximumVolcanicSurfaceExchangeFraction, 0.01, 0.49);
    const double maximumSourceMeltFraction =
        std::clamp(configuration.maximumVolcanicSourceMeltExtractionFraction, 0.01, 0.90);
    const double sourcePressurePascals = std::max(0.0, states[sourceCell].pressurePascals);

    std::map<std::uint32_t, double> depositedMassBySpecies;
    double weightedMagmaTemperatureSum = 0.0;
    double weightedRemainingCoolingDurationSum = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double returnedBasalVolumeCubicMeters = 0.0;
    double basalCrustRetentionFactor = 1.0;
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        const auto sample = (substep == 0U)
                                ? initialSample
                                : evaluateVolcanicColumnRate(fields, states, laws, columnDiagnostics, context,
                                                             configuration, minimumLocalSourceVolume, true);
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
        double totalLiquidEnergy = 0.0;
        for (std::size_t index = 0U; index < sample.meltProbe.componentKeys.size(); ++index) {
            totalLiquidEnergy += sample.meltProbe.speciesLiquidMassesKilograms[index] *
                                 sample.meltProbe.speciesLiquidSpecificEnergiesJoulesPerKilogram[index];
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
        if (requestedSubstepVolume > substepEruptVolume) {
            outcome.clippedVolumeCubicMeters += requestedSubstepVolume - substepEruptVolume;
        }
        if (!(substepEruptVolume > 0.0)) {
            break;
        }

        const auto surfaceSnapshotView = world::componentsAt(fields, surfaceCell);
        std::vector<world::ComponentMass> surfaceSnapshot(surfaceSnapshotView.begin(), surfaceSnapshotView.end());
        const double meltFractionOfLiquid = substepEruptVolume / sample.meltProbe.liquidVolumeCubicMeters;
        double eruptedMass = 0.0;
        double eruptedEnergy = 0.0;
        for (std::size_t index = 0U; index < sample.meltProbe.componentKeys.size(); ++index) {
            const std::uint32_t componentKey = sample.meltProbe.componentKeys[index];
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentKey);
            double exsolutionBoost = 1.0;
            if (equation != nullptr && equation->volcanicExsolutionPartitionFactor > 1.0) {
                exsolutionBoost = equation->volcanicExsolutionPartitionFactor;
            }
            const double rawDeltaMass =
                exsolutionBoost * meltFractionOfLiquid * sample.meltProbe.speciesLiquidMassesKilograms[index];
            const double cappedDeltaMass =
                std::min(rawDeltaMass, 0.5 * sample.meltProbe.speciesLiquidMassesKilograms[index]);
            if (cappedDeltaMass > 0.0) {
                depositExtractedMeltWithDifferentiation(fields, laws, sourceCell, surfaceCell, componentKey,
                                                        cappedDeltaMass, sourcePressurePascals, depositedMassBySpecies);
                eruptedMass += cappedDeltaMass;
                eruptedEnergy +=
                    cappedDeltaMass * sample.meltProbe.speciesLiquidSpecificEnergiesJoulesPerKilogram[index];
            }
        }
        if (!(eruptedMass > 0.0)) {
            break;
        }

        const double crustalDensity = std::max(states[surfaceCell].densityKilogramsPerCubicMeter, 1.0);
        const double sourceDensity = std::max(sample.meltProbe.sourceBulkDensityKilogramsPerCubicMeter, crustalDensity);
        const double airyReturnRatio = std::clamp(crustalDensity / sourceDensity, 0.0, 1.0);
        const double returnVolumeTarget = airyReturnRatio * substepEruptVolume;
        double surfaceSnapshotMass = 0.0;
        for (const auto& entry : surfaceSnapshot) {
            surfaceSnapshotMass += entry.kilograms;
        }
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
            for (const auto& entry : surfaceSnapshot) {
                const double deltaReturn = returnFraction * entry.kilograms;
                if (transferVolcanicComponentMass(fields, surfaceCell, sourceCell, entry.component, deltaReturn)) {
                    returnedMass += deltaReturn;
                }
            }
        }
        const double returnedEnergy = returnedMass * basalCrustSpecificEnergy;

        // Compute exact unconstrained isostatic radial volume delta as v * (1 - airyReturnRatio) so full compensation
        // (airyReturnRatio == 1) yields bit-exact 0.0 instead of floating-point roundoff from v - (v / V) * V.
        const double actualReturnVolume =
            returnFractionClamped ? (returnFraction * currentSurfaceVolume) : returnVolumeTarget;
        const double netSubstepRadialVolumeDelta = returnFractionClamped
                                                       ? std::max(0.0, substepEruptVolume - actualReturnVolume)
                                                       : (substepEruptVolume * std::max(0.0, 1.0 - airyReturnRatio));
        fields.internalEnergyJoules[sourceCell] += returnedEnergy - eruptedEnergy;
        fields.internalEnergyJoules[surfaceCell] += eruptedEnergy - returnedEnergy;
        restackVolcanicColumnVolumes(fields, context.columnIndex, sourceCell, surfaceCell, netSubstepRadialVolumeDelta);

        outcome.energyResidualJoules += (fields.internalEnergyJoules[sourceCell] - sourceBeforeEnergy) +
                                        (fields.internalEnergyJoules[surfaceCell] - surfaceBeforeEnergy);
        outcome.eruptedMassKilograms += eruptedMass;
        outcome.eruptedVolumeCubicMeters += substepEruptVolume;
        returnedBasalVolumeCubicMeters += actualReturnVolume;
        netRadialVolumeDeltaCubicMeters += netSubstepRadialVolumeDelta;
        basalCrustRetentionFactor *= std::clamp(1.0 - returnFraction, 0.0, 1.0);
        weightedMagmaTemperatureSum += substepEruptVolume * sample.meltProbe.sourceTemperatureKelvin;
        const double substepRemainingCoolingSeconds =
            (substep + 1U >= substepCount)
                ? 0.0
                : std::max(0.0, context.durationSeconds - static_cast<double>(substep + 1U) * substepDurationSeconds);
        weightedRemainingCoolingDurationSum += substepEruptVolume * substepRemainingCoolingSeconds;
        outcome.massTransferred = true;
    }

    outcome.returnedBasalVolumeCubicMeters = returnedBasalVolumeCubicMeters;
    outcome.netRadialVolumeDeltaCubicMeters = netRadialVolumeDeltaCubicMeters;
    if (outcome.eruptedVolumeCubicMeters > 0.0) {
        outcome.eruptedMagmaTemperatureKelvin = weightedMagmaTemperatureSum / outcome.eruptedVolumeCubicMeters;
        outcome.remainingCoolingDurationSeconds =
            weightedRemainingCoolingDurationSum / outcome.eruptedVolumeCubicMeters;
        // Separate true physical buoyant fluid emergence volume, basal isostatic return fraction, exact net radial
        // volume growth, and exsolved volatile volume so 1-ULP rounding on radial compensation can never gate or jump
        // surface fluid emplacement, radiative heating, or volatile condensation.
        const double cumulativeBasalReturnFraction = std::clamp(1.0 - basalCrustRetentionFactor, 0.0, 0.49);
        populateSurfaceFluidSourceRecord(outcome.surfaceFluidSource, context.columnIndex, depositedMassBySpecies, laws,
                                         outcome.eruptedVolumeCubicMeters, outcome.netRadialVolumeDeltaCubicMeters,
                                         cumulativeBasalReturnFraction, outcome.eruptedMagmaTemperatureKelvin,
                                         outcome.remainingCoolingDurationSeconds);
    }
    return outcome;
}

} // namespace derivean::simulation::crustalTectonics
