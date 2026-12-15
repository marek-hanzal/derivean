#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"

#include "crustal-tectonics/fn/EvaluateVolcanicConduit.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::uint32_t maximumVolcanicColumnSubsteps = 32U;

struct VolcanicRateSample {
    UpperMantleMeltProbe meltProbe{};
    double conduitTransmittance = 0.0;
    double excessMeltVolumeCubicMeters = 0.0;
    double darcyEruptionSpeedMetersPerSecond = 0.0;
};

[[nodiscard]] VolcanicRateSample evaluateVolcanicColumnRate(const world::MaterialFields& fields,
                                                            std::span<const thermodynamics::ThermodynamicState> states,
                                                            std::span<const thermodynamics::ComponentLaw> laws,
                                                            const TectonicColumnDiagnostics& columnDiagnostics,
                                                            const VolcanicColumnContext& context,
                                                            const CrustalTectonicsConfiguration& configuration,
                                                            std::uint32_t fixedSourceCellIndex) {
    VolcanicRateSample sample{};
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    if (fixedSourceCellIndex != 0U) {
        sample.meltProbe = probeUpperMantlePartialMelt(fields, laws, fixedSourceCellIndex,
                                                       states[fixedSourceCellIndex].pressurePascals);
    } else {
        sample.meltProbe = probeUpperMantlePartialMelt(fields, laws, context.primarySourceCellIndex,
                                                       states[context.primarySourceCellIndex].pressurePascals);
        if (!(sample.meltProbe.liquidMassFraction > sample.meltProbe.percolationThreshold) && radialLayerCount >= 3U) {
            const std::uint32_t deeperSourceCell =
                world::columnCellIndex(context.columnIndex, radialLayerCount - 3U, radialLayerCount);
            sample.meltProbe =
                probeUpperMantlePartialMelt(fields, laws, deeperSourceCell, states[deeperSourceCell].pressurePascals);
        }
    }

    const auto& meltProbe = sample.meltProbe;
    if (!(meltProbe.liquidMassFraction > meltProbe.percolationThreshold) || !(meltProbe.liquidMassKilograms > 0.0) ||
        !(meltProbe.liquidVolumeCubicMeters > 0.0) || !(meltProbe.meltDensityContrastKilogramsPerCubicMeter > 0.0)) {
        return sample;
    }

    const std::uint32_t sourceCell = meltProbe.sourceCellIndex;
    if (fields.volumeCubicMeters[sourceCell] < 0.60 * context.meanUpperMantleVolumeCubicMeters) {
        return sample;
    }

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double excessMeltFraction = meltProbe.liquidMassFraction - meltProbe.percolationThreshold;
    const double sourceMidpointRadius =
        0.5 * (fields.innerRadiusMeters[sourceCell] + fields.outerRadiusMeters[sourceCell]);
    const double sourceThickness = fields.outerRadiusMeters[sourceCell] - fields.innerRadiusMeters[sourceCell];
    const double sourceGravity = gravitationalConstant * context.totalPlanetMassKilograms /
                                 std::max(sourceMidpointRadius * sourceMidpointRadius, 1.0);
    const double magmaOverpressurePascals =
        meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity * sourceThickness * excessMeltFraction;

    const double anomalyTemperature = sourceCell == context.primarySourceCellIndex
                                          ? meltProbe.sourceTemperatureKelvin
                                          : states[context.primarySourceCellIndex].temperatureKelvin;
    sample.conduitTransmittance = computeVolcanicConduitTransmittance(
        columnDiagnostics, context.radialUpwellingSpeedMetersPerSecond, anomalyTemperature,
        context.meanUpperMantleTemperatureKelvin, context.standardDeviationTemperatureKelvin, magmaOverpressurePascals,
        context.cohesionPascals);
    if (!(sample.conduitTransmittance > 0.0)) {
        return sample;
    }

    const double permeabilitySquareMeters = (meltProbe.meanDropletDiameterMeters * meltProbe.meanDropletDiameterMeters *
                                             excessMeltFraction * excessMeltFraction * excessMeltFraction) /
                                            std::max(configuration.kozenyCarmanPermeabilityDenominator, 1.0);
    const double effectiveDikeViscosity =
        std::max(meltProbe.meanLiquidViscosityPascalSeconds, 1.0) * configuration.lithosphericDikeResistanceFactor;
    const double darcySpeed =
        sample.conduitTransmittance *
        ((permeabilitySquareMeters * meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity) /
         std::max(effectiveDikeViscosity, 1.0));
    if (!(darcySpeed > 0.0) || !std::isfinite(darcySpeed)) {
        return sample;
    }

    sample.darcyEruptionSpeedMetersPerSecond = darcySpeed;
    sample.excessMeltVolumeCubicMeters =
        meltProbe.liquidMassFraction > 0.0
            ? (meltProbe.liquidVolumeCubicMeters * (excessMeltFraction / meltProbe.liquidMassFraction))
            : 0.0;
    return sample;
}

} // namespace

VolcanicColumnOutcome advanceVolcanicColumn(world::MaterialFields& fields,
                                            std::span<const thermodynamics::ThermodynamicState> states,
                                            std::span<const thermodynamics::ComponentLaw> laws,
                                            const TectonicColumnDiagnostics& columnDiagnostics,
                                            const VolcanicColumnContext& context,
                                            const CrustalTectonicsConfiguration& configuration) {
    VolcanicColumnOutcome outcome{};
    const auto initialSample =
        evaluateVolcanicColumnRate(fields, states, laws, columnDiagnostics, context, configuration, 0U);
    if (!(initialSample.darcyEruptionSpeedMetersPerSecond > 0.0) ||
        !(initialSample.excessMeltVolumeCubicMeters > 0.0)) {
        return outcome;
    }

    const auto& grid = *fields.grid;
    const std::uint32_t sourceCell = initialSample.meltProbe.sourceCellIndex;
    const std::uint32_t surfaceCell = context.surfaceCellIndex;
    const double initialSurfaceVolume = fields.volumeCubicMeters[surfaceCell];
    const double initialSourceVolume = fields.volumeCubicMeters[sourceCell];
    const double initialSurfaceArea = world::radialFaceAreaSquareMeters(
        grid.cellSolidAnglesSteradians[context.columnIndex], fields.surfaceRadiusMeters[context.columnIndex]);
    const double rawFullStepVolume =
        initialSample.darcyEruptionSpeedMetersPerSecond * initialSurfaceArea * context.durationSeconds;

    // Resolve both volume turnover and negative thermal feedback (cold basal crust cooling the source below the
    // conduit ramp) smoothly so coarse and fine outer steps integrate the same coupled column ODE.
    const double volumeSubsteps =
        initialSurfaceVolume > 0.0 ? (rawFullStepVolume / (0.015 * initialSurfaceVolume)) : 1.0;
    const double temperatureDropEstimate =
        initialSourceVolume > 0.0
            ? ((rawFullStepVolume / initialSourceVolume) *
               std::max(initialSample.meltProbe.sourceTemperatureKelvin - states[surfaceCell].temperatureKelvin, 0.0))
            : 0.0;
    const double thermalStepTarget = std::max(0.15 * context.standardDeviationTemperatureKelvin, 15.0);
    const double thermalSubsteps = temperatureDropEstimate / thermalStepTarget;
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        std::ceil(std::max(volumeSubsteps, thermalSubsteps)), 1.0, static_cast<double>(maximumVolcanicColumnSubsteps)));
    const double substepDurationSeconds = context.durationSeconds / static_cast<double>(substepCount);

    // Compute pre-eruption cold basal crust specific energy once so cold basal crust subsides back to the mantle
    // while hot erupted magma accumulates at the surface, without an artificial per-step cumulative return cap.
    double preEruptionSurfaceMass = 0.0;
    for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
        preEruptionSurfaceMass += entry.kilograms;
    }
    const double basalCrustSpecificEnergy =
        preEruptionSurfaceMass > 0.0 ? (fields.internalEnergyJoules[surfaceCell] / preEruptionSurfaceMass) : 0.0;

    double weightedMagmaTemperatureSum = 0.0;
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (fields.volumeCubicMeters[surfaceCell] > 1.35 * context.meanSurfaceVolumeCubicMeters ||
            fields.volumeCubicMeters[sourceCell] < 0.60 * context.meanUpperMantleVolumeCubicMeters) {
            break;
        }
        const auto sample = (substep == 0U) ? initialSample
                                            : evaluateVolcanicColumnRate(fields, states, laws, columnDiagnostics,
                                                                         context, configuration, sourceCell);
        if (!(sample.darcyEruptionSpeedMetersPerSecond > 0.0) || !(sample.excessMeltVolumeCubicMeters > 0.0)) {
            break;
        }

        const double surfaceArea = world::radialFaceAreaSquareMeters(
            grid.cellSolidAnglesSteradians[context.columnIndex], fields.surfaceRadiusMeters[context.columnIndex]);
        const double currentSurfaceVolume = fields.volumeCubicMeters[surfaceCell];
        const double drainageRatePerSecond =
            (sample.darcyEruptionSpeedMetersPerSecond * surfaceArea) / sample.excessMeltVolumeCubicMeters;
        const double extractionFraction = -std::expm1(-drainageRatePerSecond * substepDurationSeconds);
        const double maximumSubstepVolume =
            std::min(0.45 * currentSurfaceVolume, 0.45 * sample.meltProbe.liquidVolumeCubicMeters);
        const double substepEruptVolume =
            std::min(sample.excessMeltVolumeCubicMeters * extractionFraction, maximumSubstepVolume);
        if (!(substepEruptVolume > 0.0)) {
            break;
        }

        const auto surfaceSnapshotView = world::componentsAt(fields, surfaceCell);
        std::vector<world::ComponentMass> surfaceSnapshot(surfaceSnapshotView.begin(), surfaceSnapshotView.end());
        const double sourceBeforeEnergy = fields.internalEnergyJoules[sourceCell];
        const double surfaceBeforeEnergy = fields.internalEnergyJoules[surfaceCell];
        const double meltFractionOfLiquid = substepEruptVolume / sample.meltProbe.liquidVolumeCubicMeters;
        double eruptedMass = 0.0;
        double eruptedEnergy = 0.0;
        for (std::size_t index = 0U; index < sample.meltProbe.componentKeys.size(); ++index) {
            const double deltaMeltMass = meltFractionOfLiquid * sample.meltProbe.speciesLiquidMassesKilograms[index];
            if (transferVolcanicComponentMass(fields, sourceCell, surfaceCell, sample.meltProbe.componentKeys[index],
                                              deltaMeltMass)) {
                eruptedMass += deltaMeltMass;
                eruptedEnergy += deltaMeltMass * sample.meltProbe.speciesLiquidSpecificEnergiesJoulesPerKilogram[index];
            }
        }
        if (!(eruptedMass > 0.0)) {
            break;
        }

        const double returnVolumeTarget = (1.0 - configuration.volcanicShieldRetentionFraction) * substepEruptVolume;
        const double returnFraction =
            currentSurfaceVolume > 0.0 ? std::clamp(returnVolumeTarget / currentSurfaceVolume, 0.0, 0.45) : 0.0;
        double returnedMass = 0.0;
        if (returnFraction > 0.0) {
            for (const auto& entry : surfaceSnapshot) {
                const double deltaReturn = returnFraction * entry.kilograms;
                if (transferVolcanicComponentMass(fields, surfaceCell, sourceCell, entry.component, deltaReturn)) {
                    returnedMass += deltaReturn;
                }
            }
        }

        const double clampedReturnedEnergy =
            std::min(returnedMass * basalCrustSpecificEnergy, 0.85 * surfaceBeforeEnergy);
        const double clampedEruptedEnergy = std::min(eruptedEnergy, 0.85 * sourceBeforeEnergy);
        fields.internalEnergyJoules[sourceCell] += clampedReturnedEnergy - clampedEruptedEnergy;
        fields.internalEnergyJoules[surfaceCell] += clampedEruptedEnergy - clampedReturnedEnergy;
        restackVolcanicColumnVolumes(fields, context.columnIndex, sourceCell, surfaceCell,
                                     substepEruptVolume - returnFraction * currentSurfaceVolume);

        outcome.energyResidualJoules += (fields.internalEnergyJoules[sourceCell] - sourceBeforeEnergy) +
                                        (fields.internalEnergyJoules[surfaceCell] - surfaceBeforeEnergy);
        outcome.eruptedMassKilograms += eruptedMass;
        outcome.eruptedVolumeCubicMeters += substepEruptVolume;
        weightedMagmaTemperatureSum += substepEruptVolume * sample.meltProbe.sourceTemperatureKelvin;
        outcome.massTransferred = true;
    }

    if (outcome.eruptedVolumeCubicMeters > 0.0) {
        outcome.eruptedMagmaTemperatureKelvin = weightedMagmaTemperatureSum / outcome.eruptedVolumeCubicMeters;
    }
    return outcome;
}

} // namespace derivean::simulation::crustalTectonics
