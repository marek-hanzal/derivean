// Cohesive 0D quiescent radiative-conductive magma-skin ODE solver (261 lines): extracts t = 0 molten ocean
// column properties and integrates deterministic ambient cooling curves for surrounding ocean chunks and inflow.
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr double maximumQuiescentCoolingHorizonSeconds = 1800.0;
constexpr double fineCanonicalWindowSeconds = 60.0;
constexpr double mediumWindowEndSeconds = 600.0;
constexpr double mediumWindowStepSeconds = 0.5;
constexpr double coarseWindowStepSeconds = 2.0;

struct QuiescentColumnParameters {
    double bulkMassKilograms = 0.0;
    double skinMassKilograms = 0.0;
    double conductiveExchangeWattsPerSquareMeterKelvin = 0.0;
    double spaceTemperatureKelvin = 2.725;
    double greenhouseBlanketingFactor = 1.0;
};

[[nodiscard]] QuiescentColumnParameters buildColumnParameters(
    const QuiescentAmbientOceanReference& reference) noexcept {
    const double skinThicknessMeters = computeRadiativeSkinThicknessMeters(reference.referenceDepthMeters);
    const double bulkThicknessMeters = std::max(0.0, reference.referenceDepthMeters - skinThicknessMeters);
    const double density = std::max(reference.referenceCell.densityKilogramsPerCubicMeter, 1.0);
    const double conductiveLayerMeters =
        std::max(1.0e-6, std::min(defaultRadiativeConductiveBoundaryLayerMeters, reference.referenceDepthMeters));
    return QuiescentColumnParameters{
        .bulkMassKilograms = density * bulkThicknessMeters,
        .skinMassKilograms = density * skinThicknessMeters,
        .conductiveExchangeWattsPerSquareMeterKelvin =
            std::max(0.0, reference.referenceCell.thermalConductivityWattsPerMeterKelvin) / conductiveLayerMeters,
        .spaceTemperatureKelvin = std::max(0.0, reference.spaceTemperatureKelvin),
        .greenhouseBlanketingFactor = std::isfinite(reference.greenhouseBlanketingFactor)
                                          ? std::max(reference.greenhouseBlanketingFactor, 1.0)
                                          : 1.0,
    };
}

void advanceSingleQuiescentStep(const SurfaceFlowCellState& cell, const QuiescentColumnParameters& parameters,
                                double stepSeconds, double& bulkTemperatureKelvinInOut,
                                double& skinTemperatureKelvinInOut) noexcept {
    if (!(stepSeconds > 0.0)) {
        return;
    }
    const double bulkEnergy = parameters.bulkMassKilograms *
                              computeCellSpecificInternalEnergyJoulesPerKilogram(cell, bulkTemperatureKelvinInOut);
    const double skinEnergy = parameters.skinMassKilograms *
                              computeCellSpecificInternalEnergyJoulesPerKilogram(cell, skinTemperatureKelvinInOut);
    const auto solved = solveCoupledTwoLayerCellTemperatures(
        cell, parameters.bulkMassKilograms, parameters.skinMassKilograms, 1.0, stepSeconds, bulkEnergy, skinEnergy,
        parameters.conductiveExchangeWattsPerSquareMeterKelvin, parameters.spaceTemperatureKelvin,
        bulkTemperatureKelvinInOut, skinTemperatureKelvinInOut, parameters.greenhouseBlanketingFactor);
    bulkTemperatureKelvinInOut = solved.bulkTemperatureKelvin;
    skinTemperatureKelvinInOut = solved.skinTemperatureKelvin;
}

[[nodiscard]] double selectPiecewiseFixedStepSeconds(double currentElapsedSeconds) noexcept {
    if (currentElapsedSeconds < fineCanonicalWindowSeconds - 1.0e-9) {
        return defaultLocalFlowMaximumSubstepSeconds;
    }
    if (currentElapsedSeconds < mediumWindowEndSeconds - 1.0e-9) {
        return mediumWindowStepSeconds;
    }
    return coarseWindowStepSeconds;
}

} // namespace

QuiescentAmbientOceanReference buildQuiescentAmbientOceanReference(const LocalSurfaceFlowPatch& patch) noexcept {
    if (!patch.hasActiveMobileFlow || patch.state.cells.empty()) {
        return {};
    }
    SurfaceFlowCellState averageCell{};
    averageCell.densityKilogramsPerCubicMeter = 0.0;
    averageCell.specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    averageCell.thermalConductivityWattsPerMeterKelvin = 0.0;
    averageCell.latentHeatOfFusionJoulesPerKilogram = 0.0;
    averageCell.solidusTemperatureKelvin = 0.0;
    averageCell.liquidusTemperatureKelvin = 0.0;
    averageCell.surfaceEmissivity = 0.0;
    averageCell.surfaceAlbedo = 0.0;
    averageCell.solarIrradianceWattsPerSquareMeter = 0.0;
    averageCell.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    averageCell.substrateTemperatureKelvin = 0.0;
    std::size_t wetCount = 0U;
    double meanBulkTemperatureKelvin = 0.0;
    double meanInitialSkinTemperatureKelvin = 0.0;
    double meanDepthMeters = 0.0;
    const bool hasInitialSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (cell.mobileDepthMeters <= 0.05 || cell.liquidMassFraction <= 0.1) {
            continue;
        }
        const double cellInitialSkinTemperatureKelvin =
            (hasInitialSkinTemperatures && std::isfinite(patch.cellSkinTemperaturesKelvin[cellIndex]) &&
             patch.cellSkinTemperaturesKelvin[cellIndex] > 0.0)
                ? std::clamp(patch.cellSkinTemperaturesKelvin[cellIndex], 1.0, cell.temperatureKelvin)
                : cell.temperatureKelvin;
        meanBulkTemperatureKelvin += cell.temperatureKelvin;
        meanInitialSkinTemperatureKelvin += cellInitialSkinTemperatureKelvin;
        meanDepthMeters += cell.mobileDepthMeters;
        averageCell.densityKilogramsPerCubicMeter += cell.densityKilogramsPerCubicMeter;
        averageCell.specificHeatCapacityJoulesPerKilogramKelvin += cell.specificHeatCapacityJoulesPerKilogramKelvin;
        averageCell.thermalConductivityWattsPerMeterKelvin += cell.thermalConductivityWattsPerMeterKelvin;
        averageCell.latentHeatOfFusionJoulesPerKilogram += cell.latentHeatOfFusionJoulesPerKilogram;
        averageCell.solidusTemperatureKelvin += cell.solidusTemperatureKelvin;
        averageCell.liquidusTemperatureKelvin += cell.liquidusTemperatureKelvin;
        averageCell.surfaceEmissivity += cell.surfaceEmissivity;
        averageCell.surfaceAlbedo += cell.surfaceAlbedo;
        averageCell.solarIrradianceWattsPerSquareMeter += cell.solarIrradianceWattsPerSquareMeter;
        averageCell.substrateConductanceWattsPerSquareMeterKelvin += cell.substrateConductanceWattsPerSquareMeterKelvin;
        averageCell.substrateTemperatureKelvin += cell.substrateTemperatureKelvin;
        ++wetCount;
    }
    if (wetCount == 0U) {
        return {};
    }
    const double inverseCount = 1.0 / static_cast<double>(wetCount);
    meanBulkTemperatureKelvin *= inverseCount;
    meanInitialSkinTemperatureKelvin *= inverseCount;
    meanDepthMeters *= inverseCount;
    averageCell.densityKilogramsPerCubicMeter *= inverseCount;
    averageCell.specificHeatCapacityJoulesPerKilogramKelvin *= inverseCount;
    averageCell.thermalConductivityWattsPerMeterKelvin *= inverseCount;
    averageCell.latentHeatOfFusionJoulesPerKilogram *= inverseCount;
    averageCell.solidusTemperatureKelvin *= inverseCount;
    averageCell.liquidusTemperatureKelvin *= inverseCount;
    averageCell.surfaceEmissivity *= inverseCount;
    averageCell.surfaceAlbedo *= inverseCount;
    averageCell.solarIrradianceWattsPerSquareMeter *= inverseCount;
    averageCell.substrateConductanceWattsPerSquareMeterKelvin *= inverseCount;
    averageCell.substrateTemperatureKelvin *= inverseCount;
    if (!(meanBulkTemperatureKelvin > averageCell.solidusTemperatureKelvin) ||
        !(averageCell.liquidusTemperatureKelvin > averageCell.solidusTemperatureKelvin)) {
        return {};
    }

    const double clampedInitialSkinTemperatureKelvin =
        std::clamp(meanInitialSkinTemperatureKelvin, 1.0, meanBulkTemperatureKelvin);
    return QuiescentAmbientOceanReference{
        .valid = true,
        .referenceCell = averageCell,
        .referenceBulkTemperatureKelvin = meanBulkTemperatureKelvin,
        .referenceInitialSkinTemperatureKelvin = clampedInitialSkinTemperatureKelvin,
        .referenceDepthMeters = meanDepthMeters,
        .spaceTemperatureKelvin = std::max(0.0, patch.solverConfiguration.spaceTemperatureKelvin),
        .greenhouseBlanketingFactor =
            std::isfinite(patch.greenhouseBlanketingFactor) ? std::max(patch.greenhouseBlanketingFactor, 1.0) : 1.0,
        .cachedCanonicalSubsteps = 0U,
        .cachedElapsedSeconds = 0.0,
        .cachedBulkTemperatureKelvin = meanBulkTemperatureKelvin,
        .cachedSkinTemperatureKelvin = clampedInitialSkinTemperatureKelvin,
    };
}

AmbientQuiescentSkinState solveQuiescentAmbientSkinStateIncremental(QuiescentAmbientOceanReference& reference,
                                                                    double elapsedSeconds,
                                                                    std::uint64_t canonicalSubsteps) noexcept {
    if (!reference.valid || !std::isfinite(elapsedSeconds) || !(elapsedSeconds > 0.0)) {
        return {};
    }
    const double effectiveElapsed =
        canonicalSubsteps > 0U
            ? std::min(static_cast<double>(canonicalSubsteps) * defaultLocalFlowMaximumSubstepSeconds,
                       maximumQuiescentCoolingHorizonSeconds)
            : std::min(elapsedSeconds, maximumQuiescentCoolingHorizonSeconds);
    if (!(effectiveElapsed > 0.0)) {
        return {};
    }

    const double initialSkinTemperatureKelvin =
        (reference.referenceInitialSkinTemperatureKelvin > 0.0)
            ? std::clamp(reference.referenceInitialSkinTemperatureKelvin, 1.0, reference.referenceBulkTemperatureKelvin)
            : reference.referenceBulkTemperatureKelvin;
    if (reference.cachedElapsedSeconds > effectiveElapsed + 1.0e-12 || !(reference.cachedSkinTemperatureKelvin > 0.0)) {
        reference.cachedCanonicalSubsteps = 0U;
        reference.cachedElapsedSeconds = 0.0;
        reference.cachedBulkTemperatureKelvin = reference.referenceBulkTemperatureKelvin;
        reference.cachedSkinTemperatureKelvin = initialSkinTemperatureKelvin;
    }

    const QuiescentColumnParameters parameters = buildColumnParameters(reference);
    while (reference.cachedElapsedSeconds < effectiveElapsed - 1.0e-12) {
        const double stepSeconds = selectPiecewiseFixedStepSeconds(reference.cachedElapsedSeconds);
        const double remaining = effectiveElapsed - reference.cachedElapsedSeconds;
        if (remaining + 1.0e-12 < stepSeconds) {
            break;
        }
        advanceSingleQuiescentStep(reference.referenceCell, parameters, stepSeconds,
                                   reference.cachedBulkTemperatureKelvin, reference.cachedSkinTemperatureKelvin);
        if (stepSeconds == defaultLocalFlowMaximumSubstepSeconds) {
            ++reference.cachedCanonicalSubsteps;
            reference.cachedElapsedSeconds =
                static_cast<double>(reference.cachedCanonicalSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        } else {
            reference.cachedElapsedSeconds += stepSeconds;
        }
    }

    double finalBulkTemperature = reference.cachedBulkTemperatureKelvin;
    double finalSkinTemperature = reference.cachedSkinTemperatureKelvin;
    const double remainderSeconds = effectiveElapsed - reference.cachedElapsedSeconds;
    if (remainderSeconds > 1.0e-12) {
        advanceSingleQuiescentStep(reference.referenceCell, parameters, remainderSeconds, finalBulkTemperature,
                                   finalSkinTemperature);
    }

    return AmbientQuiescentSkinState{
        .referenceBulkTemperatureKelvin = reference.referenceBulkTemperatureKelvin,
        .referenceInitialSkinTemperatureKelvin = initialSkinTemperatureKelvin,
        .quiescentSkinTemperatureKelvin =
            std::clamp(finalSkinTemperature, 1.0, reference.referenceBulkTemperatureKelvin),
        .solidusTemperatureKelvin = reference.referenceCell.solidusTemperatureKelvin,
        .liquidusTemperatureKelvin = reference.referenceCell.liquidusTemperatureKelvin,
    };
}

AmbientQuiescentSkinState solveQuiescentAmbientSkinStateAtElapsedSeconds(
    const QuiescentAmbientOceanReference& reference, double elapsedSeconds, std::uint64_t canonicalSubsteps) noexcept {
    QuiescentAmbientOceanReference scratch = reference;
    return solveQuiescentAmbientSkinStateIncremental(scratch, elapsedSeconds, canonicalSubsteps);
}

AmbientQuiescentSkinState solveQuiescentAmbientSkinState(const LocalSurfaceFlowPatch& patch) noexcept {
    if (!patch.hasActiveMobileFlow || !(patch.localElapsedSeconds > 0.0) || patch.state.cells.empty()) {
        return {};
    }
    const QuiescentAmbientOceanReference reference = patch.quiescentAmbientReference.valid
                                                         ? patch.quiescentAmbientReference
                                                         : buildQuiescentAmbientOceanReference(patch);
    return solveQuiescentAmbientSkinStateAtElapsedSeconds(reference, patch.localElapsedSeconds,
                                                          patch.completedCanonicalSubsteps);
}

double evaluateQuiescentAmbientSkinRatio(LocalSurfaceFlowPatch& patch, double elapsedSeconds,
                                         std::uint64_t canonicalSubsteps) noexcept {
    if (!patch.quiescentAmbientReference.valid) {
        patch.quiescentAmbientReference = buildQuiescentAmbientOceanReference(patch);
    }
    const AmbientQuiescentSkinState ambient =
        solveQuiescentAmbientSkinStateIncremental(patch.quiescentAmbientReference, elapsedSeconds, canonicalSubsteps);
    if (!(ambient.referenceBulkTemperatureKelvin > 0.0) || !(ambient.quiescentSkinTemperatureKelvin > 0.0)) {
        return 0.0;
    }
    return std::clamp(ambient.quiescentSkinTemperatureKelvin / ambient.referenceBulkTemperatureKelvin, 0.0, 1.0);
}

} // namespace derivean::engine::surfaceFlowPatch
