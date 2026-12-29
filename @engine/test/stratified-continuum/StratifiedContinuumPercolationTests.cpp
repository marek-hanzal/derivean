#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;

bool verifyConstitutiveAndLayeredDarcyLaws() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const SolidMatrixPropertyRow& permeableRow = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
    const SolidMatrixPropertyRow& sealingRow = catalog.solidMaterialRows[fineArgillaceousEndMemberSolidRowIndex];
    const CarrierFluidPropertyRow& aqueousRow = catalog.carrierFluidRows[aqueousCarrierFluidRowIndex];

    const double internalReflectionAqueous = computeLeknerDorfInternalReflectionProbability(4.0 / 3.0);
    const double dryFactor = computeLeknerDorfWetDarkeningFactor(1.333, 0.44, 0.0);
    const double halfWetFactor = computeLeknerDorfWetDarkeningFactor(1.333, 0.44, 0.5);
    const double fullWetFactor = computeLeknerDorfWetDarkeningFactor(1.333, 0.44, 1.0);
    const double higherIndexWetFactor = computeLeknerDorfWetDarkeningFactor(1.53, 0.44, 1.0);
    if (!(std::abs(internalReflectionAqueous - 0.4748) < 0.002 && std::abs(dryFactor - 1.0) < 1.0e-12 &&
          halfWetFactor < dryFactor && fullWetFactor < halfWetFactor && fullWetFactor > 0.35 &&
          higherIndexWetFactor < fullWetFactor)) {
        std::printf("stratifiedContinuum FAIL: Lekner-Dorf probability=%.6f\n", internalReflectionAqueous);
        return false;
    }

    const double fracturePermeabilityLow = computeSnowFracturePermeabilitySquareMeters(0.25, 2.0e-3, 1.0);
    const double fracturePermeabilityHigh = computeSnowFracturePermeabilitySquareMeters(0.50, 2.0e-3, 1.0);
    if (!(fracturePermeabilityLow > 0.0 &&
          std::abs((fracturePermeabilityHigh / fracturePermeabilityLow) - 8.0) < 1.0e-12)) {
        std::printf("stratifiedContinuum FAIL: Snow cubic ratio=%.12f\n",
                    fracturePermeabilityHigh / fracturePermeabilityLow);
        return false;
    }

    const double permeabilityUpper =
        computeKozenyCarmanPermeabilitySquareMeters(0.28, permeableRow.characteristicGrainDiameterMeters);
    const double permeabilityLower =
        computeKozenyCarmanPermeabilitySquareMeters(0.18, sealingRow.characteristicGrainDiameterMeters);
    const double analyticLayeredFlux = computeAnalyticalLayeredDarcyFluxMetersPerSecond(
        1.0, permeabilityUpper, 1.0, permeabilityLower, aqueousRow.fluidDensityKilogramsPerCubicMeter,
        aqueousRow.referenceDynamicViscosityPascalSeconds, catalog.surfaceGravityMetersPerSecondSquared, 2.0);
    const double expectedHarmonic = 2.0 / ((1.0 / permeabilityUpper) + (1.0 / permeabilityLower));
    const double expectedFlux =
        (expectedHarmonic * aqueousRow.fluidDensityKilogramsPerCubicMeter *
         catalog.surfaceGravityMetersPerSecondSquared / aqueousRow.referenceDynamicViscosityPascalSeconds);
    if (!(analyticLayeredFlux > 0.0 && std::abs(analyticLayeredFlux - expectedFlux) / expectedFlux < 1.0e-12)) {
        std::printf("stratifiedContinuum FAIL: layered Darcy flux actual=%.6e expected=%.6e\n", analyticLayeredFlux,
                    expectedFlux);
        return false;
    }

    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> unsealedColumns(1U);
    unsealedColumns[0U] = {
        makeStratifiedColumnSpan(0.0, 1.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.28, 0.5, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.08, zeroSolutes, catalog),
        makeStratifiedColumnSpan(1.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.28, 0.5, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.98, zeroSolutes, catalog),
    };
    std::vector<std::vector<StratifiedColumnSpan>> sealedColumns(1U);
    sealedColumns[0U] = {
        makeStratifiedColumnSpan(0.0, 1.0, fineArgillaceousEndMemberSolidRowIndex, 0.18, 0.5, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.15, zeroSolutes, catalog),
        makeStratifiedColumnSpan(1.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.28, 0.5, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.98, zeroSolutes, catalog),
    };
    StratifiedMatterVolume unsealedVolume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(unsealedColumns), catalog);
    StratifiedMatterVolume sealedVolume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(sealedColumns), catalog);

    StratifiedEvolutionParameters parameters{};
    parameters.stepDeltaSeconds = 240.0;
    parameters.percolationSubstepCount = 12U;
    parameters.enableReactiveMineralTransfer = false;
    parameters.enableStressControlledWeathering = false;
    parameters.enableOverhangCollapse = false;
    parameters.enableLateralSeepageOutflow = false;
    parameters.enableExposedFaceEvaporation = false;

    const StratifiedEvolutionStepReport unsealedReport =
        advanceStratifiedContinuumStep(unsealedVolume, catalog, parameters);
    const StratifiedEvolutionStepReport sealedReport =
        advanceStratifiedContinuumStep(sealedVolume, catalog, parameters);
    const double upperSaturationUnsealed = getColumnSpans(unsealedVolume, 0U, 0U)[1U].poreFluid.saturationFraction;
    const double upperSaturationSealed = getColumnSpans(sealedVolume, 0U, 0U)[1U].poreFluid.saturationFraction;
    if (!(unsealedReport.stepAccepted && sealedReport.stepAccepted &&
          unsealedReport.maximumRelativeMassError < 1.0e-12 && sealedReport.maximumRelativeMassError < 1.0e-12 &&
          upperSaturationSealed > upperSaturationUnsealed + 0.10)) {
        std::printf("stratifiedContinuum FAIL: perched retention sealed=%.4f unsealed=%.4f\n", upperSaturationSealed,
                    upperSaturationUnsealed);
        return false;
    }
    return true;
}

bool verifyVanGenuchtenCapillaryImbibitionEquilibrium() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const SolidMatrixPropertyRow& solidRow = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
    const CarrierFluidPropertyRow& fluidRow = catalog.carrierFluidRows[aqueousCarrierFluidRowIndex];
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    constexpr std::uint32_t layerCount = 8U;
    constexpr double layerThicknessMeters = 0.25;
    std::vector<std::vector<StratifiedColumnSpan>> columns(1U);
    for (std::uint32_t layerIndex = 0U; layerIndex < layerCount; ++layerIndex) {
        const double bottomMeters = static_cast<double>(layerIndex) * layerThicknessMeters;
        const double initialSaturation = (layerIndex == 0U) ? 1.0 : solidRow.residualSaturationFraction + 0.02;
        columns[0U].push_back(makeStratifiedColumnSpan(
            bottomMeters, bottomMeters + layerThicknessMeters, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.5,
            0.0, 293.15, aqueousCarrierFluidRowIndex, initialSaturation, zeroSolutes, catalog));
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    StratifiedEvolutionParameters parameters{};
    parameters.stepDeltaSeconds = 2'000.0;
    parameters.percolationSubstepCount = 40U;
    parameters.enableReactiveMineralTransfer = false;
    parameters.enableStressControlledWeathering = false;
    parameters.enableOverhangCollapse = false;
    parameters.enableLateralSeepageOutflow = false;
    parameters.enableExposedFaceEvaporation = false;
    parameters.enableFixedBasalFluidTable = true;
    parameters.fixedBasalFluidTableElevationMeters = 0.5 * layerThicknessMeters;

    double worstMassError = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < 60U; ++stepIndex) {
        const StratifiedEvolutionStepReport report = advanceStratifiedContinuumStep(volume, catalog, parameters);
        if (!report.stepAccepted) {
            return false;
        }
        worstMassError = std::max(worstMassError, report.maximumRelativeMassError);
    }

    const auto spans = getColumnSpans(volume, 0U, 0U);
    double maximumSaturationDifference = 0.0;
    for (std::uint32_t layerIndex = 1U; layerIndex < layerCount; ++layerIndex) {
        const double midpointMeters = (static_cast<double>(layerIndex) + 0.5) * layerThicknessMeters;
        const double elevationAboveTable = midpointMeters - parameters.fixedBasalFluidTableElevationMeters;
        const double analyticEffectiveSaturation =
            computeVanGenuchtenInverseEffectiveSaturation(-elevationAboveTable, solidRow, fluidRow);
        const double analyticSaturation = solidRow.residualSaturationFraction +
                                          (1.0 - solidRow.residualSaturationFraction) * analyticEffectiveSaturation;
        maximumSaturationDifference = std::max(
            maximumSaturationDifference, std::abs(spans[layerIndex].poreFluid.saturationFraction - analyticSaturation));
    }

    const bool roseAboveDry = spans[2U].poreFluid.saturationFraction > 0.55 &&
                              spans[1U].poreFluid.wetDarkeningReflectanceFactor <
                                  spans[layerCount - 1U].poreFluid.wetDarkeningReflectanceFactor;
    if (!(roseAboveDry && maximumSaturationDifference < 0.01 && worstMassError < 1.0e-12)) {
        std::printf("stratifiedContinuum FAIL: vanGenuchten maximumDifference=%.5f massError=%.3e\n",
                    maximumSaturationDifference, worstMassError);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumPercolation() {
    return verifyConstitutiveAndLayeredDarcyLaws() && verifyVanGenuchtenCapillaryImbibitionEquilibrium();
}

} // namespace derivean::engine::test
