#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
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
using SoluteConcentrationArray = std::array<double, maximumReactiveSoluteSpeciesCount>;

bool verifyAllSpansRespectPhysicalPackingAndPoreCapacity(const StratifiedMatterVolume& volume,
                                                         const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    for (const StratifiedColumnSpan& span : volume.spans) {
        const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);
        const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
        const double thicknessMeters = span.topElevationMeters - span.bottomElevationMeters;
        const double minimumPorosity = std::max(solidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
        const double solidVolumeDepth =
            span.solidMassKilogramsPerSquareMeter /
            std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
        const double maximumSolidVolume = thicknessMeters * (1.0 - minimumPorosity);
        const double maximumFluidMass =
            span.porosityFraction * thicknessMeters * std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        if (thicknessMeters <= minimumSpanThicknessMeters || solidVolumeDepth > maximumSolidVolume + 1.0e-9 ||
            span.poreFluid.carrierFluidMassKilogramsPerSquareMeter > maximumFluidMass + 1.0e-7) {
            return false;
        }
    }
    return true;
}

bool verifyTwoStepCorridorLateralWallTalusAccumulation() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const SoluteConcentrationArray zeroSolutes{};
    const auto makeWallSpan = [&]() noexcept {
        return makeStratifiedColumnSpan(0.0, 5.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.25, 0.05, 0.40, 293.15,
                                        aqueousCarrierFluidRowIndex, 0.70, zeroSolutes, catalog);
    };
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(
        3U, 1U, 1.0, 0.0, 0.0, 0.0, {{makeWallSpan()}, {}, {makeWallSpan()}}, catalog);
    const double initialWallSolidMass = getColumnSpans(volume, 0U, 0U)[0U].solidMassKilogramsPerSquareMeter;

    StratifiedEvolutionParameters parameters{.stepDeltaSeconds = 86'400.0,
                                             .enablePercolationAndImbibition = false,
                                             .enablePoreFluidSolidification = false,
                                             .enableReactiveMineralTransfer = false,
                                             .enableStressControlledWeathering = true,
                                             .enableOverhangCollapse = false,
                                             .weatheredGrainExportFraction = 0.0};

    double previousCorridorSolidMass = 0.0;
    for (int stepIndex = 0; stepIndex < 2; ++stepIndex) {
        const StratifiedEvolutionStepReport report = advanceStratifiedContinuumStep(volume, catalog, parameters);
        const auto westSpans = getColumnSpans(volume, 0U, 0U);
        const auto corridorSpans = getColumnSpans(volume, 1U, 0U);
        const auto eastSpans = getColumnSpans(volume, 2U, 0U);
        if (!(report.stepAccepted && report.maximumRelativeMassError < 1.0e-12 &&
              report.stepBoundaryFluxes.weatheredExportSolidMassKilograms == 0.0 && westSpans.size() == 1U &&
              corridorSpans.size() == 1U && eastSpans.size() == 1U &&
              verifyAllSpansRespectPhysicalPackingAndPoreCapacity(volume, catalog))) {
            std::printf("stratifiedContinuum FAIL: P1-A corridor step=%d export=%.6f count=%zu\n", stepIndex,
                        report.stepBoundaryFluxes.weatheredExportSolidMassKilograms, corridorSpans.size());
            return false;
        }
        const double westLost = initialWallSolidMass - westSpans[0U].solidMassKilogramsPerSquareMeter;
        const double eastLost = initialWallSolidMass - eastSpans[0U].solidMassKilogramsPerSquareMeter;
        const double corridorSolidMass = corridorSpans[0U].solidMassKilogramsPerSquareMeter;
        if (!(westLost > 1.0 && std::abs(westLost - eastLost) < 1.0e-10 &&
              std::abs(corridorSolidMass - (westLost + eastLost)) < 1.0e-9 &&
              corridorSolidMass > previousCorridorSolidMass + 1.0 &&
              std::abs(corridorSpans[0U].bottomElevationMeters) < 1.0e-12)) {
            std::printf("stratifiedContinuum FAIL: P1-A corridor symmetry step=%d west=%.4f east=%.4f cor=%.4f\n",
                        stepIndex, westLost, eastLost, corridorSolidMass);
            return false;
        }
        previousCorridorSolidMass = corridorSolidMass;
    }
    return true;
}

bool verifyMultiSpanUnsupportedStackWeatheringTalusOrdering() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    // Freeze abutment pillar weathering so the test isolates the 4-span unsupported stack [1..5] over [0, 1].
    catalog.solidMaterialRows[ironOxideEndMemberSolidRowIndex].baselineRecessionRateMetersPerSecond = 0.0;
    const SoluteConcentrationArray zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(3U * 3U);
    const auto makePillarSpan = [&]() noexcept {
        return makeStratifiedColumnSpan(0.0, 5.0, ironOxideEndMemberSolidRowIndex, 0.10, 0.95, 0.0, 293.15,
                                        aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog);
    };
    columns[1U * 3U + 0U] = {makePillarSpan()};
    columns[1U * 3U + 2U] = {makePillarSpan()};
    for (int layerIndex = 1; layerIndex <= 4; ++layerIndex) {
        columns[1U * 3U + 1U].push_back(
            makeStratifiedColumnSpan(static_cast<double>(layerIndex), static_cast<double>(layerIndex + 1),
                                     coarseSiliciclasticEndMemberSolidRowIndex, 0.22, 0.35, 0.15, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.45, zeroSolutes, catalog));
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(3U, 3U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    const double initialSingleLayerSolidMass = getColumnSpans(volume, 1U, 1U)[0U].solidMassKilogramsPerSquareMeter;

    StratifiedEvolutionParameters parameters{.stepDeltaSeconds = 43'200.0,
                                             .enablePercolationAndImbibition = false,
                                             .enablePoreFluidSolidification = false,
                                             .enableReactiveMineralTransfer = false,
                                             .enableStressControlledWeathering = true,
                                             .enableOverhangCollapse = false,
                                             .weatheredGrainExportFraction = 0.0};
    const StratifiedEvolutionStepReport report = advanceStratifiedContinuumStep(volume, catalog, parameters);
    const auto centerSpans = getColumnSpans(volume, 1U, 1U);
    if (!(report.stepAccepted && report.maximumRelativeMassError < 1.0e-12 &&
          report.stepBoundaryFluxes.weatheredExportSolidMassKilograms == 0.0 && centerSpans.size() == 5U &&
          std::abs(centerSpans[0U].bottomElevationMeters) < 1.0e-12 && centerSpans[0U].topElevationMeters > 0.0 &&
          centerSpans[0U].topElevationMeters < centerSpans[1U].bottomElevationMeters &&
          verifyAllSpansRespectPhysicalPackingAndPoreCapacity(volume, catalog))) {
        std::printf("stratifiedContinuum FAIL: P1-A stack spans=%zu export=%.6f\n", centerSpans.size(),
                    report.stepBoundaryFluxes.weatheredExportSolidMassKilograms);
        return false;
    }

    double totalDetachedFromFourLayers = 0.0;
    for (std::size_t layerOffset = 1U; layerOffset <= 4U; ++layerOffset) {
        const double lostSolid =
            initialSingleLayerSolidMass - centerSpans[layerOffset].solidMassKilogramsPerSquareMeter;
        if (!(lostSolid > 1.0e-3 &&
              centerSpans[layerOffset].topElevationMeters <= static_cast<double>(layerOffset + 1U) + 1.0e-9 &&
              centerSpans[layerOffset].bottomElevationMeters >= static_cast<double>(layerOffset) - 1.0e-9)) {
            std::printf("stratifiedContinuum FAIL: P1-A stack layer=%zu lost=%.4f\n", layerOffset, lostSolid);
            return false;
        }
        totalDetachedFromFourLayers += lostSolid;
    }
    return std::abs(centerSpans[0U].solidMassKilogramsPerSquareMeter - totalDetachedFromFourLayers) < 1.0e-9;
}

bool verifyChokedUnderArchCavityAndWetMeltAdoptionOntoDryTalus() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    // Freeze caprock weathering so the intact arch roof stays fixed at [1.004, 3.000] during choked deposition.
    catalog.solidMaterialRows[ironOxideEndMemberSolidRowIndex].baselineRecessionRateMetersPerSecond = 0.0;
    const SoluteConcentrationArray zeroSolutes{};
    const SoluteConcentrationArray meltSolutes{0.0, 0.80, 0.25, 0.0};

    // Part A: Dense floor [0.0, 1.000] below choked 4 mm cavity [1.000, 1.004] beneath intact arch [1.004, 3.000].
    StratifiedMatterVolume chokedVolume = buildStratifiedVolumeFromColumnSpans(
        3U, 1U, 1.0, 0.0, 0.0, 0.0,
        {{makeStratifiedColumnSpan(0.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.02, 0.60, 1'450.0,
                                   silicateMeltCarrierFluidRowIndex, 0.90, meltSolutes, catalog)},
         {makeStratifiedColumnSpan(0.0, 1.000, ironOxideEndMemberSolidRowIndex, 0.021, 0.95, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog),
          makeStratifiedColumnSpan(1.004, 3.000, ironOxideEndMemberSolidRowIndex, 0.10, 0.98, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog)},
         {makeStratifiedColumnSpan(0.0, 3.000, ironOxideEndMemberSolidRowIndex, 0.10, 0.98, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog)}},
        catalog);
    StratifiedEvolutionParameters parameters{.stepDeltaSeconds = 86'400.0 * 5.0,
                                             .enablePercolationAndImbibition = false,
                                             .enablePoreFluidSolidification = false,
                                             .enableReactiveMineralTransfer = false,
                                             .enableStressControlledWeathering = true,
                                             .enableOverhangCollapse = false,
                                             .weatheredGrainExportFraction = 0.0};
    const StratifiedEvolutionStepReport chokedReport =
        advanceStratifiedContinuumStep(chokedVolume, catalog, parameters);
    const auto chokedSpans = getColumnSpans(chokedVolume, 1U, 0U);
    if (!(chokedReport.stepAccepted && chokedReport.maximumRelativeMassError < 1.0e-12 && chokedSpans.size() == 2U &&
          chokedSpans[0U].topElevationMeters <= 1.004 + 1.0e-12 &&
          std::abs(chokedSpans[1U].bottomElevationMeters - 1.004) < 1.0e-12 &&
          chokedSpans[0U].carrierFluidPropertyRowIndex == silicateMeltCarrierFluidRowIndex &&
          verifyAllSpansRespectPhysicalPackingAndPoreCapacity(chokedVolume, catalog))) {
        std::printf("stratifiedContinuum FAIL: P1-B choked cavity floorTop=%.6f archBot=%.6f row=%u\n",
                    chokedSpans[0U].topElevationMeters, chokedSpans.back().bottomElevationMeters,
                    chokedSpans[0U].carrierFluidPropertyRowIndex);
        return false;
    }

    // Part B: Dry unconsolidated floor talus [0.0, 0.998] below [1.004, 3.000] adopts silicateMeltCarrierFluidRowIndex.
    StratifiedMatterVolume dryTalusVolume = buildStratifiedVolumeFromColumnSpans(
        3U, 1U, 1.0, 0.0, 0.0, 0.0,
        {{makeStratifiedColumnSpan(0.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.02, 0.60, 1'450.0,
                                   silicateMeltCarrierFluidRowIndex, 0.90, meltSolutes, catalog)},
         {makeStratifiedColumnSpan(0.0, 0.998, coarseSiliciclasticEndMemberSolidRowIndex, defaultTalusPorosityFraction,
                                   0.0, 1.0, 293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog),
          makeStratifiedColumnSpan(1.004, 3.000, ironOxideEndMemberSolidRowIndex, 0.10, 0.98, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog)},
         {makeStratifiedColumnSpan(0.0, 3.000, ironOxideEndMemberSolidRowIndex, 0.10, 0.98, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog)}},
        catalog);
    const StratifiedEvolutionStepReport dryTalusReport =
        advanceStratifiedContinuumStep(dryTalusVolume, catalog, parameters);
    const auto dryTalusSpans = getColumnSpans(dryTalusVolume, 1U, 0U);
    if (!(dryTalusReport.stepAccepted && dryTalusReport.maximumRelativeMassError < 1.0e-12 &&
          dryTalusSpans.size() == 2U && dryTalusSpans[0U].topElevationMeters <= 1.004 + 1.0e-12 &&
          std::abs(dryTalusSpans[1U].bottomElevationMeters - 1.004) < 1.0e-12 &&
          dryTalusSpans[0U].carrierFluidPropertyRowIndex == silicateMeltCarrierFluidRowIndex &&
          dryTalusSpans[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter > 1.0 &&
          verifyAllSpansRespectPhysicalPackingAndPoreCapacity(dryTalusVolume, catalog))) {
        std::printf("stratifiedContinuum FAIL: P1-B dry talus melt adoption floorTop=%.6f row=%u fluid=%.3f\n",
                    dryTalusSpans[0U].topElevationMeters, dryTalusSpans[0U].carrierFluidPropertyRowIndex,
                    dryTalusSpans[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumTalusContracts() {
    return verifyTwoStepCorridorLateralWallTalusAccumulation() &&
           verifyMultiSpanUnsupportedStackWeatheringTalusOrdering() &&
           verifyChokedUnderArchCavityAndWetMeltAdoptionOntoDryTalus();
}

} // namespace derivean::engine::test
