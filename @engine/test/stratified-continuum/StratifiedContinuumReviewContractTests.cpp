#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateMultiSpanAirClearance.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;

using SoluteConcentrationArray = std::array<double, maximumReactiveSoluteSpeciesCount>;

StratifiedColumnSpan makeDrySpan(double bottom, double top, std::uint32_t materialRow, double porosity,
                                 double cementation, const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    return makeStratifiedColumnSpan(bottom, top, materialRow, porosity, cementation, 0.0, 293.15,
                                    aqueousCarrierFluidRowIndex, 0.0, SoluteConcentrationArray{}, catalog);
}

bool verifyThreeSpanCollapseAndVerticalStackBridgeEquilibrium() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    SolidMatrixPropertyRow& weakRow = catalog.solidMaterialRows[permeableGranularSolidRowIndex];
    weakRow.uncementedTensileStrengthMegapascals = 0.0;
    weakRow.cementedTensileStrengthMegapascals = 0.05;

    // P1-1: 3-span column: floor [0, 1], collapsing lower cantilever [3, 5], intact upper bridge [9, 11].
    StratifiedMatterVolume threeSpanVolume = buildStratifiedVolumeFromColumnSpans(
        4U, 1U, 1.0, 0.0, 0.0, 0.0,
        {{makeDrySpan(0.0, 11.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog)},
         {makeDrySpan(0.0, 1.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog),
          makeDrySpan(3.0, 5.0, permeableGranularSolidRowIndex, 0.25, 0.10, catalog),
          makeDrySpan(9.0, 11.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog)},
         {makeDrySpan(0.0, 1.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog),
          makeDrySpan(9.0, 11.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog)},
         {makeDrySpan(0.0, 11.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, catalog)}},
        catalog);
    StratifiedEvolutionParameters collapseParameters{.enablePercolationAndImbibition = false,
                                                     .enablePoreFluidSolidification = false,
                                                     .enableReactiveMineralTransfer = false,
                                                     .enableStressControlledWeathering = false,
                                                     .enableOverhangCollapse = true};
    const StratifiedEvolutionStepReport collapseReport =
        advanceStratifiedContinuumStep(threeSpanVolume, catalog, collapseParameters);
    const auto middleSpans = getColumnSpans(threeSpanVolume, 1U, 0U);
    const double expectedTalusThickness = (2.0 * (1.0 - 0.25)) / (1.0 - defaultTalusPorosityFraction);
    if (!(collapseReport.stepAccepted && collapseReport.collapsedSpanCount == 1U &&
          collapseReport.maximumRelativeMassError < 1.0e-12 && middleSpans.size() == 3U &&
          std::abs(middleSpans[1U].bottomElevationMeters - 1.0) < 1.0e-9 &&
          std::abs(middleSpans[1U].topElevationMeters - (1.0 + expectedTalusThickness)) < 1.0e-9 &&
          std::abs(middleSpans[2U].bottomElevationMeters - 9.0) < 1.0e-9 &&
          std::abs(middleSpans[2U].topElevationMeters - 11.0) < 1.0e-9)) {
        std::printf("stratifiedContinuum FAIL: P1-1 three-span talus landing check\n");
        return false;
    }

    // P2-1: Caprock block [6, 8] resting at midspan on an intact 5-cell bridge [4, 6] between pillars [0, 6].
    std::vector<std::vector<StratifiedColumnSpan>> stackColumns(7U);
    for (std::uint32_t eastIndex = 0U; eastIndex < 7U; ++eastIndex) {
        if (eastIndex == 0U || eastIndex == 6U) {
            stackColumns[eastIndex].push_back(
                makeDrySpan(0.0, 6.0, ferruginousCementedCapSolidRowIndex, 0.10, 0.95, catalog));
        } else {
            stackColumns[eastIndex].push_back(
                makeDrySpan(4.0, 6.0, ferruginousCementedCapSolidRowIndex, 0.10, 0.95, catalog));
            if (eastIndex >= 2U && eastIndex <= 4U) {
                stackColumns[eastIndex].push_back(
                    makeDrySpan(6.0, 8.0, ferruginousCementedCapSolidRowIndex, 0.10, 0.95, catalog));
            }
        }
    }
    StratifiedMatterVolume stackVolume =
        buildStratifiedVolumeFromColumnSpans(7U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(stackColumns), catalog);
    const auto summaries = evaluateStratifiedStressField(stackVolume, catalog, collapseParameters);
    const StratifiedEvolutionStepReport stackReport =
        advanceStratifiedContinuumStep(stackVolume, catalog, collapseParameters);
    double totalGroundedBasalForceNewtons = 0.0;
    for (std::uint32_t eastIndex = 0U; eastIndex < 7U; ++eastIndex) {
        const std::size_t beginOffset = stackVolume.columnSpanOffsets[eastIndex];
        if (beginOffset < stackVolume.columnSpanOffsets[eastIndex + 1U] && summaries[beginOffset].isDirectlyGrounded) {
            totalGroundedBasalForceNewtons +=
                summaries[beginOffset].basalCompressiveStressMegapascals * pascalsPerMegapascal;
        }
    }
    const double expectedTotalWeightNewtons =
        stackReport.inventoryBefore.totalSystemMassKilograms * catalog.surfaceGravityMetersPerSecondSquared;
    const double forceRelativeError =
        std::abs(totalGroundedBasalForceNewtons - expectedTotalWeightNewtons) / expectedTotalWeightNewtons;
    if (!(stackReport.stepAccepted && stackReport.collapsedSpanCount == 0U && forceRelativeError < 1.0e-10)) {
        std::printf("stratifiedContinuum FAIL: P2-1 caprock-on-bridge collapsed=%llu forceErr=%.3e\n",
                    static_cast<unsigned long long>(stackReport.collapsedSpanCount), forceRelativeError);
        return false;
    }
    return true;
}

bool verifyClearanceLowAlcoveAndDiagonalDiskSymmetry() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();

    // P1-2: Low 1.50 m alcove [4.0, 5.5] under 25 m roof must report floor=4.0, ceiling=5.5 (never snap to 25.0).
    const std::array<StratifiedColumnSpan, 2U> lowAlcoveColumn{
        makeDrySpan(0.0, 4.0, permeableGranularSolidRowIndex, 0.2, 0.8, catalog),
        makeDrySpan(5.5, 25.0, ferruginousCementedCapSolidRowIndex, 0.1, 0.9, catalog),
    };
    const MultiSpanAirClearanceResult lowAlcove = evaluateMultiSpanColumnAirClearance(lowAlcoveColumn, 4.0, 1.80, 0.0);
    if (!(!lowAlcove.isInsideUnobstructedAirGap && std::abs(lowAlcove.localFloorElevationMeters - 4.0) < 1.0e-9 &&
          std::abs(lowAlcove.localCeilingElevationMeters - 5.5) < 1.0e-9 &&
          std::abs(lowAlcove.highestSolidRoofElevationMeters - 25.0) < 1.0e-9)) {
        return false;
    }

    // P1-2: Diagonal SW corner (4, 4) at distance hypot(0.25, 0.25)=0.3536 > radius=0.30 from (5.25, 5.25) excluded.
    std::vector<std::vector<StratifiedColumnSpan>> gridColumns(10U * 10U);
    for (std::uint32_t northIndex = 0U; northIndex < 10U; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 10U; ++eastIndex) {
            auto& column = gridColumns[northIndex * 10U + eastIndex];
            const bool isSouthwestCornerWall = (eastIndex == 4U && northIndex == 4U);
            column.push_back(makeDrySpan(0.0, isSouthwestCornerWall ? 15.0 : 4.0, ferruginousCementedCapSolidRowIndex,
                                         0.1, 0.9, catalog));
            if (!isSouthwestCornerWall) {
                column.push_back(makeDrySpan(11.0, 15.0, ferruginousCementedCapSolidRowIndex, 0.1, 0.9, catalog));
            }
        }
    }
    const StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(10U, 10U, 1.0, 0.0, 0.0, 0.0, std::move(gridColumns), catalog);
    const MultiSpanAirClearanceResult cornerClearance =
        evaluateMultiSpanVerticalSupportAndClearance(volume, 5.25, 5.25, 4.0, 1.80, 0.30);
    return cornerClearance.isInsideUnobstructedAirGap &&
           std::abs(cornerClearance.localFloorElevationMeters - 4.0) < 1.0e-9 && cornerClearance.airIntervalIndex == 0U;
}

bool verifyMeltIntrusionSolidificationIsolationAndPerConstituentChecks() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const SoluteConcentrationArray meltSolutes{0.0, 0.50, 0.10, 0.0};
    const SoluteConcentrationArray zeroSolutes{};
    const auto makeFracturedSpan = [&](double porosity, double damage, double temperature, std::uint32_t carrierRow,
                                       double saturation, const SoluteConcentrationArray& solutes) noexcept {
        return makeStratifiedColumnSpan(0.0, 2.0, fracturedCrystallineSolidRowIndex, porosity, 0.2, damage, temperature,
                                        carrierRow, saturation, solutes, catalog);
    };
    // P1-3: Pressurized hot silicate melt (row 2, 1450 K) intrudes adjacent dry cold fractured rock (300 K, row 0),
    // switches its carrier row to silicateMeltCarrierFluidRowIndex, solidifies, and respects pore capacity.
    StratifiedMatterVolume intrusionVolume = buildStratifiedVolumeFromColumnSpans(
        2U, 1U, 1.0, 0.0, 0.0, 0.0,
        {{makeFracturedSpan(0.30, 0.95, 1'450.0, silicateMeltCarrierFluidRowIndex, 1.0, meltSolutes)},
         {makeFracturedSpan(0.30, 0.95, 300.0, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes)}},
        catalog);
    StratifiedEvolutionParameters intrusionParameters{.stepDeltaSeconds = 60.0,
                                                      .percolationSubstepCount = 6U,
                                                      .enableReactiveMineralTransfer = false,
                                                      .enableStressControlledWeathering = false,
                                                      .enableOverhangCollapse = false,
                                                      .enableLateralSeepageOutflow = false,
                                                      .enableExposedFaceEvaporation = false};
    const StratifiedEvolutionStepReport intrusionReport =
        advanceStratifiedContinuumStep(intrusionVolume, catalog, intrusionParameters);
    const StratifiedColumnSpan& intrudedSpan = getColumnSpans(intrusionVolume, 1U, 0U)[0U];
    const double meltDensity =
        catalog.carrierFluidRows[silicateMeltCarrierFluidRowIndex].fluidDensityKilogramsPerCubicMeter;
    const double maximumFluidMass = intrudedSpan.porosityFraction *
                                    (intrudedSpan.topElevationMeters - intrudedSpan.bottomElevationMeters) *
                                    meltDensity;
    if (!(intrusionReport.stepAccepted && intrusionReport.maximumRelativeMassError < 1.0e-12 &&
          intrudedSpan.poreFluid.carrierFluidPropertyRowIndex == silicateMeltCarrierFluidRowIndex &&
          intrusionReport.solidifiedCarrierFluidMassKilograms > 1.0 &&
          intrudedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter <= maximumFluidMass + 1.0e-9)) {
        std::printf("stratifiedContinuum FAIL: P1-3 melt intrusion row=%u solidified=%.3f err=%.3e\n",
                    intrudedSpan.poreFluid.carrierFluidPropertyRowIndex,
                    intrusionReport.solidifiedCarrierFluidMassKilograms, intrusionReport.maximumRelativeMassError);
        return false;
    }

    // P2-2: enablePercolationAndImbibition = false with enablePoreFluidSolidification = true forbids fluid transport.
    std::vector<std::vector<StratifiedColumnSpan>> isolatedColumns{
        {makeFracturedSpan(0.25, 0.90, 900.0, silicateMeltCarrierFluidRowIndex, 0.95, meltSolutes)},
        {makeFracturedSpan(0.25, 0.90, 900.0, silicateMeltCarrierFluidRowIndex, 0.0, zeroSolutes)},
    };
    StratifiedMatterVolume isolatedVolume =
        buildStratifiedVolumeFromColumnSpans(2U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(isolatedColumns), catalog);
    StratifiedEvolutionParameters isolatedParameters = intrusionParameters;
    isolatedParameters.enablePercolationAndImbibition = false;
    isolatedParameters.enablePoreFluidSolidification = true;
    const StratifiedEvolutionStepReport isolatedReport =
        advanceStratifiedContinuumStep(isolatedVolume, catalog, isolatedParameters);
    if (!(isolatedReport.stepAccepted && isolatedReport.solidifiedCarrierFluidMassKilograms > 1.0 &&
          getColumnSpans(isolatedVolume, 1U, 0U)[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter == 0.0 &&
          isolatedReport.maximumRelativeMassError < 1.0e-12)) {
        return false;
    }

    // P2-3: Zero-net-sum cross-species solute corruption must be rejected by per-constituent conservation verifier.
    StratifiedVolumeMassInventory crossSpeciesCorrupted = intrusionReport.inventoryAfter;
    crossSpeciesCorrupted.totalDissolvedSoluteMassKilograms[0U] += 0.5;
    crossSpeciesCorrupted.totalDissolvedSoluteMassKilograms[1U] -= 0.5;
    double crossRelativeError = 0.0;
    double crossResidual = 0.0;
    if (verifyStratifiedStepMassConservation(intrusionReport.inventoryBefore, crossSpeciesCorrupted,
                                             intrusionReport.stepBoundaryFluxes,
                                             intrusionReport.stepInternalPhaseTransfers,
                                             defaultConservationRelativeTolerance, crossRelativeError, crossResidual)) {
        return false;
    }

    // P3-1: Fixed basal fluid table drainage advects proportional dissolved solute into seepageOutflowSoluteMass.
    const std::array<double, maximumReactiveSoluteSpeciesCount> brineSolutes{10.0, 2.0, 0.0, 0.0};
    StratifiedMatterVolume drainageVolume = buildStratifiedVolumeFromColumnSpans(
        1U, 1U, 1.0, 0.0, 0.0, 0.0,
        {{makeStratifiedColumnSpan(0.0, 1.0, permeableGranularSolidRowIndex, 0.28, 0.5, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 1.0, brineSolutes, catalog),
          makeStratifiedColumnSpan(1.0, 2.0, permeableGranularSolidRowIndex, 0.28, 0.5, 0.0, 293.15,
                                   aqueousCarrierFluidRowIndex, 1.0, brineSolutes, catalog)}},
        catalog);
    drainageVolume.spans[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter += 20.0;
    StratifiedEvolutionParameters drainageParameters = intrusionParameters;
    drainageParameters.enablePoreFluidSolidification = false;
    drainageParameters.enableFixedBasalFluidTable = true;
    drainageParameters.fixedBasalFluidTableElevationMeters = 0.5;
    const StratifiedEvolutionStepReport drainageReport =
        advanceStratifiedContinuumStep(drainageVolume, catalog, drainageParameters);
    return drainageReport.stepAccepted &&
           drainageReport.stepBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms > 1.0 &&
           drainageReport.stepBoundaryFluxes.seepageOutflowSoluteMassKilograms[0U] > 0.05 &&
           drainageReport.maximumRelativeMassError < 1.0e-12;
}

} // namespace

bool checkStratifiedContinuumReviewContracts() {
    return verifyThreeSpanCollapseAndVerticalStackBridgeEquilibrium() &&
           verifyClearanceLowAlcoveAndDiagonalDiskSymmetry() &&
           verifyMeltIntrusionSolidificationIsolationAndPerConstituentChecks() &&
           checkStratifiedContinuumTalusContracts();
}

} // namespace derivean::engine::test
