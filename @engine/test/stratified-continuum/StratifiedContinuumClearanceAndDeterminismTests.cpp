#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateMultiSpanAirClearance.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;

bool areVolumesBitwiseIdentical(const StratifiedMatterVolume& left, const StratifiedMatterVolume& right) noexcept {
    if (left.columnCountEast != right.columnCountEast || left.columnCountNorth != right.columnCountNorth ||
        left.columnSpanOffsets != right.columnSpanOffsets || left.spans.size() != right.spans.size()) {
        return false;
    }
    const auto equalBits = [](double firstValue, double secondValue) noexcept {
        return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
    };
    for (std::size_t spanIndex = 0U; spanIndex < left.spans.size(); ++spanIndex) {
        const StratifiedColumnSpan& leftSpan = left.spans[spanIndex];
        const StratifiedColumnSpan& rightSpan = right.spans[spanIndex];
        if (leftSpan.materialPropertyRowIndex != rightSpan.materialPropertyRowIndex ||
            leftSpan.poreFluid.carrierFluidPropertyRowIndex != rightSpan.poreFluid.carrierFluidPropertyRowIndex ||
            !equalBits(leftSpan.bottomElevationMeters, rightSpan.bottomElevationMeters) ||
            !equalBits(leftSpan.topElevationMeters, rightSpan.topElevationMeters) ||
            !equalBits(leftSpan.solidMassKilogramsPerSquareMeter, rightSpan.solidMassKilogramsPerSquareMeter) ||
            !equalBits(leftSpan.porosityFraction, rightSpan.porosityFraction) ||
            !equalBits(leftSpan.cementationFraction, rightSpan.cementationFraction) ||
            !equalBits(leftSpan.brittleDamageFraction, rightSpan.brittleDamageFraction) ||
            !equalBits(leftSpan.compressiveStressMegapascals, rightSpan.compressiveStressMegapascals) ||
            !equalBits(leftSpan.tensileStressMegapascals, rightSpan.tensileStressMegapascals) ||
            !equalBits(leftSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                       rightSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) ||
            !equalBits(leftSpan.poreFluid.saturationFraction, rightSpan.poreFluid.saturationFraction) ||
            !equalBits(leftSpan.poreFluid.wetDarkeningReflectanceFactor,
                       rightSpan.poreFluid.wetDarkeningReflectanceFactor)) {
            return false;
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            if (!equalBits(leftSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex],
                           rightSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex])) {
                return false;
            }
        }
    }
    return equalBits(left.cumulativeBoundaryFluxes.rechargeInflowCarrierFluidMassKilograms,
                     right.cumulativeBoundaryFluxes.rechargeInflowCarrierFluidMassKilograms) &&
           equalBits(left.cumulativeBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms,
                     right.cumulativeBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms) &&
           equalBits(left.cumulativeBoundaryFluxes.evaporatedCarrierFluidMassKilograms,
                     right.cumulativeBoundaryFluxes.evaporatedCarrierFluidMassKilograms) &&
           equalBits(left.cumulativeBoundaryFluxes.weatheredExportSolidMassKilograms,
                     right.cumulativeBoundaryFluxes.weatheredExportSolidMassKilograms);
}

bool verifyWalkAndFlyUnderArchNavigation() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    constexpr std::uint32_t eastCount = 10U;
    constexpr std::uint32_t northCount = 5U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount * northCount);
    for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < eastCount; ++eastIndex) {
            auto& column = columns[northIndex * eastCount + eastIndex];
            column.push_back(makeStratifiedColumnSpan(0.0, 4.0, permeableGranularSolidRowIndex, 0.20, 0.8, 0.0, 293.15,
                                                      aqueousCarrierFluidRowIndex, 0.10, zeroSolutes, catalog));
            if (eastIndex >= 3U && eastIndex <= 6U) {
                const double spanBottom = (northIndex == 0U || northIndex == northCount - 1U) ? 4.0 : 11.0;
                column.push_back(makeStratifiedColumnSpan(spanBottom, 15.0, ferruginousCementedCapSolidRowIndex, 0.12,
                                                          0.9, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.05,
                                                          zeroSolutes, catalog));
            }
        }
    }

    const StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    for (std::uint32_t probeStep = 0U; probeStep <= 32U; ++probeStep) {
        const double eastMeters = 1.0 + 0.25 * static_cast<double>(probeStep);
        const double northMeters = 2.5;
        const bool underArch = (eastMeters >= 3.35 && eastMeters <= 6.65);

        const MultiSpanAirClearanceResult walkClearance =
            evaluateMultiSpanVerticalSupportAndClearance(volume, eastMeters, northMeters, 4.0, 1.80, 0.30);
        const double resolvedWalkElevation =
            resolveMultiSpanWalkAndFlyElevationMeters(walkClearance, 4.0, 1.80, false, 0.0, 0.10);
        if (!(walkClearance.isInsideUnobstructedAirGap &&
              std::abs(walkClearance.localFloorElevationMeters - 4.0) < 1.0e-9 &&
              std::abs(resolvedWalkElevation - 4.0) < 1.0e-9 &&
              (!underArch || (walkClearance.isUnderOverhangOrArch &&
                              std::abs(walkClearance.localCeilingElevationMeters - 11.0) < 1.0e-9 &&
                              std::abs(walkClearance.highestSolidRoofElevationMeters - 15.0) < 1.0e-9)))) {
            return false;
        }

        const MultiSpanAirClearanceResult flyClearance =
            evaluateMultiSpanVerticalSupportAndClearance(volume, eastMeters, northMeters, 7.5, 0.80, 0.30);
        const double resolvedFlyElevation =
            resolveMultiSpanWalkAndFlyElevationMeters(flyClearance, 7.5, 0.80, true, 0.35, 0.25);
        if (!(flyClearance.isInsideUnobstructedAirGap && std::abs(resolvedFlyElevation - 7.5) < 1.0e-9)) {
            return false;
        }

        if (underArch) {
            const double clampedAscent =
                resolveMultiSpanWalkAndFlyElevationMeters(flyClearance, 12.5, 0.80, true, 0.35, 0.25);
            if (!(clampedAscent <= 11.0 - 0.80 - 0.25 + 1.0e-9 && clampedAscent > 9.5)) {
                return false;
            }
        }
    }
    // Sweep northMeters across [1.15 .. 3.85] overlapping both abutment walls (north=0, north=4) within radius=0.30.
    for (const double northProbeMeters : {1.15, 1.50, 2.50, 3.50, 3.85}) {
        const bool touchesAbutmentWall = (northProbeMeters < 1.30 || northProbeMeters > 3.70);
        const MultiSpanAirClearanceResult walkNearWall =
            evaluateMultiSpanVerticalSupportAndClearance(volume, 5.0, northProbeMeters, 4.0, 1.80, 0.30);
        const double walkElevation =
            resolveMultiSpanWalkAndFlyElevationMeters(walkNearWall, 4.0, 1.80, false, 0.0, 0.10);
        const MultiSpanAirClearanceResult flyNearWall =
            evaluateMultiSpanVerticalSupportAndClearance(volume, 5.0, northProbeMeters, 7.5, 0.80, 0.30);
        const double flyElevation = resolveMultiSpanWalkAndFlyElevationMeters(flyNearWall, 7.5, 0.80, true, 0.35, 0.25);
        if (!(walkElevation >= 4.0 - 1.0e-9 && walkElevation <= 11.0 - 1.80 + 1.0e-9 && flyElevation >= 4.0 - 1.0e-9 &&
              flyElevation <= 11.0 - 0.80 + 1.0e-9 &&
              (!touchesAbutmentWall ||
               (!walkNearWall.isInsideUnobstructedAirGap && !flyNearWall.isInsideUnobstructedAirGap)))) {
            return false;
        }
    }
    return true;
}

bool verifyBitwiseParallelDeterminismAndTileBudget() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    catalog.solidMaterialRows[permeableGranularSolidRowIndex].baselineRecessionRateMetersPerSecond = 2.0e-4;
    const std::array<double, maximumReactiveSoluteSpeciesCount> solutes{0.20, 0.60, 15.0, 5.0};

    auto buildTestGrid = [&](std::uint32_t sideCount, core::WorkQueue* queue) {
        std::vector<std::vector<StratifiedColumnSpan>> columns(sideCount * sideCount);
        for (std::uint32_t northIndex = 0U; northIndex < sideCount; ++northIndex) {
            for (std::uint32_t eastIndex = 0U; eastIndex < sideCount; ++eastIndex) {
                auto& column = columns[northIndex * sideCount + eastIndex];
                const bool isCorridor =
                    (eastIndex % 6U == 3U || eastIndex % 6U == 4U) && northIndex > 1U && northIndex + 2U < sideCount;
                column.push_back(makeStratifiedColumnSpan(0.0, 2.0, lowPermeabilitySealSolidRowIndex, 0.16, 0.6, 0.0,
                                                          293.15, aqueousCarrierFluidRowIndex, 0.85, solutes, catalog));
                if (!isCorridor) {
                    column.push_back(makeStratifiedColumnSpan(2.0, 5.0, permeableGranularSolidRowIndex, 0.26, 0.45,
                                                              0.15, 293.15, aqueousCarrierFluidRowIndex, 0.70, solutes,
                                                              catalog));
                }
                column.push_back(makeStratifiedColumnSpan(5.0, 7.0, ferruginousCementedCapSolidRowIndex, 0.15, 0.85,
                                                          0.05, 293.15, aqueousCarrierFluidRowIndex, 0.35, solutes,
                                                          catalog));
            }
        }
        return buildStratifiedVolumeFromColumnSpans(sideCount, sideCount, 1.0, 0.0, 0.0, 0.0, std::move(columns),
                                                    catalog, queue);
    };

    core::WorkQueue singleThreadQueue{1U};
    core::WorkQueue fourThreadQueue{4U};
    StratifiedMatterVolume volumeSingle = buildTestGrid(24U, &singleThreadQueue);
    StratifiedMatterVolume volumeParallel = buildTestGrid(24U, &fourThreadQueue);
    if (!areVolumesBitwiseIdentical(volumeSingle, volumeParallel)) {
        return false;
    }

    StratifiedEvolutionParameters parametersSingle{};
    parametersSingle.stepDeltaSeconds = 300.0;
    parametersSingle.percolationSubstepCount = 3U;
    parametersSingle.topSurfaceRechargeFluxMetersPerSecond = 1.0e-6;
    parametersSingle.workQueue = &singleThreadQueue;

    StratifiedEvolutionParameters parametersParallel = parametersSingle;
    parametersParallel.workQueue = &fourThreadQueue;

    for (std::uint32_t stepIndex = 0U; stepIndex < 3U; ++stepIndex) {
        const StratifiedEvolutionStepReport reportSingle =
            advanceStratifiedContinuumStep(volumeSingle, catalog, parametersSingle);
        const StratifiedEvolutionStepReport reportParallel =
            advanceStratifiedContinuumStep(volumeParallel, catalog, parametersParallel);
        if (!(reportSingle.stepAccepted && reportParallel.stepAccepted &&
              reportSingle.maximumRelativeMassError < 1.0e-11 &&
              areVolumesBitwiseIdentical(volumeSingle, volumeParallel))) {
            return false;
        }
    }

    const auto startTime = std::chrono::steady_clock::now();
    StratifiedMatterVolume fullTile = buildTestGrid(defaultTileColumnCountEast, &fourThreadQueue);
    const StratifiedEvolutionStepReport fullTileReport =
        advanceStratifiedContinuumStep(fullTile, catalog, parametersParallel);
    const auto endTime = std::chrono::steady_clock::now();
    const double elapsedMilliseconds = std::chrono::duration<double, std::milli>(endTime - startTime).count();
    std::printf("stratifiedContinuum 128x128 tile (spans=%llu, gaps=%llu): %.2f ms, relativeMassError=%.3e\n",
                static_cast<unsigned long long>(fullTileReport.inventoryAfter.totalSpanCount),
                static_cast<unsigned long long>(fullTileReport.inventoryAfter.totalAirGapCount), elapsedMilliseconds,
                fullTileReport.maximumRelativeMassError);
    return fullTileReport.stepAccepted && fullTileReport.maximumRelativeMassError < 1.0e-11;
}

} // namespace

bool checkStratifiedContinuumClearanceAndDeterminism() {
    return verifyWalkAndFlyUnderArchNavigation() && verifyBitwiseParallelDeterminismAndTileBudget();
}

bool checkStratifiedContinuum() {
    const bool percolationPassed = checkStratifiedContinuumPercolation();
    const bool reactionsPassed = checkStratifiedContinuumReactions();
    const bool stressAndCollapsePassed = checkStratifiedContinuumStressAndCollapse();
    const bool clearanceAndDeterminismPassed = checkStratifiedContinuumClearanceAndDeterminism();
    const bool reviewContractsPassed = checkStratifiedContinuumReviewContracts();
    const bool volumetricBridgePassed = checkStratifiedContinuumVolumetricBridge();
    const bool archNavigationPassed = checkStratifiedContinuumArchNavigation();
    const bool productionCachePassed = checkStratifiedContinuumProductionCache();
    const bool continuityClearancePassed = checkStratifiedContinuumContinuityAndClearance();
    const bool tileSeamReconcilePassed = checkStratifiedContinuumTileSeamAndReconcile();
    if (!(percolationPassed && reactionsPassed && stressAndCollapsePassed && clearanceAndDeterminismPassed &&
          reviewContractsPassed && volumetricBridgePassed && archNavigationPassed && productionCachePassed &&
          continuityClearancePassed && tileSeamReconcilePassed)) {
        std::printf("stratifiedContinuum sub-suites | percolation=%s reactions=%s stressCollapse=%s "
                    "clearanceDet=%s reviewContracts=%s volumetricBridge=%s archNavigation=%s productionCache=%s "
                    "continuityClearance=%s tileSeamReconcile=%s\n",
                    percolationPassed ? "PASS" : "FAIL", reactionsPassed ? "PASS" : "FAIL",
                    stressAndCollapsePassed ? "PASS" : "FAIL", clearanceAndDeterminismPassed ? "PASS" : "FAIL",
                    reviewContractsPassed ? "PASS" : "FAIL", volumetricBridgePassed ? "PASS" : "FAIL",
                    archNavigationPassed ? "PASS" : "FAIL", productionCachePassed ? "PASS" : "FAIL",
                    continuityClearancePassed ? "PASS" : "FAIL", tileSeamReconcilePassed ? "PASS" : "FAIL");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
