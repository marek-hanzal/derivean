#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/StratifiedDirtyRegionTracker.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;

[[nodiscard]] bool areBitwiseEqualDoubles(double firstValue, double secondValue) noexcept {
    return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
}

[[nodiscard]] bool areVolumesBitwiseEqual(const StratifiedMatterVolume& firstVolume,
                                          const StratifiedMatterVolume& secondVolume) noexcept {
    if (firstVolume.columnSpanOffsets != secondVolume.columnSpanOffsets ||
        firstVolume.spans.size() != secondVolume.spans.size()) {
        return false;
    }
    for (std::size_t spanIndex = 0U; spanIndex < firstVolume.spans.size(); ++spanIndex) {
        const auto& left = firstVolume.spans[spanIndex];
        const auto& right = secondVolume.spans[spanIndex];
        if (left.materialPropertyRowIndex != right.materialPropertyRowIndex ||
            left.poreFluid.carrierFluidPropertyRowIndex != right.poreFluid.carrierFluidPropertyRowIndex ||
            !areBitwiseEqualDoubles(left.bottomElevationMeters, right.bottomElevationMeters) ||
            !areBitwiseEqualDoubles(left.topElevationMeters, right.topElevationMeters) ||
            !areBitwiseEqualDoubles(left.solidMassKilogramsPerSquareMeter, right.solidMassKilogramsPerSquareMeter) ||
            !areBitwiseEqualDoubles(left.porosityFraction, right.porosityFraction) ||
            !areBitwiseEqualDoubles(left.cementationFraction, right.cementationFraction) ||
            !areBitwiseEqualDoubles(left.brittleDamageFraction, right.brittleDamageFraction) ||
            !areBitwiseEqualDoubles(left.temperatureKelvin, right.temperatureKelvin) ||
            !areBitwiseEqualDoubles(left.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                    right.poreFluid.carrierFluidMassKilogramsPerSquareMeter) ||
            !areBitwiseEqualDoubles(left.poreFluid.saturationFraction, right.poreFluid.saturationFraction)) {
            return false;
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            if (!areBitwiseEqualDoubles(left.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex],
                                        right.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex])) {
                return false;
            }
        }
    }
    return true;
}

bool verifySelectiveDirtyRegionBudgetAndBitwiseDeterminism() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> solutes{0.35, 0.12, 0.04, 0.50};

    constexpr std::uint32_t tileSide = 128U;
    std::vector<std::vector<StratifiedColumnSpan>> tileColumns(tileSide * tileSide);
    for (std::size_t columnIndex = 0U; columnIndex < tileColumns.size(); ++columnIndex) {
        tileColumns[columnIndex] = {
            makeStratifiedColumnSpan(0.0, 4.0, lowPermeabilitySealSolidRowIndex, 0.15, 0.80, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.20, solutes, catalog),
            makeStratifiedColumnSpan(4.0, 6.0, permeableGranularSolidRowIndex, 0.30, 0.0, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.05, solutes, catalog),
        };
    }
    StratifiedMatterVolume largeVolume =
        buildStratifiedVolumeFromColumnSpans(tileSide, tileSide, 1.0, 0.0, 0.0, 0.0, std::move(tileColumns), catalog);
    core::WorkQueue fourThreadQueue(4U);

    StratifiedDaytimeStepParameters budgetParameters{};
    budgetParameters.stepDeltaSeconds = 1.0;
    budgetParameters.enablePorousSurfaceCoupling = false;
    budgetParameters.enableSubsurfaceContinuumStep = false;
    budgetParameters.slopeInstability.enableSlopeInstability = false;
    budgetParameters.aerodynamicDeflation.enableAerodynamicDeflation = true;
    budgetParameters.aerodynamicDeflation.enableLocalizedVortexField = true;
    budgetParameters.aerodynamicDeflation.vortexCenterEastMeters = 64.0;
    budgetParameters.aerodynamicDeflation.vortexCenterNorthMeters = 64.0;
    budgetParameters.aerodynamicDeflation.vortexCoreRadiusMeters = 2.5;
    budgetParameters.aerodynamicDeflation.vortexPeakTangentialSpeedMetersPerSecond = 20.0;
    budgetParameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 64.0,
        .impactCenterNorthMeters = 64.0,
        .transientCavityRadiusMeters = 4.0,
        .transientCavityDepthMeters = 3.0,
        .escapedEjectaFraction = 0.10,
    });
    budgetParameters.workQueue = &fourThreadQueue;

    const auto startClock = std::chrono::steady_clock::now();
    const StratifiedDaytimeStepReport budgetReport =
        advanceStratifiedDaytimeCouplingStep(largeVolume, catalog, nullptr, budgetParameters);
    const auto brickKeys = collectOverlappingVolumetricBrickKeys(budgetReport.dirtyRegionMask, 4U, 0.25);
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count();

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    constexpr double maximumElapsedMilliseconds = 250.0;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    constexpr double maximumElapsedMilliseconds = 250.0;
#else
    constexpr double maximumElapsedMilliseconds = 16.0;
#endif
#else
    constexpr double maximumElapsedMilliseconds = 16.0;
#endif
    if (!(budgetReport.stepAccepted && budgetReport.maximumRelativeMassError < 1.0e-11 &&
          budgetReport.dirtyRegionMask.hasAnyDirtyRegion && budgetReport.dirtyRegionMask.dirtyColumnFraction > 0.0 &&
          budgetReport.dirtyRegionMask.dirtyColumnFraction < 0.08 &&
          !budgetReport.dirtyRegionMask.dirtyVolumetricBricks.empty() &&
          !budgetReport.dirtyRegionMask.dirtyCollisionTiles.empty() && !brickKeys.empty() &&
          elapsedMilliseconds < maximumElapsedMilliseconds)) {
        std::printf("dirtyBudget FAIL: accepted=%d error=%.3e dirtyFraction=%.4f bricks=%zu tiles=%zu keys=%zu "
                    "elapsed=%.3fms\n",
                    budgetReport.stepAccepted ? 1 : 0, budgetReport.maximumRelativeMassError,
                    budgetReport.dirtyRegionMask.dirtyColumnFraction,
                    budgetReport.dirtyRegionMask.dirtyVolumetricBricks.size(),
                    budgetReport.dirtyRegionMask.dirtyCollisionTiles.size(), brickKeys.size(), elapsedMilliseconds);
        return false;
    }

    constexpr std::uint32_t determinismSide = 16U;
    std::vector<std::vector<StratifiedColumnSpan>> determinismColumns(determinismSide * determinismSide);
    for (std::uint32_t northIndex = 0U; northIndex < determinismSide; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < determinismSide; ++eastIndex) {
            auto& column = determinismColumns[northIndex * determinismSide + eastIndex];
            const double sealTop = (eastIndex <= 5U) ? (1.5 + 0.50 * static_cast<double>(6U - eastIndex)) : 1.5;
            column.push_back(makeStratifiedColumnSpan(0.0, sealTop, lowPermeabilitySealSolidRowIndex, 0.16, 0.80, 0.0,
                                                      293.15, aqueousCarrierFluidRowIndex, 0.20, solutes, catalog));
            if (eastIndex <= 5U) {
                column.push_back(makeStratifiedColumnSpan(sealTop, sealTop + 1.8, permeableGranularSolidRowIndex, 0.30,
                                                          0.0, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.92, solutes,
                                                          catalog));
            } else if (eastIndex >= 11U) {
                column.push_back(makeStratifiedColumnSpan(sealTop, sealTop + 2.0, permeableGranularSolidRowIndex, 0.32,
                                                          0.0, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.02, solutes,
                                                          catalog));
            }
        }
    }
    StratifiedMatterVolume singleThreadVolume = buildStratifiedVolumeFromColumnSpans(
        determinismSide, determinismSide, 1.0, 0.0, 0.0, 0.0, determinismColumns, catalog);
    StratifiedMatterVolume fourThreadVolume = singleThreadVolume;
    auto singleFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(singleThreadVolume);
    auto fourFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(fourThreadVolume);
    for (std::uint32_t northIndex = 4U; northIndex <= 12U; ++northIndex) {
        singleFlow.state.cells[northIndex * determinismSide + 7U].mobileDepthMeters = 0.60;
        fourFlow.state.cells[northIndex * determinismSide + 7U].mobileDepthMeters = 0.60;
        singleFlow.solutes[northIndex * determinismSide + 7U] = {0.2, 0.1, 0.0, 0.0};
        fourFlow.solutes[northIndex * determinismSide + 7U] = {0.2, 0.1, 0.0, 0.0};
    }

    StratifiedDaytimeStepParameters fullParameters{};
    fullParameters.stepDeltaSeconds = 4.0;
    fullParameters.enablePorousSurfaceCoupling = true;
    fullParameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 2.0e-4;
    fullParameters.enableSubsurfaceContinuumStep = true;
    fullParameters.continuumEvolution.percolationSubstepCount = 2U;
    fullParameters.slopeInstability.enableSlopeInstability = true;
    fullParameters.coseismicLoading.enableCoseismicLoading = true;
    fullParameters.coseismicLoading.peakGroundAccelerationHorizontalMetersPerSecondSquared = 3.5;
    fullParameters.aerodynamicDeflation.enableAerodynamicDeflation = true;
    fullParameters.aerodynamicDeflation.meanWindVelocityEastMetersPerSecond = 22.0;
    fullParameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 13.0,
        .impactCenterNorthMeters = 8.0,
        .transientCavityRadiusMeters = 2.5,
        .transientCavityDepthMeters = 2.0,
        .escapedEjectaFraction = 0.20,
    });
    fullParameters.advanceCoupledSurfaceFlow = true;
    fullParameters.surfaceFlowSubstepCount = 4U;

    core::WorkQueue singleThreadQueue(1U);
    fullParameters.workQueue = &singleThreadQueue;
    const auto singleReport =
        advanceStratifiedDaytimeCouplingStep(singleThreadVolume, catalog, &singleFlow.target, fullParameters);
    fullParameters.workQueue = &fourThreadQueue;
    const auto fourReport =
        advanceStratifiedDaytimeCouplingStep(fourThreadVolume, catalog, &fourFlow.target, fullParameters);

    bool flowBitwiseEqual = singleFlow.state.cells.size() == fourFlow.state.cells.size();
    for (std::size_t cellIndex = 0U; flowBitwiseEqual && cellIndex < singleFlow.state.cells.size(); ++cellIndex) {
        flowBitwiseEqual = areBitwiseEqualDoubles(singleFlow.state.cells[cellIndex].bedElevationMeters,
                                                  fourFlow.state.cells[cellIndex].bedElevationMeters) &&
                           areBitwiseEqualDoubles(singleFlow.state.cells[cellIndex].mobileDepthMeters,
                                                  fourFlow.state.cells[cellIndex].mobileDepthMeters) &&
                           areBitwiseEqualDoubles(singleFlow.solutes[cellIndex][0U], fourFlow.solutes[cellIndex][0U]);
    }

    StratifiedMatterVolume rollbackVolume = singleThreadVolume;
    StratifiedDaytimeStepParameters invalidParameters = fullParameters;
    invalidParameters.stepDeltaSeconds = -1.0;
    const auto rejectedReport =
        advanceStratifiedDaytimeCouplingStep(rollbackVolume, catalog, nullptr, invalidParameters);

    if (!(singleReport.stepAccepted && fourReport.stepAccepted && singleReport.maximumRelativeMassError < 1.0e-11 &&
          fourReport.maximumRelativeMassError < 1.0e-11 &&
          areVolumesBitwiseEqual(singleThreadVolume, fourThreadVolume) && flowBitwiseEqual &&
          singleReport.dirtyRegionMask.dirtyVolumetricBricks == fourReport.dirtyRegionMask.dirtyVolumetricBricks &&
          singleReport.dirtyRegionMask.dirtyCollisionTiles == fourReport.dirtyRegionMask.dirtyCollisionTiles &&
          !rejectedReport.stepAccepted && areVolumesBitwiseEqual(rollbackVolume, singleThreadVolume))) {
        std::printf("determinism FAIL: one=%d four=%d volEq=%d flowEq=%d\n", singleReport.stepAccepted ? 1 : 0,
                    fourReport.stepAccepted ? 1 : 0,
                    areVolumesBitwiseEqual(singleThreadVolume, fourThreadVolume) ? 1 : 0, flowBitwiseEqual ? 1 : 0);
        return false;
    }
    std::printf("  stratifiedDaytimeCoupling metrics | 128x128_step=%.3fms dirtyFraction=%.4f bricks=%zu tiles=%zu "
                "relMassErr=%.3e\n",
                elapsedMilliseconds, budgetReport.dirtyRegionMask.dirtyColumnFraction,
                budgetReport.dirtyRegionMask.dirtyVolumetricBricks.size(),
                budgetReport.dirtyRegionMask.dirtyCollisionTiles.size(),
                std::max(budgetReport.maximumRelativeMassError, fourReport.maximumRelativeMassError));
    return true;
}

} // namespace

bool checkDirtyRegionBudgetAndDeterminismTests() {
    return verifySelectiveDirtyRegionBudgetAndBitwiseDeterminism();
}

bool checkStratifiedDaytimeCoupling() {
    const bool porousFlow = checkPorousSurfaceFlowCouplingTests();
    const bool iversonLandslide = checkIversonLandslideAndValleyDammingTests();
    const bool coseismicAeolian = checkCoseismicAndAeolianCausalityTests();
    const bool impactorLeaching = checkImpactorExcavationTests();
    const bool budgetDeterminism = checkDirtyRegionBudgetAndDeterminismTests();
    const bool reviewContracts =
        checkMultiFluidAndBoundaryContractTests() && checkMultiSpanArchAndDirectionalSeismicTests() &&
        checkLiveDaytimeOverlapAndIdempotenceTests() && checkLiveDaytimeBrickAndCollisionTests();
    std::printf(
        "  stratifiedDaytimeCoupling | porous=%s iverson=%s coseismicAeolian=%s impactor=%s budget=%s contracts=%s\n",
        porousFlow ? "PASS" : "FAIL", iversonLandslide ? "PASS" : "FAIL", coseismicAeolian ? "PASS" : "FAIL",
        impactorLeaching ? "PASS" : "FAIL", budgetDeterminism ? "PASS" : "FAIL", reviewContracts ? "PASS" : "FAIL");
    return porousFlow && iversonLandslide && coseismicAeolian && impactorLeaching && budgetDeterminism &&
           reviewContracts;
}

} // namespace derivean::engine::test
