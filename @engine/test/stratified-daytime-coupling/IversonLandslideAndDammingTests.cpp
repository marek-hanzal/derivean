#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;

StratifiedMatterVolume buildHillslopeAndValleyVolume(const StratifiedContinuumMaterialCatalog& catalog,
                                                     double initialSlopeSaturation) {
    constexpr std::uint32_t eastCount = 10U;
    constexpr std::uint32_t northCount = 9U;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount * northCount);

    for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
        const double longitudinalChannelGrade = 0.06 * static_cast<double>(northIndex);
        for (std::uint32_t eastIndex = 0U; eastIndex < eastCount; ++eastIndex) {
            auto& column = columns[northIndex * eastCount + eastIndex];
            if (eastIndex <= 4U) {
                const double sealTop = 1.0 + longitudinalChannelGrade + 0.50 * static_cast<double>(5U - eastIndex);
                column.push_back(makeStratifiedColumnSpan(0.0, sealTop, lowPermeabilitySealSolidRowIndex, 0.14, 0.85,
                                                          0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10, zeroSolutes,
                                                          catalog));
                const bool inCentralSlideZone = (northIndex >= 3U && northIndex <= 5U);
                const double layerCementation = inCentralSlideZone ? 0.0 : 0.70;
                column.push_back(makeStratifiedColumnSpan(sealTop, sealTop + 2.0, permeableGranularSolidRowIndex, 0.32,
                                                          layerCementation, 0.0, 293.15, aqueousCarrierFluidRowIndex,
                                                          initialSlopeSaturation, zeroSolutes, catalog));
            } else if (eastIndex <= 6U) {
                const double channelBed = 1.0 + longitudinalChannelGrade;
                column.push_back(makeStratifiedColumnSpan(0.0, channelBed, lowPermeabilitySealSolidRowIndex, 0.10, 0.90,
                                                          0.0, 293.15, aqueousCarrierFluidRowIndex, 0.90, zeroSolutes,
                                                          catalog));
            } else {
                const double bankTop = 1.5 + longitudinalChannelGrade + 0.65 * static_cast<double>(eastIndex - 6U);
                column.push_back(makeStratifiedColumnSpan(0.0, bankTop, ferruginousCementedCapSolidRowIndex, 0.12, 0.90,
                                                          0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10, zeroSolutes,
                                                          catalog));
            }
        }
    }
    return buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
}

bool verifyRainTriggeredLandslideAndStreamDammingCausality() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();

    StratifiedMatterVolume dryVolume = buildHillslopeAndValleyVolume(catalog, 0.05);
    auto dryFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(dryVolume);
    for (std::uint32_t northIndex = 6U; northIndex <= 8U; ++northIndex) {
        dryFlow.state.cells[northIndex * 10U + 5U].mobileDepthMeters = 0.85;
        dryFlow.state.cells[northIndex * 10U + 6U].mobileDepthMeters = 0.85;
    }

    StratifiedDaytimeStepParameters dryParameters{};
    dryParameters.stepDeltaSeconds = 20.0;
    dryParameters.enablePorousSurfaceCoupling = true;
    dryParameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 0.0;
    dryParameters.porousSurfaceCoupling.enableSurfaceFlowInfiltration = false;
    dryParameters.porousSurfaceCoupling.enableLateralBankImbibition = false;
    dryParameters.porousSurfaceCoupling.enablePerchedSpringSeepage = false;
    dryParameters.enableSubsurfaceContinuumStep = true;
    dryParameters.continuumEvolution.percolationSubstepCount = 4U;
    dryParameters.continuumEvolution.enableReactiveMineralTransfer = false;
    dryParameters.continuumEvolution.enableStressControlledWeathering = false;
    dryParameters.continuumEvolution.enableOverhangCollapse = false;
    dryParameters.slopeInstability.enableSlopeInstability = true;
    dryParameters.advanceCoupledSurfaceFlow = false;

    const StratifiedDaytimeStepReport dryReport =
        advanceStratifiedDaytimeCouplingStep(dryVolume, catalog, &dryFlow.target, dryParameters);
    if (!(dryReport.stepAccepted && dryReport.landslideDetachedColumnCount == 0U &&
          dryReport.minimumSlopeFactorOfSafety > 1.10 && dryReport.maximumRelativeMassError < 1.0e-11)) {
        std::printf("iversonSlope FAIL: dry control slid (detached=%llu minimumFactor=%.4f error=%.3e)\n",
                    static_cast<unsigned long long>(dryReport.landslideDetachedColumnCount),
                    dryReport.minimumSlopeFactorOfSafety, dryReport.maximumRelativeMassError);
        return false;
    }

    StratifiedMatterVolume rainVolume = buildHillslopeAndValleyVolume(catalog, 0.05);
    auto rainFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(rainVolume);
    for (std::uint32_t northIndex = 6U; northIndex <= 8U; ++northIndex) {
        rainFlow.state.cells[northIndex * 10U + 5U].mobileDepthMeters = 0.85;
        rainFlow.state.cells[northIndex * 10U + 6U].mobileDepthMeters = 0.85;
    }
    const double initialDamZoneBedMeters = rainFlow.state.cells[4U * 10U + 5U].bedElevationMeters;

    StratifiedDaytimeStepParameters rainParameters = dryParameters;
    rainParameters.stepDeltaSeconds = 40.0;
    rainParameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 4.0e-3;
    rainParameters.porousSurfaceCoupling.enableRainfallInfiltration = true;

    std::uint64_t totalDetachedColumns = 0U;
    double totalMovedSolidKilograms = 0.0;
    double worstMassError = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < 12U; ++stepIndex) {
        const StratifiedDaytimeStepReport stepReport =
            advanceStratifiedDaytimeCouplingStep(rainVolume, catalog, &rainFlow.target, rainParameters);
        if (!stepReport.stepAccepted) {
            std::printf("iversonSlope FAIL: rain step %u rejected (error=%.3e)\n", stepIndex,
                        stepReport.maximumRelativeMassError);
            return false;
        }
        worstMassError =
            std::max({worstMassError, stepReport.maximumRelativeMassError, stepReport.maximumSubstepRelativeMassError});
        totalDetachedColumns += stepReport.landslideDetachedColumnCount;
        totalMovedSolidKilograms += stepReport.landslideMovedSolidMassKilograms;
        if (totalDetachedColumns > 0U) {
            break;
        }
    }

    const double dammedBedElevationMeters = rainFlow.state.cells[4U * 10U + 5U].bedElevationMeters;
    const auto exposedSlipSlab = getColumnSpans(rainVolume, 3U, 4U);
    const std::size_t exposedSlipSlabSpanCount = exposedSlipSlab.size();
    const std::uint32_t exposedSlipSlabMaterialRowIndex =
        exposedSlipSlab.empty() ? 0U : exposedSlipSlab[0U].materialPropertyRowIndex;

    for (std::size_t cellIndex = 0U; cellIndex < dryFlow.state.cells.size(); ++cellIndex) {
        dryFlow.state.cells[cellIndex].mobileDepthMeters = 0.0;
        rainFlow.state.cells[cellIndex].mobileDepthMeters = 0.0;
    }
    for (std::uint32_t northIndex = 6U; northIndex <= 8U; ++northIndex) {
        for (std::uint32_t eastIndex = 5U; eastIndex <= 6U; ++eastIndex) {
            dryFlow.state.cells[northIndex * 10U + eastIndex].mobileDepthMeters = 0.90;
            rainFlow.state.cells[northIndex * 10U + eastIndex].mobileDepthMeters = 0.90;
        }
    }

    StratifiedDaytimeStepParameters hydrodynamicParameters{};
    hydrodynamicParameters.stepDeltaSeconds = 4.0;
    hydrodynamicParameters.enablePorousSurfaceCoupling = false;
    hydrodynamicParameters.enableSubsurfaceContinuumStep = false;
    hydrodynamicParameters.slopeInstability.enableSlopeInstability = false;
    hydrodynamicParameters.advanceCoupledSurfaceFlow = true;
    hydrodynamicParameters.surfaceFlowSubstepCount = 8U;

    for (std::uint32_t stepIndex = 0U; stepIndex < 4U; ++stepIndex) {
        const auto dryHydrodynamicReport =
            advanceStratifiedDaytimeCouplingStep(dryVolume, catalog, &dryFlow.target, hydrodynamicParameters);
        const auto rainHydrodynamicReport =
            advanceStratifiedDaytimeCouplingStep(rainVolume, catalog, &rainFlow.target, hydrodynamicParameters);
        if (!dryHydrodynamicReport.stepAccepted || !rainHydrodynamicReport.stepAccepted) {
            return false;
        }
        worstMassError = std::max({worstMassError, dryHydrodynamicReport.maximumRelativeMassError,
                                   rainHydrodynamicReport.maximumRelativeMassError});
    }

    auto sumChannelWaterDepth = [](const simulation::surfaceFlow::SurfaceFlowState& state, std::uint32_t northStart,
                                   std::uint32_t northEnd) noexcept {
        double depthSum = 0.0;
        for (std::uint32_t northIndex = northStart; northIndex <= northEnd; ++northIndex) {
            depthSum += state.cells[northIndex * 10U + 5U].mobileDepthMeters +
                        state.cells[northIndex * 10U + 6U].mobileDepthMeters;
        }
        return depthSum;
    };
    const double undammedUpstreamDepth = sumChannelWaterDepth(dryFlow.state, 5U, 8U);
    const double dammedUpstreamDepth = sumChannelWaterDepth(rainFlow.state, 5U, 8U);
    const double undammedDownstreamDepth = sumChannelWaterDepth(dryFlow.state, 0U, 2U);
    const double dammedDownstreamDepth = sumChannelWaterDepth(rainFlow.state, 0U, 2U);

    if (!(totalDetachedColumns >= 9U && totalMovedSolidKilograms > 1.0e4 && exposedSlipSlabSpanCount == 1U &&
          exposedSlipSlabMaterialRowIndex == lowPermeabilitySealSolidRowIndex &&
          dammedBedElevationMeters > initialDamZoneBedMeters + 1.5 &&
          dammedUpstreamDepth > undammedUpstreamDepth + 0.5 && dammedDownstreamDepth < undammedDownstreamDepth * 0.35 &&
          worstMassError < 1.0e-11)) {
        std::printf("iversonSlope FAIL: detached=%llu moved=%.1f slabSpans=%zu damBed=%.2f->%.2f upstream=%.3f vs %.3f "
                    "downstream=%.3f vs %.3f error=%.3e\n",
                    static_cast<unsigned long long>(totalDetachedColumns), totalMovedSolidKilograms,
                    exposedSlipSlabSpanCount, initialDamZoneBedMeters, dammedBedElevationMeters, dammedUpstreamDepth,
                    undammedUpstreamDepth, dammedDownstreamDepth, undammedDownstreamDepth, worstMassError);
        return false;
    }
    return true;
}

} // namespace

bool checkIversonLandslideAndValleyDammingTests() {
    return verifyRainTriggeredLandslideAndStreamDammingCausality();
}

} // namespace derivean::engine::test
