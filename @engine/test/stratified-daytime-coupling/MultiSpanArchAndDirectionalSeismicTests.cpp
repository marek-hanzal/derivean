#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/CoseismicSpanLoading.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;

StratifiedMatterVolume buildArchOverStreamAndHillslopeVolume(const StratifiedContinuumMaterialCatalog& catalog,
                                                             double hillslopeSaturationFraction) {
    constexpr std::uint32_t eastCount = 10U;
    constexpr std::uint32_t northCount = 7U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount * northCount);
    for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < eastCount; ++eastIndex) {
            auto& column = columns[northIndex * eastCount + eastIndex];
            if (eastIndex <= 4U) {
                const double sealTop = 2.0 + 0.50 * static_cast<double>(5U - eastIndex);
                const bool inSlideZone = (northIndex >= 2U && northIndex <= 4U);
                column.push_back(makeStratifiedColumnSpan(0.0, sealTop, fineArgillaceousEndMemberSolidRowIndex, 0.14,
                                                          0.85, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.20, {},
                                                          catalog));
                column.push_back(makeStratifiedColumnSpan(
                    sealTop, sealTop + 1.8, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, inSlideZone ? 0.0 : 0.85,
                    0.0, 293.15, aqueousCarrierFluidRowIndex, hillslopeSaturationFraction, {}, catalog));
            } else if (eastIndex <= 6U) {
                // Valley stream channel floor [0..2.0 m] bridged by a [10.0..12.0 m] rock overhang/arch anchored into
                // the [0..12.0 m] east cliff wall at east = 7..9 across north = 2..4.
                const double channelFloor = 2.0 + 0.03 * static_cast<double>(northIndex);
                column.push_back(makeStratifiedColumnSpan(0.0, channelFloor, fineArgillaceousEndMemberSolidRowIndex,
                                                          0.14, 0.85, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.25,
                                                          {}, catalog));
                if (northIndex >= 2U && northIndex <= 4U) {
                    column.push_back(makeStratifiedColumnSpan(10.0, 12.0, ironOxideEndMemberSolidRowIndex, 0.16, 0.08,
                                                              0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10, {},
                                                              catalog));
                }
            } else {
                // Grounded east cliff wall supporting the [10..12 m] bridge and arresting sub-arch landslide runout.
                column.push_back(makeStratifiedColumnSpan(0.0, 12.0, ironOxideEndMemberSolidRowIndex, 0.14, 0.90, 0.0,
                                                          293.15, aqueousCarrierFluidRowIndex, 0.15, {}, catalog));
            }
        }
    }
    return buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
}

daytimeCouplingFixture::CoupledFlowFixture buildSubArchStreamFixture(const StratifiedMatterVolume& volume) {
    auto fixture = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);
    constexpr std::uint32_t eastCount = 10U;
    constexpr std::uint32_t northCount = 7U;
    for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
        for (std::uint32_t eastIndex = 5U; eastIndex <= 6U; ++eastIndex) {
            const std::size_t cellIndex = static_cast<std::size_t>(northIndex) * eastCount + eastIndex;
            fixture.state.cells[cellIndex].bedElevationMeters = 2.0 + 0.03 * static_cast<double>(northIndex);
            fixture.state.cells[cellIndex].mobileDepthMeters = (northIndex >= 5U) ? 0.80 : 0.0;
        }
    }
    return fixture;
}

bool verifyNaturalArchSubArchLandslideAndCollapseBedSynchronization() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    constexpr std::uint32_t eastCount = 10U;
    const std::size_t archChannelCell = 3U * eastCount + 5U;

    // (a) Intact arch over stream preserves sub-arch SWE bed elevation == floor (2.09 m, NOT 12.0 m arch roof).
    StratifiedMatterVolume intactVolume = buildArchOverStreamAndHillslopeVolume(catalog, 0.05);
    auto intactFlow = buildSubArchStreamFixture(intactVolume);
    const double initialArchBedMeters = intactFlow.state.cells[archChannelCell].bedElevationMeters;
    synchronizeSurfaceFlowBedElevations(intactVolume, &intactFlow.target);
    const double synchronizedIntactArchBedMeters = intactFlow.state.cells[archChannelCell].bedElevationMeters;

    // (b) Wet hillside landslide routes UNDER the intact [10..12 m] arch onto the ~2.09 m channel floor and dams flow.
    StratifiedMatterVolume landslideVolume = buildArchOverStreamAndHillslopeVolume(catalog, 0.94);
    auto landslideFlow = buildSubArchStreamFixture(landslideVolume);
    StratifiedDaytimeStepParameters slideParameters{};
    slideParameters.stepDeltaSeconds = 1.0;
    slideParameters.enablePorousSurfaceCoupling = false;
    slideParameters.enableSubsurfaceContinuumStep = false;
    slideParameters.slopeInstability.enableSlopeInstability = true;
    const auto slideReport =
        advanceStratifiedDaytimeCouplingStep(landslideVolume, catalog, &landslideFlow.target, slideParameters);

    const auto archColumnAfterSlide = getColumnSpans(landslideVolume, 5U, 3U);
    const std::size_t slideArchSpanCount = archColumnAfterSlide.size();
    const double slideArchRoofTopMeters =
        slideArchSpanCount > 0U ? archColumnAfterSlide.back().topElevationMeters : 0.0;
    const double slideArchRoofBottomMeters =
        slideArchSpanCount > 0U ? archColumnAfterSlide.back().bottomElevationMeters : 0.0;
    const double slideSubArchBedMeters = landslideFlow.state.cells[archChannelCell].bedElevationMeters;

    StratifiedDaytimeStepParameters hydrodynamicParameters{};
    hydrodynamicParameters.stepDeltaSeconds = 4.0;
    hydrodynamicParameters.enablePorousSurfaceCoupling = false;
    hydrodynamicParameters.enableSubsurfaceContinuumStep = false;
    hydrodynamicParameters.slopeInstability.enableSlopeInstability = false;
    hydrodynamicParameters.advanceCoupledSurfaceFlow = true;
    hydrodynamicParameters.surfaceFlowSubstepCount = 8U;
    for (std::uint32_t stepIndex = 0U; stepIndex < 3U; ++stepIndex) {
        const auto controlHydrodynamicReport =
            advanceStratifiedDaytimeCouplingStep(intactVolume, catalog, &intactFlow.target, hydrodynamicParameters);
        const auto dammedHydrodynamicReport = advanceStratifiedDaytimeCouplingStep(
            landslideVolume, catalog, &landslideFlow.target, hydrodynamicParameters);
        if (!controlHydrodynamicReport.stepAccepted || !dammedHydrodynamicReport.stepAccepted) {
            return false;
        }
    }
    const double controlDownstreamDepth =
        daytimeCouplingFixture::sumChannelBandDepthMeters(intactFlow.state, eastCount, 5U, 6U, 0U, 0U);
    const double dammedDownstreamDepth =
        daytimeCouplingFixture::sumChannelBandDepthMeters(landslideFlow.state, eastCount, 5U, 6U, 0U, 0U);
    const double controlUpstreamDepth =
        daytimeCouplingFixture::sumChannelBandDepthMeters(intactFlow.state, eastCount, 5U, 6U, 5U, 6U);
    const double dammedUpstreamDepth =
        daytimeCouplingFixture::sumChannelBandDepthMeters(landslideFlow.state, eastCount, 5U, 6U, 5U, 6U);

    // (c) Static gravity holds the arch; coseismic collapse raises SWE bed from 2.09 m to > 4.5 m with signed velocity.
    StratifiedMatterVolume quakeVolume = buildArchOverStreamAndHillslopeVolume(catalog, 0.05);
    auto quakeFlow = buildSubArchStreamFixture(quakeVolume);
    StratifiedDaytimeStepParameters staticCheck{};
    staticCheck.stepDeltaSeconds = 1.0;
    staticCheck.enablePorousSurfaceCoupling = false;
    staticCheck.enableSubsurfaceContinuumStep = true;
    staticCheck.continuumEvolution.enablePercolationAndImbibition = false;
    staticCheck.continuumEvolution.enablePoreFluidSolidification = false;
    staticCheck.continuumEvolution.enableReactiveMineralTransfer = false;
    staticCheck.continuumEvolution.enableStressControlledWeathering = false;
    staticCheck.continuumEvolution.enableOverhangCollapse = true;
    staticCheck.slopeInstability.enableSlopeInstability = false;
    const auto staticCheckReport =
        advanceStratifiedDaytimeCouplingStep(quakeVolume, catalog, &quakeFlow.target, staticCheck);
    const std::size_t staticArchSpanCount = getColumnSpans(quakeVolume, 5U, 3U).size();

    seismicMechanics::SeismicGroundMotionSample directionalSample{};
    directionalSample.accelerationChartMetersPerSecondSquared = {-4.5, 2.0,
                                                                 3.2}; // East=-4.5, Up=+2.0, South=+3.2 => North=-3.2
    directionalSample.peakGroundAccelerationMetersPerSecondSquared = 6.5;
    directionalSample.dynamicShearStressPascals = 3.5e5;

    StratifiedDaytimeStepParameters quakeParameters{};
    quakeParameters.stepDeltaSeconds = 1.0;
    quakeParameters.enablePorousSurfaceCoupling = false;
    quakeParameters.enableSubsurfaceContinuumStep = false;
    quakeParameters.slopeInstability.enableSlopeInstability = false;
    quakeParameters.coseismicLoading = makeCoseismicForcingFromGroundMotion(directionalSample, 2.0e-4, false);
    const auto quakeReport =
        advanceStratifiedDaytimeCouplingStep(quakeVolume, catalog, &quakeFlow.target, quakeParameters);
    const double collapsedArchBedMeters = quakeFlow.state.cells[archChannelCell].bedElevationMeters;
    const bool directionalVelocityValid =
        !quakeReport.collapsedDebrisRecords.empty() &&
        std::abs(quakeReport.collapsedDebrisRecords[0U].launchVelocityEastMetersPerSecond -
                 (-4.5 * coseismicBallisticImpulseDurationSeconds)) < 1.0e-9 &&
        std::abs(quakeReport.collapsedDebrisRecords[0U].launchVelocityNorthMetersPerSecond -
                 (-3.2 * coseismicBallisticImpulseDurationSeconds)) < 1.0e-9 &&
        std::abs(quakeReport.collapsedDebrisRecords[0U].launchVelocityUpMetersPerSecond -
                 (2.0 * coseismicBallisticImpulseDurationSeconds)) < 1.0e-9;

    if (!(std::abs(synchronizedIntactArchBedMeters - initialArchBedMeters) < 1.0e-9 && staticCheckReport.stepAccepted &&
          staticArchSpanCount == 2U && slideReport.stepAccepted && slideReport.maximumRelativeMassError < 1.0e-11 &&
          slideReport.landslideDetachedColumnCount >= 12U && slideArchSpanCount == 3U &&
          std::abs(slideArchRoofBottomMeters - 10.0) < 1.0e-6 && std::abs(slideArchRoofTopMeters - 12.0) < 1.0e-6 &&
          slideSubArchBedMeters > initialArchBedMeters + 1.0 && slideSubArchBedMeters < 9.5 &&
          dammedUpstreamDepth > controlUpstreamDepth + 0.30 && dammedDownstreamDepth < controlDownstreamDepth * 0.45 &&
          quakeReport.stepAccepted && quakeReport.maximumRelativeMassError < 1.0e-11 &&
          quakeReport.coseismicCollapsedSpanCount == 6U && collapsedArchBedMeters > 4.5 && directionalVelocityValid)) {
        std::printf(
            "archSubArch FAIL: intactBed=%.2f->%.2f staticSpans=%zu slideSpans=%zu roof=[%.2f..%.2f] slideBed=%.2f "
            "up=%.3f/%.3f down=%.3f/%.3f quakeCol=%llu quakeBed=%.2f dirOk=%d\n",
            initialArchBedMeters, synchronizedIntactArchBedMeters, staticArchSpanCount, slideArchSpanCount,
            slideArchRoofBottomMeters, slideArchRoofTopMeters, slideSubArchBedMeters, dammedUpstreamDepth,
            controlUpstreamDepth, dammedDownstreamDepth, controlDownstreamDepth,
            static_cast<unsigned long long>(quakeReport.coseismicCollapsedSpanCount), collapsedArchBedMeters,
            directionalVelocityValid ? 1 : 0);
        return false;
    }
    return true;
}

bool verifyTraceFilmDrainAndInvalidFluidRowRollback() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    std::vector<std::vector<StratifiedColumnSpan>> columns(4U);
    for (auto& column : columns) {
        StratifiedColumnSpan dryTraceMeltSpan =
            makeStratifiedColumnSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.20, 0.0, 293.15,
                                     silicateMeltCarrierFluidRowIndex, 0.0, {}, catalog);
        dryTraceMeltSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter = 1.0e-10; // ~3.7e-14 m trace melt film
        synchronizeSpanDerivedState(dryTraceMeltSpan, catalog);
        column = {dryTraceMeltSpan};
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(2U, 2U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    StratifiedDaytimeStepParameters rainParameters{};
    rainParameters.stepDeltaSeconds = 5.0;
    rainParameters.enablePorousSurfaceCoupling = true;
    rainParameters.porousSurfaceCoupling.enableRainfallInfiltration = true;
    rainParameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 2.0e-3;
    rainParameters.porousSurfaceCoupling.precipitationCarrierFluidRowIndex = aqueousCarrierFluidRowIndex;
    rainParameters.porousSurfaceCoupling.enablePerchedSpringSeepage = false;
    rainParameters.enableSubsurfaceContinuumStep = false;
    rainParameters.slopeInstability.enableSlopeInstability = false;
    const auto rainReport = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, rainParameters);

    // Fault injection: invalid carrierFluidPropertyRowIndex must be rejected with atomic rollback.
    StratifiedMatterVolume badVolume = volume;
    badVolume.spans[0U].carrierFluidPropertyRowIndex = 99U;
    const double initialMassSnapshot = badVolume.spans[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter;
    const auto rejectedReport = advanceStratifiedDaytimeCouplingStep(badVolume, catalog, nullptr, rainParameters);

    const double drainedTraceMelt =
        rainReport.stepBoundaryFluxes.externalSeepageOutflowFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex];
    if (!(rainReport.stepAccepted && rainReport.maximumRelativeMassError < 1.0e-11 &&
          std::abs(drainedTraceMelt - 4.0e-10) < 1.0e-18 && !rejectedReport.stepAccepted &&
          badVolume.spans[0U].carrierFluidPropertyRowIndex == 99U &&
          badVolume.spans[0U].poreFluid.carrierFluidMassKilogramsPerSquareMeter == initialMassSnapshot)) {
        std::printf("traceDrainRollback FAIL: rainAcc=%d err=%.3e drainedMelt=%.3e badAcc=%d\n",
                    rainReport.stepAccepted ? 1 : 0, rainReport.maximumRelativeMassError, drainedTraceMelt,
                    rejectedReport.stepAccepted ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace

bool checkMultiSpanArchAndDirectionalSeismicTests() {
    return verifyNaturalArchSubArchLandslideAndCollapseBedSynchronization() &&
           verifyTraceFilmDrainAndInvalidFluidRowRollback() && checkMultiFluidSliverTraceTests();
}

} // namespace derivean::engine::test
