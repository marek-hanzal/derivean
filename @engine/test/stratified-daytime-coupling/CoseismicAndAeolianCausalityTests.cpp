#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/AerodynamicSpanDeflation.hpp"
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

bool verifyFecanCapillaryMoistureWindResistanceCausality() {
    const double thresholdSand = computeFecanThresholdMoisturePercent(3.0);
    const double expectedThresholdSand = 0.0014 * 9.0 + 0.17 * 3.0;
    const double dryMultiplier = computeFecanCapillaryThresholdMultiplier(0.40, 3.0);
    const double wetMultiplier = computeFecanCapillaryThresholdMultiplier(4.0, 3.0);
    const double expectedWetMultiplier = std::sqrt(1.0 + 1.21 * std::pow(4.0 - expectedThresholdSand, 0.68));
    if (!(std::abs(thresholdSand - expectedThresholdSand) < 1.0e-12 && std::abs(dryMultiplier - 1.0) < 1.0e-12 &&
          std::abs(wetMultiplier - expectedWetMultiplier) < 1.0e-12 && wetMultiplier > 1.8)) {
        std::printf("aeolianCausality FAIL: Fecan threshold=%.6f mult=%.6f expected=%.6f\n", thresholdSand,
                    wetMultiplier, expectedWetMultiplier);
        return false;
    }

    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    auto buildSandStackVolume = [&](double cementationFraction, double basalInitialSaturation) {
        std::vector<std::vector<StratifiedColumnSpan>> columns(3U);
        for (std::uint32_t eastIndex = 0U; eastIndex < 3U; ++eastIndex) {
            columns[eastIndex] = {
                makeStratifiedColumnSpan(0.0, 0.30, coarseSiliciclasticEndMemberSolidRowIndex, 0.34,
                                         cementationFraction, 0.0, 293.15, aqueousCarrierFluidRowIndex,
                                         basalInitialSaturation, zeroSolutes, catalog),
                makeStratifiedColumnSpan(0.30, 0.60, coarseSiliciclasticEndMemberSolidRowIndex, 0.34,
                                         cementationFraction, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                         zeroSolutes, catalog),
                makeStratifiedColumnSpan(0.60, 0.90, coarseSiliciclasticEndMemberSolidRowIndex, 0.34,
                                         cementationFraction, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                         zeroSolutes, catalog),
            };
        }
        return buildStratifiedVolumeFromColumnSpans(3U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    };

    StratifiedMatterVolume dryVolume = buildSandStackVolume(0.0, 0.0);
    StratifiedMatterVolume capillaryWettedVolume = buildSandStackVolume(0.0, 1.0);
    StratifiedMatterVolume cementedVolume = buildSandStackVolume(0.45, 0.0);

    // Wet the top layer of capillaryWettedVolume purely via upward van Genuchten capillary imbibition!
    StratifiedEvolutionParameters imbibitionParameters{};
    imbibitionParameters.stepDeltaSeconds = 2'000.0;
    imbibitionParameters.percolationSubstepCount = 40U;
    imbibitionParameters.enablePercolationAndImbibition = true;
    imbibitionParameters.enablePoreFluidSolidification = false;
    imbibitionParameters.enableReactiveMineralTransfer = false;
    imbibitionParameters.enableStressControlledWeathering = false;
    imbibitionParameters.enableOverhangCollapse = false;
    imbibitionParameters.enableLateralSeepageOutflow = false;
    imbibitionParameters.enableExposedFaceEvaporation = false;
    imbibitionParameters.enableFixedBasalFluidTable = true;
    imbibitionParameters.fixedBasalFluidTableElevationMeters = 0.15;
    for (std::uint32_t stepIndex = 0U; stepIndex < 35U; ++stepIndex) {
        const auto imbibitionReport =
            advanceStratifiedContinuumStep(capillaryWettedVolume, catalog, imbibitionParameters);
        if (!imbibitionReport.stepAccepted) {
            return false;
        }
    }
    const double imbibedTopSaturation =
        getColumnSpans(capillaryWettedVolume, 0U, 0U).back().poreFluid.saturationFraction;
    const double dryCriticalShear = computeAerodynamicCriticalShearStressPascals(
        getColumnSpans(dryVolume, 0U, 0U).back(), catalog, defaultSurfaceAirDensityKilogramsPerCubicMeter);
    const double wetCriticalShear = computeAerodynamicCriticalShearStressPascals(
        getColumnSpans(capillaryWettedVolume, 0U, 0U).back(), catalog, defaultSurfaceAirDensityKilogramsPerCubicMeter);

    // Choose gale wind speed strictly between dry threshold and capillary-wetted threshold!
    const double targetShearPascals = 0.5 * (dryCriticalShear + wetCriticalShear);
    const double galeWindSpeedMetersPerSecond = std::sqrt(
        targetShearPascals / (defaultSurfaceAirDensityKilogramsPerCubicMeter * defaultAerodynamicDragCoefficient));

    StratifiedDaytimeStepParameters windParameters{};
    windParameters.stepDeltaSeconds = 300.0;
    windParameters.enablePorousSurfaceCoupling = false;
    windParameters.enableSubsurfaceContinuumStep = false;
    windParameters.slopeInstability.enableSlopeInstability = false;
    windParameters.aerodynamicDeflation.enableAerodynamicDeflation = true;
    windParameters.aerodynamicDeflation.meanWindVelocityEastMetersPerSecond = galeWindSpeedMetersPerSecond;

    const StratifiedDaytimeStepReport dryWindReport =
        advanceStratifiedDaytimeCouplingStep(dryVolume, catalog, nullptr, windParameters);
    const StratifiedDaytimeStepReport wetWindReport =
        advanceStratifiedDaytimeCouplingStep(capillaryWettedVolume, catalog, nullptr, windParameters);
    const StratifiedDaytimeStepReport cementedWindReport =
        advanceStratifiedDaytimeCouplingStep(cementedVolume, catalog, nullptr, windParameters);

    if (!(imbibedTopSaturation > 0.25 && wetCriticalShear > dryCriticalShear * 2.5 && dryWindReport.stepAccepted &&
          wetWindReport.stepAccepted && cementedWindReport.stepAccepted &&
          dryWindReport.maximumRelativeMassError < 1.0e-11 && wetWindReport.maximumRelativeMassError < 1.0e-11 &&
          dryWindReport.aerodynamicDeflatedSolidMassKilograms > 10.0 &&
          dryWindReport.stepBoundaryFluxes.aeolianExportSolidMassKilograms > 1.0 &&
          wetWindReport.aerodynamicDeflatedSolidMassKilograms == 0.0 &&
          cementedWindReport.aerodynamicDeflatedSolidMassKilograms == 0.0)) {
        std::printf("aeolianCausality FAIL: imbibedS=%.3f tauDry=%.3f tauWet=%.3f dryDeflated=%.2f wetDeflated=%.2f "
                    "cemDeflated=%.2f err=%.3e\n",
                    imbibedTopSaturation, dryCriticalShear, wetCriticalShear,
                    dryWindReport.aerodynamicDeflatedSolidMassKilograms,
                    wetWindReport.aerodynamicDeflatedSolidMassKilograms,
                    cementedWindReport.aerodynamicDeflatedSolidMassKilograms, dryWindReport.maximumRelativeMassError);
        return false;
    }
    return true;
}

bool verifyCoseismicArchCollapseAndFracturePermeabilitySurge() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    // Configure tensile strength so an 8 m flat bridge (thickness 2.0 m) holds under static gravity (~0.56 MPa demand
    // vs 0.85 MPa strength), then collapses cleanly under a coseismic peak acceleration pulse!
    SolidMatrixPropertyRow& bridgeRow = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
    bridgeRow.uncementedTensileStrengthMegapascals = 0.0;
    bridgeRow.cementedTensileStrengthMegapascals = 1.70;
    bridgeRow.shearToTensileStrengthRatio = 4.0;

    constexpr std::uint32_t eastCount = 10U;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount);
    // Left abutment (col 0): saturated fractured-rock aquifer with exposed east wall facing air chamber.
    columns[0U] = {makeStratifiedColumnSpan(0.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.22, 0.50, 0.05,
                                            293.15, aqueousCarrierFluidRowIndex, 0.96, zeroSolutes, catalog)};
    // Right abutment (col 9): grounded pillar.
    columns[9U] = {makeStratifiedColumnSpan(0.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.22, 0.50, 0.05,
                                            293.15, aqueousCarrierFluidRowIndex, 0.96, zeroSolutes, catalog)};
    // Open-arch span (cols 1..8): floor [0..1], open air chamber [1..4], bridge deck [4..6].
    for (std::uint32_t eastIndex = 1U; eastIndex <= 8U; ++eastIndex) {
        columns[eastIndex] = {
            makeStratifiedColumnSpan(0.0, 1.0, fineArgillaceousEndMemberSolidRowIndex, 0.14, 0.80, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.10, zeroSolutes, catalog),
            makeStratifiedColumnSpan(4.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.22, 0.50, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.20, zeroSolutes, catalog),
        };
    }

    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(eastCount, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    // Measure baseline pre-quake spring discharge from the saturated abutment (col 0) before seismic fracturing.
    StratifiedMatterVolume preQuakeSeepageProbe = volume;
    auto preQuakeFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(preQuakeSeepageProbe);
    StratifiedDaytimeStepParameters seepageOnlyParameters{};
    seepageOnlyParameters.stepDeltaSeconds = 30.0;
    seepageOnlyParameters.enablePorousSurfaceCoupling = true;
    seepageOnlyParameters.porousSurfaceCoupling.enableRainfallInfiltration = false;
    seepageOnlyParameters.porousSurfaceCoupling.enableSurfaceFlowInfiltration = false;
    seepageOnlyParameters.porousSurfaceCoupling.enableLateralBankImbibition = false;
    seepageOnlyParameters.porousSurfaceCoupling.enablePerchedSpringSeepage = true;
    seepageOnlyParameters.enableSubsurfaceContinuumStep = false;
    seepageOnlyParameters.slopeInstability.enableSlopeInstability = false;

    const auto baselineSpringReport = advanceStratifiedDaytimeCouplingStep(preQuakeSeepageProbe, catalog,
                                                                           &preQuakeFlow.target, seepageOnlyParameters);

    // Control: zero seismic acceleration leaves the weakened arch standing intact.
    StratifiedDaytimeStepParameters staticParameters{};
    staticParameters.stepDeltaSeconds = 1.0;
    staticParameters.enablePorousSurfaceCoupling = false;
    staticParameters.enableSubsurfaceContinuumStep = true;
    staticParameters.continuumEvolution.enablePercolationAndImbibition = false;
    staticParameters.continuumEvolution.enablePoreFluidSolidification = false;
    staticParameters.continuumEvolution.enableReactiveMineralTransfer = false;
    staticParameters.continuumEvolution.enableStressControlledWeathering = false;
    staticParameters.continuumEvolution.enableOverhangCollapse = true;
    staticParameters.slopeInstability.enableSlopeInstability = false;
    staticParameters.coseismicLoading.enableCoseismicLoading = true;
    staticParameters.coseismicLoading.peakGroundAccelerationHorizontalMetersPerSecondSquared = 0.0;

    const auto staticReport = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, staticParameters);
    const double preQuakeAbutmentDamage = getColumnSpans(volume, 0U, 0U)[0U].brittleDamageFraction;

    // Perturbation: strong coseismic pulse from seismic-mechanics ground motion sample!
    seismicMechanics::SeismicGroundMotionSample quakeSample{};
    quakeSample.accelerationChartMetersPerSecondSquared = {6.0, 2.5, 1.5};
    quakeSample.peakGroundAccelerationMetersPerSecondSquared = 6.5;
    quakeSample.dynamicShearStressPascals = 3.0e5;

    StratifiedDaytimeStepParameters quakeParameters{};
    quakeParameters.stepDeltaSeconds = 1.0;
    quakeParameters.enablePorousSurfaceCoupling = false;
    quakeParameters.enableSubsurfaceContinuumStep = false;
    quakeParameters.slopeInstability.enableSlopeInstability = false;
    quakeParameters.coseismicLoading = makeCoseismicForcingFromGroundMotion(quakeSample, 2.0e-4, false);

    const auto quakeReport = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, quakeParameters);
    const double postQuakeAbutmentDamage = getColumnSpans(volume, 0U, 0U)[0U].brittleDamageFraction;
    const auto collapsedMidspanSpans = getColumnSpans(volume, 4U, 0U);
    const std::size_t collapsedMidspanSpanCount = collapsedMidspanSpans.size();
    const double collapsedMidspanTalusBottomMeters =
        (collapsedMidspanSpanCount >= 2U) ? collapsedMidspanSpans[1U].bottomElevationMeters : 1.0e9;
    const double collapsedMidspanTalusCementation =
        (collapsedMidspanSpanCount >= 2U) ? collapsedMidspanSpans[1U].cementationFraction : 1.0;

    // Measure post-quake spring discharge from the newly fractured abutment!
    auto postQuakeFlow = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);
    const auto postQuakeSpringReport =
        advanceStratifiedDaytimeCouplingStep(volume, catalog, &postQuakeFlow.target, seepageOnlyParameters);

    if (!(baselineSpringReport.stepAccepted && staticReport.stepAccepted && quakeReport.stepAccepted &&
          postQuakeSpringReport.stepAccepted && staticReport.coseismicCollapsedSpanCount == 0U &&
          getColumnSpans(preQuakeSeepageProbe, 4U, 0U).size() == 2U && quakeReport.coseismicCollapsedSpanCount == 8U &&
          quakeReport.collapsedDebrisRecords.size() == 8U && quakeReport.coseismicFracturedSpanCount >= 2U &&
          quakeReport.maximumRelativeMassError < 1.0e-11 && postQuakeAbutmentDamage > preQuakeAbutmentDamage + 0.15 &&
          collapsedMidspanSpanCount == 2U && collapsedMidspanTalusBottomMeters <= 1.0 + 1.0e-6 &&
          collapsedMidspanTalusCementation == 0.0 &&
          postQuakeSpringReport.springDischargedFluidMassKilograms >
              baselineSpringReport.springDischargedFluidMassKilograms * 1.5)) {
        std::printf(
            "coseismicCausality FAIL: collapsed=%llu fractured=%llu dam=%.3f->%.3f spring=%.3f->%.3f err=%.3e\n",
            static_cast<unsigned long long>(quakeReport.coseismicCollapsedSpanCount),
            static_cast<unsigned long long>(quakeReport.coseismicFracturedSpanCount), preQuakeAbutmentDamage,
            postQuakeAbutmentDamage, baselineSpringReport.springDischargedFluidMassKilograms,
            postQuakeSpringReport.springDischargedFluidMassKilograms, quakeReport.maximumRelativeMassError);
        return false;
    }
    return true;
}

} // namespace

bool checkCoseismicAndAeolianCausalityTests() {
    return verifyFecanCapillaryMoistureWindResistanceCausality() &&
           verifyCoseismicArchCollapseAndFracturePermeabilitySurge();
}

} // namespace derivean::engine::test
