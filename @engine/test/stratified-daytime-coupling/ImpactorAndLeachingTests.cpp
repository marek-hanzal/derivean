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

bool verifyIversonAnalyticalAndLeachingCausality() {
    const double responseZero = computeIversonTransientPressureHeadResponse(0.0);
    const double responseLow = computeIversonTransientPressureHeadResponse(0.5);
    const double responseHigh = computeIversonTransientPressureHeadResponse(2.0);
    const double expectedResponseHigh = std::sqrt(2.0 / std::numbers::pi) * std::exp(-0.5) - std::erfc(std::sqrt(0.5));
    if (!(responseZero == 0.0 && responseLow > 0.0 && responseHigh > responseLow &&
          std::abs(responseHigh - expectedResponseHigh) < 1.0e-12)) {
        std::printf("iversonAnalytical FAIL: responseHigh=%.12f expected=%.12f\n", responseHigh, expectedResponseHigh);
        return false;
    }

    const double slopeRadians = 26.0 * (std::numbers::pi / 180.0);
    const double frictionTangent = 0.65;
    const double dryFactor =
        computeIversonSlopeFactorOfSafety(0.0, 2'000.0, 1'000.0, 0.05, 9.81, 2.0, slopeRadians, frictionTangent);
    const double expectedDryFactor = ((2'000.0 - 50.0) / 2'000.0) * (frictionTangent / std::tan(slopeRadians));
    const double saturatedFactor =
        computeIversonSlopeFactorOfSafety(0.0, 2'000.0, 1'000.0, 0.95, 9.81, 2.0, slopeRadians, frictionTangent);
    const double expectedSaturatedFactor = ((2'000.0 - 950.0) / 2'000.0) * (frictionTangent / std::tan(slopeRadians));
    const double seismicDryFactor = computeIversonSlopeFactorOfSafety(0.0, 2'000.0, 1'000.0, 0.05, 9.81, 2.0,
                                                                      slopeRadians, frictionTangent, 2.0, 3.0);
    if (!(std::abs(dryFactor - expectedDryFactor) < 1.0e-12 && dryFactor > 1.25 &&
          std::abs(saturatedFactor - expectedSaturatedFactor) < 1.0e-12 && saturatedFactor < 0.75 &&
          seismicDryFactor < dryFactor)) {
        std::printf("iversonAnalytical FAIL: dry=%.6f saturated=%.6f seismic=%.6f\n", dryFactor, saturatedFactor,
                    seismicDryFactor);
        return false;
    }

    // Cement-leaching-triggered slope instability: thin cement initially holds a wet dipping soluble slab
    // stable (FS > 1), then reactive dissolution leaches cementation until FS drops below 1.0 and triggers failure!
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    catalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 5.0e-3;
    catalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 400.0;
    catalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 500.0;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    std::vector<std::vector<StratifiedColumnSpan>> columns(5U);
    for (std::uint32_t eastIndex = 0U; eastIndex < 5U; ++eastIndex) {
        const double sealTop = 1.0 + 0.55 * static_cast<double>(4U - eastIndex);
        columns[eastIndex].push_back(makeStratifiedColumnSpan(0.0, sealTop, fineArgillaceousEndMemberSolidRowIndex,
                                                              0.14, 0.9, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10,
                                                              zeroSolutes, catalog));
        if (eastIndex < 4U) {
            columns[eastIndex].push_back(makeStratifiedColumnSpan(
                sealTop, sealTop + 2.0, carbonateCrystallineEndMemberSolidRowIndex, 0.30, 0.00048, 0.0, 293.15,
                aqueousCarrierFluidRowIndex, 0.96, zeroSolutes, catalog));
        }
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(5U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    StratifiedDaytimeStepParameters heldParameters{};
    heldParameters.stepDeltaSeconds = 1.0;
    heldParameters.enablePorousSurfaceCoupling = false;
    heldParameters.enableSubsurfaceContinuumStep = false;
    heldParameters.slopeInstability.enableSlopeInstability = true;
    const auto heldReport = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, heldParameters);

    StratifiedDaytimeStepParameters leachingParameters{};
    leachingParameters.stepDeltaSeconds = 600.0;
    leachingParameters.enablePorousSurfaceCoupling = true;
    leachingParameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 2.0e-3;
    leachingParameters.porousSurfaceCoupling.enableSurfaceFlowInfiltration = false;
    leachingParameters.porousSurfaceCoupling.enableLateralBankImbibition = false;
    leachingParameters.porousSurfaceCoupling.enablePerchedSpringSeepage = false;
    leachingParameters.enableSubsurfaceContinuumStep = true;
    leachingParameters.continuumEvolution.enablePercolationAndImbibition = false;
    leachingParameters.continuumEvolution.enablePoreFluidSolidification = false;
    leachingParameters.continuumEvolution.enableReactiveMineralTransfer = true;
    leachingParameters.continuumEvolution.enableStressControlledWeathering = false;
    leachingParameters.continuumEvolution.enableOverhangCollapse = false;
    leachingParameters.slopeInstability.enableSlopeInstability = true;

    std::uint64_t leachedDetachedCount = 0U;
    double worstMassError = heldReport.maximumRelativeMassError;
    for (std::uint32_t stepIndex = 0U; stepIndex < 6U; ++stepIndex) {
        const auto stepReport = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, leachingParameters);
        if (!stepReport.stepAccepted) {
            return false;
        }
        worstMassError = std::max(worstMassError, stepReport.maximumRelativeMassError);
        leachedDetachedCount += stepReport.landslideDetachedColumnCount;
        if (leachedDetachedCount > 0U) {
            break;
        }
    }
    if (!(heldReport.stepAccepted && heldReport.landslideDetachedColumnCount == 0U &&
          heldReport.minimumSlopeFactorOfSafety > 1.01 && leachedDetachedCount > 0U && worstMassError < 1.0e-11)) {
        std::printf("iversonLeach FAIL: heldDetached=%llu heldFactor=%.4f leachedDetached=%llu error=%.3e\n",
                    static_cast<unsigned long long>(heldReport.landslideDetachedColumnCount),
                    heldReport.minimumSlopeFactorOfSafety, static_cast<unsigned long long>(leachedDetachedCount),
                    worstMassError);
        return false;
    }
    return true;
}

bool verifyBolideMultiSpanExcavationConservation() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> layeredSolutes{0.40, 0.18, 0.09, 2.50};

    constexpr std::uint32_t side = 24U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    for (std::size_t columnIndex = 0U; columnIndex < columns.size(); ++columnIndex) {
        columns[columnIndex] = {
            makeStratifiedColumnSpan(0.0, 3.0, maficSilicateEndMemberSolidRowIndex, 0.14, 0.80, 0.05, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.85, layeredSolutes, catalog),
            makeStratifiedColumnSpan(5.0, 8.0, carbonateCrystallineEndMemberSolidRowIndex, 0.22, 0.65, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.60, layeredSolutes, catalog),
            makeStratifiedColumnSpan(8.0, 10.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.30, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.45, layeredSolutes, catalog),
        };
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    auto flowFixture = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);

    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 1.0;
    parameters.enablePorousSurfaceCoupling = false;
    parameters.enableSubsurfaceContinuumStep = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    parameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 12.0,
        .impactCenterNorthMeters = 12.0,
        .transientCavityRadiusMeters = 4.5,
        .transientCavityDepthMeters = 7.5,
        .ejectaRimOuterRadiusMultiplier = 2.2,
        .escapedEjectaFraction = 0.15,
        .subCraterFractureRadiusMultiplier = 1.6,
        .peakShockDamageFraction = 0.65,
        .impactThermalHeatingKelvin = 120.0,
    });

    const StratifiedDaytimeStepReport report =
        advanceStratifiedDaytimeCouplingStep(volume, catalog, &flowFixture.target, parameters);
    const auto centerSpans = getColumnSpans(volume, 12U, 12U);
    const auto rimSpans = getColumnSpans(volume, 17U, 12U);
    const double centerBedElevation = flowFixture.state.cells[12U * side + 12U].bedElevationMeters;
    const double rimBedElevation = flowFixture.state.cells[17U * side + 12U].bedElevationMeters;

    if (!(report.stepAccepted && report.maximumRelativeMassError < 1.0e-11 &&
          report.impactorExcavatedSolidMassKilograms > 1.0e5 && report.impactorDepositedRimSolidMassKilograms > 1.0e5 &&
          report.stepBoundaryFluxes.impactorEscapeSolidMassKilograms > 1.0e4 &&
          report.stepBoundaryFluxes.impactorEscapeCarrierFluidMassKilograms > 1.0e2 && centerSpans.size() == 1U &&
          centerSpans[0U].topElevationMeters < 3.0 && centerSpans[0U].brittleDamageFraction > 0.60 &&
          rimSpans.back().topElevationMeters > 10.2 && centerBedElevation < 3.0 && rimBedElevation > 10.2)) {
        std::printf(
            "bolideExcavation FAIL: error=%.3e excavated=%.1f rim=%.1f escaped=%.1f centerTop=%.2f rimTop=%.2f\n",
            report.maximumRelativeMassError, report.impactorExcavatedSolidMassKilograms,
            report.impactorDepositedRimSolidMassKilograms, report.stepBoundaryFluxes.impactorEscapeSolidMassKilograms,
            centerBedElevation, rimBedElevation);
        return false;
    }
    return true;
}

} // namespace

bool checkImpactorExcavationTests() {
    return verifyIversonAnalyticalAndLeachingCausality() && verifyBolideMultiSpanExcavationConservation();
}

} // namespace derivean::engine::test
