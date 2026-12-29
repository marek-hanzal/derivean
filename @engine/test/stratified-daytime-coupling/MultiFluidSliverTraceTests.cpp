#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;

bool verifyAeolianSubFiveMillimeterSliverTraceFluidConservation() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    constexpr std::uint32_t side = 4U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    for (std::uint32_t northIndex = 0U; northIndex < side; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < side; ++eastIndex) {
            auto& column = columns[northIndex * side + eastIndex];
            if (eastIndex == 1U && northIndex == 1U) {
                // Unconsolidated dry-trace melt-bearing sand (~2 kg total melt across one deep lens + trace top).
                StratifiedColumnSpan deepMeltSpan =
                    makeStratifiedColumnSpan(0.0, 2.0, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.85, 0.0, 1'300.0,
                                             silicateMeltCarrierFluidRowIndex, 0.0023, {}, catalog);
                StratifiedColumnSpan topTraceMeltSpan =
                    makeStratifiedColumnSpan(2.0, 2.5, coarseSiliciclasticEndMemberSolidRowIndex, 0.32, 0.0, 0.0,
                                             293.15, silicateMeltCarrierFluidRowIndex, 0.0, {}, catalog);
                topTraceMeltSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter = 2.0e-7; // ~7.4e-11 m
                synchronizeSpanDerivedState(topTraceMeltSpan, catalog);
                column = {deepMeltSpan, topTraceMeltSpan};
            } else {
                // Consolidated wet aqueous rock surrounding column (1, 1).
                column = {makeStratifiedColumnSpan(0.0, 2.5, fineArgillaceousEndMemberSolidRowIndex, 0.18, 0.90, 0.0,
                                                   293.15, aqueousCarrierFluidRowIndex, 0.70, {}, catalog)};
            }
        }
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    // Diagonal wind blows a < 5 mm granular sliver carrying ~1e-9 kg/m^2 silicate melt onto wet row-0 rock.
    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 0.05;
    parameters.enablePorousSurfaceCoupling = false;
    parameters.enableSubsurfaceContinuumStep = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    parameters.aerodynamicDeflation.enableAerodynamicDeflation = true;
    parameters.aerodynamicDeflation.meanWindVelocityEastMetersPerSecond = 11.0;
    parameters.aerodynamicDeflation.meanWindVelocityNorthMetersPerSecond = 11.0;

    const auto report = advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, parameters);
    if (!(report.stepAccepted && report.aerodynamicDeflatedSolidMassKilograms > 0.0 &&
          report.aerodynamicDeflatedSolidMassKilograms < 10.0 && report.maximumRelativeMassError < 1.0e-11 &&
          report.maximumSubstepRelativeMassError < 1.0e-11)) {
        std::printf("aeolianSliverTrace FAIL: accepted=%d deflated=%.4f err=%.3e subErr=%.3e\n",
                    report.stepAccepted ? 1 : 0, report.aerodynamicDeflatedSolidMassKilograms,
                    report.maximumRelativeMassError, report.maximumSubstepRelativeMassError);
        return false;
    }
    return true;
}

bool verifyBolideZeroPointTwoMillimeterContactSliverAndStageTwoTracePercolation() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    constexpr std::uint32_t side = 12U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    for (std::size_t columnIndex = 0U; columnIndex < columns.size(); ++columnIndex) {
        StratifiedColumnSpan lowerAqueous =
            makeStratifiedColumnSpan(0.0, 5.0, fineArgillaceousEndMemberSolidRowIndex, 0.20, 0.85, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.75, {}, catalog);
        StratifiedColumnSpan upperTraceBrine =
            makeStratifiedColumnSpan(5.0, 7.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.35, 0.0, 293.15,
                                     salineBrineCarrierFluidRowIndex, 0.0, {}, catalog);
        // Sub-threshold trace film (1e-13 m) of saline brine (row 1) over wet aqueous rock (row 0).
        upperTraceBrine.poreFluid.carrierFluidMassKilogramsPerSquareMeter = 1.0e-10;
        synchronizeSpanDerivedState(upperTraceBrine, catalog);
        columns[columnIndex] = {lowerAqueous, upperTraceBrine};
    }
    // Give one corner span a ~2 kg brine reservoir so any 1e-10 kg transmutation exceeds 1e-11 relative error.
    columns[0U][1U].poreFluid.carrierFluidMassKilogramsPerSquareMeter = 2.0;
    synchronizeSpanDerivedState(columns[0U][1U], catalog);

    StratifiedMatterVolume bolideVolume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, columns, catalog);
    // Paraboloidal cavity floor at center = 7.0 - 1.9998 = 5.0002 m (0.2 mm above the row-0 / row-1 contact!).
    StratifiedDaytimeStepParameters impactParameters{};
    impactParameters.stepDeltaSeconds = 1.0;
    impactParameters.enablePorousSurfaceCoupling = false;
    impactParameters.enableSubsurfaceContinuumStep = false;
    impactParameters.slopeInstability.enableSlopeInstability = false;
    impactParameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 6.5,
        .impactCenterNorthMeters = 6.5,
        .transientCavityRadiusMeters = 3.0,
        .transientCavityDepthMeters = 1.9998,
        .escapedEjectaFraction = 0.20,
    });
    const auto impactReport = advanceStratifiedDaytimeCouplingStep(bolideVolume, catalog, nullptr, impactParameters);

    // Stage-2 percolation over the same multi-fluid volume with sub-threshold trace brine films.
    StratifiedMatterVolume percolationVolume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    StratifiedDaytimeStepParameters percolationParameters{};
    percolationParameters.stepDeltaSeconds = 5.0;
    percolationParameters.enablePorousSurfaceCoupling = false;
    percolationParameters.enableSubsurfaceContinuumStep = true;
    percolationParameters.continuumEvolution.enablePercolationAndImbibition = true;
    percolationParameters.continuumEvolution.enablePoreFluidSolidification = false;
    percolationParameters.continuumEvolution.enableReactiveMineralTransfer = false;
    percolationParameters.continuumEvolution.enableStressControlledWeathering = false;
    percolationParameters.continuumEvolution.enableOverhangCollapse = false;
    percolationParameters.slopeInstability.enableSlopeInstability = false;
    const auto percolationReport =
        advanceStratifiedDaytimeCouplingStep(percolationVolume, catalog, nullptr, percolationParameters);

    const double drainedTraceBrine =
        percolationReport.stepBoundaryFluxes
            .externalSeepageOutflowFluidMassByRowKilograms[salineBrineCarrierFluidRowIndex];
    if (!(impactReport.stepAccepted && impactReport.maximumRelativeMassError < 1.0e-11 &&
          impactReport.maximumSubstepRelativeMassError < 1.0e-11 && percolationReport.stepAccepted &&
          percolationReport.maximumRelativeMassError < 1.0e-11 && drainedTraceBrine > 1.0e-9)) {
        std::printf(
            "bolideSliverAndStageTwoTrace FAIL: impactAcc=%d impactErr=%.3e percAcc=%d percErr=%.3e drained=%.3e\n",
            impactReport.stepAccepted ? 1 : 0, impactReport.maximumRelativeMassError,
            percolationReport.stepAccepted ? 1 : 0, percolationReport.maximumRelativeMassError, drainedTraceBrine);
        return false;
    }
    return true;
}

} // namespace

bool checkMultiFluidSliverTraceTests() {
    return verifyAeolianSubFiveMillimeterSliverTraceFluidConservation() &&
           verifyBolideZeroPointTwoMillimeterContactSliverAndStageTwoTracePercolation();
}

} // namespace derivean::engine::test
