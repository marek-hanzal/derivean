#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;

[[nodiscard]] StratifiedColumnSpan buildAqueousSpan(
    double bottomMeters, double topMeters, std::uint32_t solidRowIndex, double porosityFraction,
    double cementationFraction, double saturationFraction,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& solutes,
    const StratifiedContinuumMaterialCatalog& catalog) {
    return makeStratifiedColumnSpan(bottomMeters, topMeters, solidRowIndex, porosityFraction, cementationFraction, 0.0,
                                    293.15, aqueousCarrierFluidRowIndex, saturationFraction, solutes, catalog);
}

bool verifyBidirectionalInfiltrationAquiferAndSpringClosure() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const std::array<double, maximumReactiveSoluteSpeciesCount> highCarbonateSolutes{1.8, 0.25, 0.0, 0.0};

    // 6x1 cross-section: dry bank [0], flooded channel [1], perched aquifer [2..3], valley floor [4..5].
    constexpr std::uint32_t eastCount = 6U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount);
    columns[0U] = {
        buildAqueousSpan(0.0, 2.0, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.6, 0.08, zeroSolutes, catalog),
        buildAqueousSpan(2.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.4, 0.05, zeroSolutes, catalog)};
    columns[1U] = {
        buildAqueousSpan(0.0, 1.5, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.6, 0.10, zeroSolutes, catalog),
        buildAqueousSpan(1.5, 2.5, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.4, 0.15, zeroSolutes, catalog)};
    for (std::uint32_t eastIndex = 2U; eastIndex <= 3U; ++eastIndex) {
        columns[eastIndex] = {
            buildAqueousSpan(0.0, 2.0, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.6, 0.15, zeroSolutes, catalog),
            buildAqueousSpan(2.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.32, 0.4, 0.96, highCarbonateSolutes,
                             catalog),
        };
    }
    for (std::uint32_t eastIndex = 4U; eastIndex <= 5U; ++eastIndex) {
        columns[eastIndex] = {
            buildAqueousSpan(0.0, 1.5, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.6, 0.10, zeroSolutes, catalog),
        };
    }

    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(eastCount, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    auto flowFixture = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);
    flowFixture.state.cells[1U].mobileDepthMeters = 1.2;
    flowFixture.solutes[1U][1U] = 0.6;

    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 120.0;
    parameters.enablePorousSurfaceCoupling = true;
    parameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = 2.0e-5;
    parameters.porousSurfaceCoupling.precipitationSoluteConcentrationsKilogramsPerCubicMeter = {0.0, 0.05, 0.0, 0.0};
    parameters.porousSurfaceCoupling.enableSpringMouthMineralPrecipitation = true;
    parameters.porousSurfaceCoupling.springMouthExposureExchangeScale = 4.0;
    parameters.enableSubsurfaceContinuumStep = true;
    parameters.continuumEvolution.percolationSubstepCount = 4U;
    parameters.continuumEvolution.enableReactiveMineralTransfer = true;
    parameters.continuumEvolution.enableStressControlledWeathering = false;
    parameters.continuumEvolution.enableOverhangCollapse = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    parameters.advanceCoupledSurfaceFlow = true;
    parameters.surfaceFlowSubstepCount = 4U;

    const double initialBankSaturation = getColumnSpans(volume, 0U, 0U)[1U].poreFluid.saturationFraction;
    const double initialChannelBedSaturation = getColumnSpans(volume, 1U, 0U)[1U].poreFluid.saturationFraction;
    const double initialOutcropCementation = getColumnSpans(volume, 3U, 0U)[1U].cementationFraction;

    double worstMassError = 0.0;
    double totalSurfaceInfiltrated = 0.0;
    double totalBankImbibed = 0.0;
    double totalSpringDischarged = 0.0;
    double totalSpringPrecipitated = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < 4U; ++stepIndex) {
        const StratifiedDaytimeStepReport report =
            advanceStratifiedDaytimeCouplingStep(volume, catalog, &flowFixture.target, parameters);
        if (!report.stepAccepted) {
            std::printf("porousSurfaceCoupling FAIL: step %u rejected (relErr=%.3e)\n", stepIndex,
                        report.maximumRelativeMassError);
            return false;
        }
        worstMassError =
            std::max({worstMassError, report.maximumRelativeMassError, report.maximumSubstepRelativeMassError});
        totalSurfaceInfiltrated += report.infiltratedSurfaceFlowFluidMassKilograms;
        totalBankImbibed += report.lateralBankImbibedFluidMassKilograms;
        totalSpringDischarged += report.springDischargedFluidMassKilograms;
        totalSpringPrecipitated += report.springMouthPrecipitatedSolidMassKilograms;
    }

    const double finalBankSaturation = getColumnSpans(volume, 0U, 0U)[1U].poreFluid.saturationFraction;
    const double finalChannelBedSaturation = getColumnSpans(volume, 1U, 0U)[1U].poreFluid.saturationFraction;
    const double finalOutcropCementation = getColumnSpans(volume, 3U, 0U)[1U].cementationFraction;
    const double valleySpringDepth =
        flowFixture.state.cells[4U].mobileDepthMeters + flowFixture.state.cells[5U].mobileDepthMeters;
    const double valleySpringSolute = flowFixture.solutes[4U][0U] + flowFixture.solutes[5U][0U];

    if (!(worstMassError < 1.0e-11 && totalSurfaceInfiltrated > 1.0 && totalBankImbibed > 0.1 &&
          totalSpringDischarged > 0.5 && totalSpringPrecipitated > 1.0e-4 &&
          finalBankSaturation > initialBankSaturation + 0.01 &&
          finalChannelBedSaturation > initialChannelBedSaturation + 0.05 &&
          finalOutcropCementation > initialOutcropCementation && valleySpringDepth > 1.0e-3 &&
          valleySpringSolute > 1.0e-4)) {
        std::printf("porousSurfaceCoupling FAIL: err=%.3e surfInf=%.3f bankImb=%.3f spring=%.3f precip=%.4e "
                    "bankS=%.4f->%.4f bedS=%.4f->%.4f cem=%.4f->%.4f valDepth=%.4f valSol=%.4e\n",
                    worstMassError, totalSurfaceInfiltrated, totalBankImbibed, totalSpringDischarged,
                    totalSpringPrecipitated, initialBankSaturation, finalBankSaturation, initialChannelBedSaturation,
                    finalChannelBedSaturation, initialOutcropCementation, finalOutcropCementation, valleySpringDepth,
                    valleySpringSolute);
        return false;
    }
    return true;
}

bool verifyFractureMeltSolidificationAndLocalPatchBinding() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    // Hot silicate melt intruding fractured crystalline rock at an exposed cliff face cools into solid cement.
    std::vector<std::vector<StratifiedColumnSpan>> columns(2U);
    columns[0U] = {makeStratifiedColumnSpan(0.0, 2.0, maficSilicateEndMemberSolidRowIndex, 0.25, 0.20, 0.85, 1'420.0,
                                            silicateMeltCarrierFluidRowIndex, 0.96, zeroSolutes, catalog)};
    columns[1U] = {makeStratifiedColumnSpan(0.0, 0.5, maficSilicateEndMemberSolidRowIndex, 0.10, 0.80, 0.0, 293.15,
                                            aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog)};
    StratifiedMatterVolume meltVolume =
        buildStratifiedVolumeFromColumnSpans(2U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    StratifiedDaytimeStepParameters meltParameters{};
    meltParameters.stepDeltaSeconds = 60.0;
    meltParameters.enablePorousSurfaceCoupling = true;
    meltParameters.porousSurfaceCoupling.ambientAirTemperatureKelvin = 290.0;
    meltParameters.porousSurfaceCoupling.enableSpringMouthMeltSolidification = true;
    meltParameters.enableSubsurfaceContinuumStep = false;
    meltParameters.slopeInstability.enableSlopeInstability = false;

    const double initialDamage = getColumnSpans(meltVolume, 0U, 0U)[0U].brittleDamageFraction;
    const double initialCement = getColumnSpans(meltVolume, 0U, 0U)[0U].cementationFraction;
    const StratifiedDaytimeStepReport meltReport =
        advanceStratifiedDaytimeCouplingStep(meltVolume, catalog, nullptr, meltParameters);
    const double finalDamage = getColumnSpans(meltVolume, 0U, 0U)[0U].brittleDamageFraction;
    const double finalCement = getColumnSpans(meltVolume, 0U, 0U)[0U].cementationFraction;

    // Verify binding to a real LocalSurfaceFlowPatch (rows increasing South).
    surfaceFlowPatch::LocalSurfaceFlowPatch localPatch{};
    localPatch.gridSideCells = 4U;
    localPatch.cellSpacingMeters = 1.0;
    auto patchGraph = simulation::surfaceFlow::buildRegularGridSurfaceFlowGraph(4U, 4U, 1.0);
    localPatch.sharedGraph = std::make_shared<const simulation::surfaceFlow::SurfaceFlowGraph>(std::move(*patchGraph));
    localPatch.state.cells.resize(16U);
    localPatch.state.edgeUnitDischargesSquareMetersPerSecond.assign(localPatch.sharedGraph->edges.size(), 0.0);
    localPatch.cellSkinTemperaturesKelvin.assign(16U, 293.15);
    for (auto& cell : localPatch.state.cells) {
        cell.densityKilogramsPerCubicMeter = 1'000.0;
        cell.temperatureKelvin = 293.15;
    }

    std::vector<std::vector<StratifiedColumnSpan>> patchColumns(
        16U,
        {buildAqueousSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.28, 0.5, 0.05, zeroSolutes, catalog)});
    StratifiedMatterVolume patchVolume =
        buildStratifiedVolumeFromColumnSpans(4U, 4U, 1.0, -2.0, -2.0, 0.0, std::move(patchColumns), catalog);
    CoupledSurfaceFlowTarget patchTarget =
        makeCoupledSurfaceFlowTargetFromPatch(localPatch, aqueousCarrierFluidRowIndex);
    // North-most row in volume (northIndex = 3) maps to row 0 (northernmost) in LocalSurfaceFlowPatch!
    const auto northMapped = mapStratifiedColumnToSurfaceFlowCellIndex(patchVolume, 2U, 3U, patchTarget);
    const auto southMapped = mapStratifiedColumnToSurfaceFlowCellIndex(patchVolume, 2U, 0U, patchTarget);

    if (!(meltReport.stepAccepted && meltReport.maximumRelativeMassError < 1.0e-11 &&
          meltReport.springMouthSolidifiedFluidMassKilograms > 1.0 && finalCement > initialCement &&
          finalDamage < initialDamage && northMapped.has_value() && *northMapped == 2U && southMapped.has_value() &&
          *southMapped == 14U)) {
        std::printf("porousSurfaceCoupling FAIL: meltSolid=%.3f err=%.3e dam=%.3f->%.3f cem=%.3f->%.3f\n",
                    meltReport.springMouthSolidifiedFluidMassKilograms, meltReport.maximumRelativeMassError,
                    initialDamage, finalDamage, initialCement, finalCement);
        return false;
    }
    return true;
}

bool verifyShrinkingChunkBankImbibitionWorkspaceSafety() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const std::vector<StratifiedColumnSpan> bankSpans{
        buildAqueousSpan(0.0, 2.0, fineArgillaceousEndMemberSolidRowIndex, 0.16, 0.6, 0.08, zeroSolutes, catalog),
        buildAqueousSpan(2.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.4, 0.05, zeroSolutes, catalog),
    };
    const std::vector<StratifiedColumnSpan> channelSpans{
        buildAqueousSpan(0.0, 2.5, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.4, 0.15, zeroSolutes, catalog)};
    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 60.0;
    parameters.enablePorousSurfaceCoupling = true;
    parameters.enableSubsurfaceContinuumStep = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    const auto runBankImbibitionStep = [&](std::uint32_t eastCount, std::uint32_t northCount) {
        std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(eastCount) * northCount,
                                                               channelSpans);
        for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
            columns[static_cast<std::size_t>(northIndex) * eastCount] = bankSpans;
        }
        StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0,
                                                                             std::move(columns), catalog);
        auto flowFixture = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);
        for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
            flowFixture.state.cells[static_cast<std::size_t>(northIndex) * eastCount + 1U].mobileDepthMeters = 1.2;
        }
        return advanceStratifiedDaytimeCouplingStep(volume, catalog, &flowFixture.target, parameters);
    };
    // Run >256 columns (2 chunks) then immediately shrink to 6x1 (1 chunk) on the same thread to catch stale chunks.
    const StratifiedDaytimeStepReport largeReport = runBankImbibitionStep(32U, 16U);
    const StratifiedDaytimeStepReport smallReport = runBankImbibitionStep(6U, 1U);
    if (!(largeReport.stepAccepted && smallReport.stepAccepted &&
          largeReport.lateralBankImbibedFluidMassKilograms > 1.0 &&
          smallReport.lateralBankImbibedFluidMassKilograms > 0.05 && largeReport.maximumRelativeMassError < 1.0e-11 &&
          smallReport.maximumRelativeMassError < 1.0e-11)) {
        std::printf("porousSurfaceCoupling FAIL: shrinkChunk accepted=%d/%d err=%.3e/%.3e bank=%.3f/%.3f\n",
                    largeReport.stepAccepted ? 1 : 0, smallReport.stepAccepted ? 1 : 0,
                    largeReport.maximumRelativeMassError, smallReport.maximumRelativeMassError,
                    largeReport.lateralBankImbibedFluidMassKilograms, smallReport.lateralBankImbibedFluidMassKilograms);
        return false;
    }
    return true;
}

} // namespace

bool checkPorousSurfaceFlowCouplingTests() {
    return verifyShrinkingChunkBankImbibitionWorkspaceSafety() &&
           verifyBidirectionalInfiltrationAquiferAndSpringClosure() &&
           verifyFractureMeltSolidificationAndLocalPatchBinding();
}

} // namespace derivean::engine::test
