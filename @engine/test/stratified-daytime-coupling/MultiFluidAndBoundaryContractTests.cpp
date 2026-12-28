#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/VerifyCoupledDaytimeConservation.hpp"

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

bool verifyMultiFluidBolideAndTransmutationRejection() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> aqueousSolutes{0.40, 0.15, 0.05, 0.25};
    const std::array<double, maximumReactiveSoluteSpeciesCount> meltSolutes{0.05, 0.02, 0.01, 0.10};

    // (a) Multi-fluid bolide impact: aqueous upper aquifer (row 0) over hot silicate-melt basement (row 1).
    constexpr std::uint32_t side = 20U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    for (std::size_t columnIndex = 0U; columnIndex < columns.size(); ++columnIndex) {
        columns[columnIndex] = {
            makeStratifiedColumnSpan(0.0, 5.0, fracturedCrystallineSolidRowIndex, 0.28, 0.75, 0.0, 1'350.0,
                                     silicateMeltCarrierFluidRowIndex, 0.90, meltSolutes, catalog),
            makeStratifiedColumnSpan(5.0, 9.0, permeableGranularSolidRowIndex, 0.34, 0.15, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.85, aqueousSolutes, catalog),
        };
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);

    StratifiedDaytimeStepParameters impactParameters{};
    impactParameters.stepDeltaSeconds = 1.0;
    impactParameters.enablePorousSurfaceCoupling = false;
    impactParameters.enableSubsurfaceContinuumStep = false;
    impactParameters.slopeInstability.enableSlopeInstability = false;
    impactParameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 10.0,
        .impactCenterNorthMeters = 10.0,
        .transientCavityRadiusMeters = 4.5,
        .transientCavityDepthMeters = 7.5,
        .ejectaRimOuterRadiusMultiplier = 2.2,
        .escapedEjectaFraction = 0.15,
    });
    const StratifiedDaytimeStepReport impactReport =
        advanceStratifiedDaytimeCouplingStep(volume, catalog, nullptr, impactParameters);

    const double waterBefore =
        impactReport.inventoryBefore.totalCoupledFluidMassByRowKilograms[aqueousCarrierFluidRowIndex];
    const double waterAfter =
        impactReport.inventoryAfter.totalCoupledFluidMassByRowKilograms[aqueousCarrierFluidRowIndex];
    const double waterOut =
        impactReport.stepBoundaryFluxes.impactorEscapeFluidMassByRowKilograms[aqueousCarrierFluidRowIndex] +
        impactReport.stepBoundaryFluxes.externalSeepageOutflowFluidMassByRowKilograms[aqueousCarrierFluidRowIndex];
    const double meltBefore =
        impactReport.inventoryBefore.totalCoupledFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex];
    const double meltAfter =
        impactReport.inventoryAfter.totalCoupledFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex];
    const double meltOut =
        impactReport.stepBoundaryFluxes.impactorEscapeFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex] +
        impactReport.stepBoundaryFluxes.externalSeepageOutflowFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex];

    const double waterRelativeError = std::abs((waterAfter - waterBefore) + waterOut) / std::max(waterBefore, 1.0);
    const double meltRelativeError = std::abs((meltAfter - meltBefore) + meltOut) / std::max(meltBefore, 1.0);

    // (b) Multi-fluid landslide: wet aqueous layer sliding above dipping silicate-melt horizon.
    constexpr std::uint32_t slideEast = 10U;
    constexpr std::uint32_t slideNorth = 4U;
    std::vector<std::vector<StratifiedColumnSpan>> slideColumns(slideEast * slideNorth);
    for (std::uint32_t northIndex = 0U; northIndex < slideNorth; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < slideEast; ++eastIndex) {
            auto& column = slideColumns[northIndex * slideEast + eastIndex];
            const double sealTop = (eastIndex <= 4U) ? (1.0 + 0.50 * static_cast<double>(5U - eastIndex)) : 1.0;
            column.push_back(makeStratifiedColumnSpan(0.0, sealTop, lowPermeabilitySealSolidRowIndex, 0.16, 0.85, 0.0,
                                                      293.15, aqueousCarrierFluidRowIndex, 0.10, aqueousSolutes,
                                                      catalog));
            if (eastIndex <= 4U) {
                column.push_back(makeStratifiedColumnSpan(sealTop, sealTop + 1.0, permeableGranularSolidRowIndex, 0.30,
                                                          0.0, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.94,
                                                          aqueousSolutes, catalog));
                column.push_back(makeStratifiedColumnSpan(sealTop + 1.0, sealTop + 1.8, permeableGranularSolidRowIndex,
                                                          0.25, 0.0, 0.0, 1'350.0, silicateMeltCarrierFluidRowIndex,
                                                          0.40, meltSolutes, catalog));
            }
        }
    }
    StratifiedMatterVolume slideVolume = buildStratifiedVolumeFromColumnSpans(slideEast, slideNorth, 1.0, 0.0, 0.0, 0.0,
                                                                              std::move(slideColumns), catalog);
    StratifiedDaytimeStepParameters slideParameters{};
    slideParameters.stepDeltaSeconds = 1.0;
    slideParameters.enablePorousSurfaceCoupling = false;
    slideParameters.enableSubsurfaceContinuumStep = false;
    slideParameters.slopeInstability.enableSlopeInstability = true;
    const StratifiedDaytimeStepReport slideReport =
        advanceStratifiedDaytimeCouplingStep(slideVolume, catalog, nullptr, slideParameters);

    // (c) Fault-injection test: relabeling 100 kg from fluid row 0 to row 1 must be rejected!
    CoupledDaytimeMassInventory faultBefore = impactReport.inventoryBefore;
    CoupledDaytimeMassInventory faultAfter = impactReport.inventoryBefore;
    faultAfter.stratifiedCarrierFluidMassByRowKilograms[aqueousCarrierFluidRowIndex] -= 100.0;
    faultAfter.stratifiedCarrierFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex] += 100.0;
    faultAfter.totalCoupledFluidMassByRowKilograms[aqueousCarrierFluidRowIndex] -= 100.0;
    faultAfter.totalCoupledFluidMassByRowKilograms[silicateMeltCarrierFluidRowIndex] += 100.0;
    double faultRelativeError = 0.0;
    double faultTotalResidual = 0.0;
    const bool faultAccepted = verifyCoupledDaytimeMassConservation(
        faultBefore, faultAfter, CoupledDaytimeBoundaryFluxes{}, CoupledDaytimePhaseTransfers{}, 1.0e-11,
        faultRelativeError, faultTotalResidual);

    if (!(impactReport.stepAccepted && impactReport.maximumRelativeMassError < 1.0e-11 &&
          waterRelativeError < 1.0e-11 && meltRelativeError < 1.0e-11 && waterOut > 1.0e3 && meltOut > 1.0e3 &&
          slideReport.stepAccepted && slideReport.landslideDetachedColumnCount >= 12U &&
          slideReport.maximumRelativeMassError < 1.0e-11 && !faultAccepted && faultRelativeError > 1.0e-4)) {
        std::printf(
            "multiFluidConservation FAIL: impactAcc=%d err=%.3e waterErr=%.3e meltErr=%.3e slideAcc=%d slideDet=%llu "
            "faultAcc=%d faultErr=%.3e\n",
            impactReport.stepAccepted ? 1 : 0, impactReport.maximumRelativeMassError, waterRelativeError,
            meltRelativeError, slideReport.stepAccepted ? 1 : 0,
            static_cast<unsigned long long>(slideReport.landslideDetachedColumnCount), faultAccepted ? 1 : 0,
            faultRelativeError);
        return false;
    }
    return true;
}

bool verifyOpenBoundarySurfaceFlowSoluteExport() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    constexpr std::uint32_t eastCount = 8U;
    constexpr std::uint32_t northCount = 1U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount * northCount);
    for (std::uint32_t eastIndex = 0U; eastIndex < eastCount; ++eastIndex) {
        const double bedElevation = 2.0 - 0.10 * static_cast<double>(eastIndex);
        columns[eastIndex] = {makeStratifiedColumnSpan(0.0, bedElevation, lowPermeabilitySealSolidRowIndex, 0.12, 0.90,
                                                       0.0, 293.15, aqueousCarrierFluidRowIndex, 0.10, {}, catalog)};
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    auto flowFixture = daytimeCouplingFixture::buildAlignedAqueousFlowFixture(volume);
    const std::array<double, maximumReactiveSoluteSpeciesCount> initialSoluteDensity{0.50, 0.25, 0.10, 0.35};
    for (std::size_t cellIndex = 0U; cellIndex < flowFixture.state.cells.size(); ++cellIndex) {
        flowFixture.state.cells[cellIndex].mobileDepthMeters = 0.45;
        flowFixture.solutes[cellIndex] = initialSoluteDensity;
    }
    auto& outletCell = flowFixture.state.cells[eastCount - 1U];
    outletCell.boundaryRelaxationRatePerSecond = 8.0;
    outletCell.boundaryPrescribedHeadMeters = outletCell.bedElevationMeters - 0.50;

    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 4.0;
    parameters.enablePorousSurfaceCoupling = false;
    parameters.enableSubsurfaceContinuumStep = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    parameters.advanceCoupledSurfaceFlow = true;
    parameters.surfaceFlowSubstepCount = 8U;

    std::array<double, maximumReactiveSoluteSpeciesCount> cumulativeBoundarySolute{};
    double worstError = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < 6U; ++stepIndex) {
        const auto report = advanceStratifiedDaytimeCouplingStep(volume, catalog, &flowFixture.target, parameters);
        if (!report.stepAccepted) {
            std::printf("openBoundarySolute FAIL: step %u rejected (err=%.3e)\n", stepIndex,
                        report.maximumRelativeMassError);
            return false;
        }
        worstError = std::max({worstError, report.maximumRelativeMassError, report.maximumSubstepRelativeMassError});
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            cumulativeBoundarySolute[speciesIndex] +=
                report.stepBoundaryFluxes.surfaceFlowOpenBoundarySoluteMassKilograms[speciesIndex];
        }
    }

    const double remainingOutletDepth = flowFixture.state.cells[eastCount - 1U].mobileDepthMeters;
    const double remainingOutletSolute = flowFixture.solutes[eastCount - 1U][0U];
    const bool allSpeciesExported = cumulativeBoundarySolute[0U] < -1.0 && cumulativeBoundarySolute[1U] < -0.5 &&
                                    cumulativeBoundarySolute[2U] < -0.2 && cumulativeBoundarySolute[3U] < -0.7;
    if (!(allSpeciesExported && remainingOutletDepth < 0.02 && remainingOutletSolute < 0.05 && worstError < 1.0e-11)) {
        std::printf("openBoundarySolute FAIL: exported=%.3f outletDepth=%.4f outletSolute=%.4f err=%.3e\n",
                    cumulativeBoundarySolute[0U], remainingOutletDepth, remainingOutletSolute, worstError);
        return false;
    }
    return true;
}

bool verifyBorderCraterMeloshRimNormalization() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    constexpr std::uint32_t side = 24U;
    auto buildFlatTile = [&]() {
        std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
        for (auto& column : columns) {
            column = {makeStratifiedColumnSpan(0.0, 10.0, permeableGranularSolidRowIndex, 0.24, 0.45, 0.0, 293.15,
                                               aqueousCarrierFluidRowIndex, 0.20, {}, catalog)};
        }
        return buildStratifiedVolumeFromColumnSpans(side, side, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    };

    StratifiedMatterVolume interiorVolume = buildFlatTile();
    StratifiedMatterVolume borderVolume = buildFlatTile();
    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = 1.0;
    parameters.enablePorousSurfaceCoupling = false;
    parameters.enableSubsurfaceContinuumStep = false;
    parameters.slopeInstability.enableSlopeInstability = false;
    parameters.impactorExcavations.push_back(ImpactorExcavationSpecification{
        .impactCenterEastMeters = 12.5,
        .impactCenterNorthMeters = 12.5,
        .transientCavityRadiusMeters = 4.5,
        .transientCavityDepthMeters = 6.0,
        .ejectaRimOuterRadiusMultiplier = 2.2,
        .escapedEjectaFraction = 0.15,
    });
    const auto interiorReport = advanceStratifiedDaytimeCouplingStep(interiorVolume, catalog, nullptr, parameters);

    parameters.impactorExcavations[0U].impactCenterEastMeters = 0.5;
    parameters.impactorExcavations[0U].impactCenterNorthMeters = 12.5;
    const auto borderReport = advanceStratifiedDaytimeCouplingStep(borderVolume, catalog, nullptr, parameters);

    const double interiorRimRise = computeStratifiedColumnTopElevationMeters(interiorVolume, 12U * side + 18U) - 10.0;
    const double borderRimRise = computeStratifiedColumnTopElevationMeters(borderVolume, 12U * side + 6U) - 10.0;
    const double borderEscapeFraction = borderReport.stepBoundaryFluxes.impactorEscapeSolidMassKilograms /
                                        std::max(borderReport.impactorExcavatedSolidMassKilograms, 1.0);
    if (!(interiorReport.stepAccepted && borderReport.stepAccepted &&
          interiorReport.maximumRelativeMassError < 1.0e-11 && borderReport.maximumRelativeMassError < 1.0e-11 &&
          interiorRimRise > 0.20 && borderRimRise > 0.05 && borderRimRise <= interiorRimRise * 1.05 &&
          borderEscapeFraction > 0.45)) {
        std::printf("borderMelosh FAIL: interiorRise=%.3f borderRise=%.3f borderEscapeFrac=%.3f err=%.3e\n",
                    interiorRimRise, borderRimRise, borderEscapeFraction, borderReport.maximumRelativeMassError);
        return false;
    }
    return true;
}

} // namespace

bool checkMultiFluidAndBoundaryContractTests() {
    return verifyMultiFluidBolideAndTransmutationRejection() && verifyOpenBoundarySurfaceFlowSoluteExport() &&
           verifyBorderCraterMeloshRimNormalization();
}

} // namespace derivean::engine::test
