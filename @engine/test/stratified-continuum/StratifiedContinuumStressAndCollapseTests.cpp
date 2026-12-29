#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::stratifiedContinuum;

bool verifyBruthansNaturalArchEmergence() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex].baselineRecessionRateMetersPerSecond = 8.0e-4;
    catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex].stressLockingScaleMegapascals = 0.08;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    constexpr std::uint32_t eastCount = 9U;
    constexpr std::uint32_t northCount = 3U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(eastCount * northCount);
    for (std::uint32_t northIndex = 0U; northIndex < northCount; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < eastCount; ++eastIndex) {
            auto& column = columns[northIndex * eastCount + eastIndex];
            const bool isBasalOpening = (eastIndex >= 2U && eastIndex <= 6U);
            const std::uint32_t startLayer = isBasalOpening ? 1U : 0U;
            for (std::uint32_t layerIndex = startLayer; layerIndex < 8U; ++layerIndex) {
                const double bottomMeters = static_cast<double>(layerIndex);
                const std::uint32_t materialRow =
                    (layerIndex == 7U) ? ironOxideEndMemberSolidRowIndex : coarseSiliciclasticEndMemberSolidRowIndex;
                const double cementation = (layerIndex == 7U) ? 0.90 : 0.25;
                column.push_back(makeStratifiedColumnSpan(bottomMeters, bottomMeters + 1.0, materialRow, 0.22,
                                                          cementation, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.20,
                                                          zeroSolutes, catalog));
            }
        }
    }

    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(eastCount, northCount, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
    StratifiedEvolutionParameters parameters{};
    parameters.stepDeltaSeconds = 1'200.0;
    parameters.enablePercolationAndImbibition = false;
    parameters.enablePoreFluidSolidification = false;
    parameters.enableReactiveMineralTransfer = false;
    parameters.enableStressControlledWeathering = true;
    parameters.enableOverhangCollapse = false;
    parameters.weatheredGrainExportFraction = 0.0;

    const auto initialSummaries = evaluateStratifiedStressField(volume, catalog, parameters);
    const std::size_t abutmentColumn = 1U * eastCount + 1U;
    const std::size_t midspanColumn = 1U * eastCount + 4U;
    const double abutmentStress = volume.spans[volume.columnSpanOffsets[abutmentColumn]].compressiveStressMegapascals;
    const double standaloneOverburden =
        (8.0 * 2'650.0 * (1.0 - 0.22) * catalog.surfaceGravityMetersPerSecondSquared) / pascalsPerMegapascal;
    const double midspanLowerStress =
        volume.spans[volume.columnSpanOffsets[midspanColumn]].compressiveStressMegapascals;
    const double midspanUpperArchStress =
        volume.spans[volume.columnSpanOffsets[midspanColumn + 1U] - 1U].compressiveStressMegapascals;
    if (!(initialSummaries.size() == volume.spans.size() && abutmentStress > standaloneOverburden * 1.15 &&
          midspanUpperArchStress > midspanLowerStress * 2.0)) {
        std::printf("stratifiedContinuum FAIL: arch stress abutment=%.4f lower=%.4f upper=%.4f\n", abutmentStress,
                    midspanLowerStress, midspanUpperArchStress);
        return false;
    }

    double worstMassError = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < 4U; ++stepIndex) {
        const StratifiedEvolutionStepReport report = advanceStratifiedContinuumStep(volume, catalog, parameters);
        if (!report.stepAccepted) {
            return false;
        }
        worstMassError = std::max(worstMassError, report.maximumRelativeMassError);
    }

    const auto haunchSpans = getColumnSpans(volume, 2U, 1U);
    const auto crownSpans = getColumnSpans(volume, 4U, 1U);
    return haunchSpans.size() >= 2U && crownSpans.size() >= 2U &&
           std::abs(crownSpans[0U].bottomElevationMeters) < 1.0e-9 &&
           crownSpans[0U].topElevationMeters < crownSpans[1U].bottomElevationMeters &&
           crownSpans[1U].bottomElevationMeters > haunchSpans[1U].bottomElevationMeters + 0.10 &&
           crownSpans.back().topElevationMeters <= 8.0 + 1.0e-9 && crownSpans.back().topElevationMeters > 7.5 &&
           worstMassError < 1.0e-12;
}

bool verifyAnalyticalCriticalSpanCollapse() {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    SolidMatrixPropertyRow& row = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
    row.uncementedTensileStrengthMegapascals = 0.0;
    row.cementedTensileStrengthMegapascals = 1.0;
    row.shearToTensileStrengthRatio = 10.0;

    constexpr double thicknessMeters = 2.0;
    constexpr double porosity = 0.20;
    constexpr double cementation = 0.50;
    const double bulkDensity = row.solidGrainDensityKilogramsPerCubicMeter * (1.0 - porosity);
    const double criticalCantileverMeters = computeAnalyticalCriticalCantileverLengthMeters(
        thicknessMeters, 0.50, bulkDensity, catalog.surfaceGravityMetersPerSecondSquared);
    const double criticalBridgeMeters = computeAnalyticalCriticalFlatBridgeSpanMeters(
        thicknessMeters, 0.50, bulkDensity, catalog.surfaceGravityMetersPerSecondSquared);
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    auto runBeamCase = [&](std::uint32_t spanColumns, bool supportBothSides, std::uint64_t& collapsedOut,
                           double& massErrorOut) {
        const std::uint32_t totalEast = spanColumns + 2U;
        std::vector<std::vector<StratifiedColumnSpan>> columns(totalEast);
        columns[0U].push_back(makeStratifiedColumnSpan(0.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, porosity,
                                                       cementation, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                                       zeroSolutes, catalog));
        if (supportBothSides) {
            columns[totalEast - 1U].push_back(
                makeStratifiedColumnSpan(0.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, porosity, cementation,
                                         0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
        }
        for (std::uint32_t eastIndex = 1U; eastIndex <= spanColumns; ++eastIndex) {
            columns[eastIndex].push_back(
                makeStratifiedColumnSpan(0.0, 1.0, coarseSiliciclasticEndMemberSolidRowIndex, porosity, cementation,
                                         0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
            columns[eastIndex].push_back(makeStratifiedColumnSpan(
                4.0, 4.0 + thicknessMeters, coarseSiliciclasticEndMemberSolidRowIndex, porosity, cementation, 0.0,
                293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
        }
        StratifiedMatterVolume volume =
            buildStratifiedVolumeFromColumnSpans(totalEast, 1U, 1.0, 0.0, 0.0, 0.0, std::move(columns), catalog);
        StratifiedEvolutionParameters parameters{};
        parameters.enablePercolationAndImbibition = false;
        parameters.enablePoreFluidSolidification = false;
        parameters.enableReactiveMineralTransfer = false;
        parameters.enableStressControlledWeathering = false;
        parameters.enableOverhangCollapse = true;
        const StratifiedEvolutionStepReport report = advanceStratifiedContinuumStep(volume, catalog, parameters);
        collapsedOut = report.collapsedSpanCount;
        massErrorOut = report.maximumRelativeMassError;
        const auto checkSpans = getColumnSpans(volume, 1U, 0U);
        return report.stepAccepted &&
               (collapsedOut == 0U ||
                (checkSpans.size() == 2U &&
                 std::abs(static_cast<double>(checkSpans[1U].porosityFraction) - defaultTalusPorosityFraction) <
                     1.0e-6 &&
                 checkSpans[1U].cementationFraction == 0.0 && checkSpans[1U].brittleDamageFraction == 1.0));
    };

    const auto safeCantilever = static_cast<std::uint32_t>(std::floor(criticalCantileverMeters));
    const auto failingCantilever = static_cast<std::uint32_t>(std::ceil(criticalCantileverMeters)) + 1U;
    std::uint64_t safeCantileverCollapsed = 0U;
    std::uint64_t failingCantileverCollapsed = 0U;
    double safeCantileverError = 1.0;
    double failingCantileverError = 1.0;
    if (!(runBeamCase(safeCantilever, false, safeCantileverCollapsed, safeCantileverError) &&
          runBeamCase(failingCantilever, false, failingCantileverCollapsed, failingCantileverError) &&
          safeCantileverCollapsed == 0U && failingCantileverCollapsed == failingCantilever &&
          failingCantileverError < 1.0e-12)) {
        return false;
    }

    const auto safeBridge = static_cast<std::uint32_t>(std::floor(criticalBridgeMeters));
    const auto failingBridge = static_cast<std::uint32_t>(std::ceil(criticalBridgeMeters)) + 1U;
    std::uint64_t safeBridgeCollapsed = 0U;
    std::uint64_t failingBridgeCollapsed = 0U;
    double safeBridgeError = 1.0;
    double failingBridgeError = 1.0;
    return runBeamCase(safeBridge, true, safeBridgeCollapsed, safeBridgeError) &&
           runBeamCase(failingBridge, true, failingBridgeCollapsed, failingBridgeError) && safeBridgeCollapsed == 0U &&
           failingBridgeCollapsed == failingBridge && failingBridgeError < 1.0e-12;
}

} // namespace

bool checkStratifiedContinuumStressAndCollapse() {
    return verifyBruthansNaturalArchEmergence() && verifyAnalyticalCriticalSpanCollapse();
}

} // namespace derivean::engine::test
