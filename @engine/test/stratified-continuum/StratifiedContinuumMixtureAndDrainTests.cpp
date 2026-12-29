#include "stratified-continuum/StratifiedContinuumTests.hpp"
#include "stratified-continuum/StratifiedSpanBitwiseCompare.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;

bool verifyContinuousSevenConstituentMixtureSmoothness() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    // P2-3: sweep iron-oxide & soluble fractions across 0.0 -> 0.50 (crossing every legacy threshold) at two
    // resolutions (0.01 and 0.001) and assert true Lipschitz C^0 continuity with zero discrete jumps.
    for (const std::size_t sweptEndMember :
         {ironOxideEndMemberSolidRowIndex, carbonateCrystallineEndMemberSolidRowIndex,
          evaporiteCrystallineEndMemberSolidRowIndex}) {
        const auto measureMaxDeltas = [&](int stepCount) {
            std::array<double, 5U> maxDeltas{};
            SolidMatrixPropertyRow previousRow{};
            double previousLogPermeability = 0.0;
            for (int stepIndex = 0; stepIndex <= stepCount; ++stepIndex) {
                const double sweptFraction = 0.50 * static_cast<double>(stepIndex) / static_cast<double>(stepCount);
                ConstituentMassFractionArray fractions{};
                fractions[coarseSiliciclasticEndMemberSolidRowIndex] = 1.0 - sweptFraction;
                fractions[sweptEndMember] = sweptFraction;
                const SolidMatrixPropertyRow currentRow = evaluateEffectiveSolidMatrixRowForFractions(
                    fractions, coarseSiliciclasticEndMemberSolidRowIndex, catalog);
                StratifiedColumnSpan probeSpan{};
                probeSpan.constituentSolidMassFractions = fractions;
                probeSpan.porosityFraction = 0.20F;
                probeSpan.brittleDamageFraction = 0.15F;
                const double currentLogPermeability = std::log(
                    std::max(computeSpanTotalIntrinsicPermeabilitySquareMeters(probeSpan, currentRow), 1.0e-30));
                if (stepIndex > 0) {
                    maxDeltas[0U] =
                        std::max(maxDeltas[0U], std::abs(currentRow.solidGrainDensityKilogramsPerCubicMeter -
                                                         previousRow.solidGrainDensityKilogramsPerCubicMeter));
                    maxDeltas[1U] = std::max(maxDeltas[1U], std::abs(currentRow.cementedTensileStrengthMegapascals -
                                                                     previousRow.cementedTensileStrengthMegapascals));
                    maxDeltas[2U] =
                        std::max(maxDeltas[2U], std::max({std::abs(currentRow.dryDiffuseAlbedoRedGreenBlue[0U] -
                                                                   previousRow.dryDiffuseAlbedoRedGreenBlue[0U]),
                                                          std::abs(currentRow.dryDiffuseAlbedoRedGreenBlue[1U] -
                                                                   previousRow.dryDiffuseAlbedoRedGreenBlue[1U]),
                                                          std::abs(currentRow.dryDiffuseAlbedoRedGreenBlue[2U] -
                                                                   previousRow.dryDiffuseAlbedoRedGreenBlue[2U])}));
                    maxDeltas[3U] = std::max(maxDeltas[3U], std::abs(currentRow.solubleSolidMassFraction -
                                                                     previousRow.solubleSolidMassFraction));
                    maxDeltas[4U] = std::max(maxDeltas[4U], std::abs(currentLogPermeability - previousLogPermeability));
                }
                previousRow = currentRow;
                previousLogPermeability = currentLogPermeability;
            }
            return maxDeltas;
        };
        const auto coarseDeltas = measureMaxDeltas(50);
        const auto fineDeltas = measureMaxDeltas(500);
        for (std::size_t metricIndex = 0U; metricIndex < coarseDeltas.size(); ++metricIndex) {
            if (coarseDeltas[metricIndex] > 1.0e-12 && !(fineDeltas[metricIndex] < 0.20 * coarseDeltas[metricIndex])) {
                std::printf(
                    "stratifiedContinuum FAIL: P2-3 discontinuity member=%zu metric=%zu coarse=%.4e fine=%.4e\n",
                    sweptEndMember, metricIndex, coarseDeltas[metricIndex], fineDeltas[metricIndex]);
                return false;
            }
        }
    }
    return true;
}

bool verifyCanonicalizationDrainAccounting() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> solutes{0.8, 0.3, 0.1, 0.5};
    std::vector<std::vector<StratifiedColumnSpan>> overlappingColumns(16U);
    double initialSolid = 0.0;
    double initialFluid = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> initialSolutes{};
    for (auto& column : overlappingColumns) {
        const StratifiedColumnSpan lower =
            makeStratifiedColumnSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.60, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.90, solutes, catalog);
        const StratifiedColumnSpan overlappingUpper =
            makeStratifiedColumnSpan(1.5, 3.0, fineArgillaceousEndMemberSolidRowIndex, 0.08, 0.70, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.95, solutes, catalog);
        StratifiedColumnSpan detachedSliver =
            makeStratifiedColumnSpan(6.0, 6.0005, ironOxideEndMemberSolidRowIndex, 0.20, 0.50, 0.0, 293.15,
                                     aqueousCarrierFluidRowIndex, 0.80, solutes, catalog);
        detachedSliver.topElevationMeters = 6.0005;
        column = {lower, overlappingUpper, detachedSliver};
        for (const StratifiedColumnSpan& span : column) {
            initialSolid += span.solidMassKilogramsPerSquareMeter;
            initialFluid += span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
            for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
                initialSolutes[species] += span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[species];
            }
        }
    }

    core::WorkQueue singleQueue{1U};
    core::WorkQueue quadQueue{4U};
    StratifiedVolumeBoundaryFluxes drainedSingle{};
    StratifiedVolumeBoundaryFluxes drainedQuad{};
    const StratifiedMatterVolume volumeSingle = buildStratifiedVolumeFromColumnSpans(
        4U, 4U, 1.0, 0.0, 0.0, 0.0, overlappingColumns, catalog, &singleQueue, &drainedSingle);
    const StratifiedMatterVolume volumeQuad = buildStratifiedVolumeFromColumnSpans(
        4U, 4U, 1.0, 0.0, 0.0, 0.0, overlappingColumns, catalog, &quadQueue, &drainedQuad);

    double finalSolid = 0.0;
    double finalFluid = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> finalSolutes{};
    for (const StratifiedColumnSpan& span : volumeSingle.spans) {
        finalSolid += span.solidMassKilogramsPerSquareMeter;
        finalFluid += span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
        for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
            finalSolutes[species] += span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[species];
        }
    }
    const double solidError =
        std::abs((finalSolid + drainedSingle.weatheredExportSolidMassKilograms) - initialSolid) / initialSolid;
    const double fluidError =
        std::abs((finalFluid + drainedSingle.seepageOutflowCarrierFluidMassKilograms) - initialFluid) / initialFluid;
    double maximumSoluteError = 0.0;
    for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
        maximumSoluteError =
            std::max(maximumSoluteError,
                     std::abs((finalSolutes[species] + drainedSingle.seepageOutflowSoluteMassKilograms[species]) -
                              initialSolutes[species]) /
                         std::max(initialSolutes[species], 1.0e-9));
    }
    if (!(drainedSingle.weatheredExportSolidMassKilograms > 0.0 &&
          drainedSingle.seepageOutflowCarrierFluidMassKilograms > 0.0 && solidError < 1.0e-12 && fluidError < 1.0e-12 &&
          maximumSoluteError < 1.0e-12 && areStratifiedVolumeSpansBitwiseIdentical(volumeSingle, volumeQuad) &&
          std::bit_cast<std::uint64_t>(drainedSingle.weatheredExportSolidMassKilograms) ==
              std::bit_cast<std::uint64_t>(drainedQuad.weatheredExportSolidMassKilograms))) {
        std::printf("stratifiedContinuum FAIL: P2-4 drain accounting (solidErr=%.3e fluidErr=%.3e solErr=%.3e)\n",
                    solidError, fluidError, maximumSoluteError);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumMixtureAndDrain() {
    return verifyContinuousSevenConstituentMixtureSmoothness() && verifyCanonicalizationDrainAccounting();
}

} // namespace derivean::engine::test
