#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include <array>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

bool checkStratifiedContinuumReactions() {
    using namespace derivean::engine::stratifiedContinuum;
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();

    // 1. Pore-melt thermal solidification below solidus conserves exact mass, cuts porosity, and raises cementation.
    std::vector<std::vector<StratifiedColumnSpan>> meltColumns(1U);
    const std::array<double, maximumReactiveSoluteSpeciesCount> meltSolutes{0.0, 0.20, 0.05, 0.0};
    meltColumns[0U].push_back(makeStratifiedColumnSpan(0.0, 2.0, maficSilicateEndMemberSolidRowIndex, 0.22, 0.20, 0.85,
                                                       1'050.0, silicateMeltCarrierFluidRowIndex, 0.90, meltSolutes,
                                                       catalog));
    StratifiedMatterVolume meltVolume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(meltColumns), catalog);
    const double porosityBeforeFreeze = getColumnSpans(meltVolume, 0U, 0U)[0U].porosityFraction;
    const double cementBeforeFreeze = getColumnSpans(meltVolume, 0U, 0U)[0U].cementationFraction;
    const double damageBeforeFreeze = getColumnSpans(meltVolume, 0U, 0U)[0U].brittleDamageFraction;

    StratifiedEvolutionParameters freezeParameters{};
    freezeParameters.stepDeltaSeconds = 300.0;
    freezeParameters.percolationSubstepCount = 4U;
    freezeParameters.enableReactiveMineralTransfer = false;
    freezeParameters.enableStressControlledWeathering = false;
    freezeParameters.enableOverhangCollapse = false;
    freezeParameters.enableExposedFaceEvaporation = false;
    const StratifiedEvolutionStepReport freezeReport =
        advanceStratifiedContinuumStep(meltVolume, catalog, freezeParameters);
    const StratifiedColumnSpan& frozenSpan = getColumnSpans(meltVolume, 0U, 0U)[0U];
    if (!(freezeReport.stepAccepted && freezeReport.solidifiedCarrierFluidMassKilograms > 100.0 &&
          freezeReport.maximumRelativeMassError < 1.0e-12 && frozenSpan.porosityFraction < porosityBeforeFreeze &&
          frozenSpan.cementationFraction > cementBeforeFreeze &&
          frozenSpan.brittleDamageFraction < damageBeforeFreeze)) {
        std::printf("stratifiedContinuum FAIL: pore-melt solidification error=%.3e\n",
                    freezeReport.maximumRelativeMassError);
        return false;
    }

    // 2. Steefel & Lasaga (1994) undersaturated dissolution opening an explicit air void past percolation threshold.
    StratifiedContinuumMaterialCatalog fastDissolutionCatalog = catalog;
    fastDissolutionCatalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 600.0;
    fastDissolutionCatalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 1'000.0;
    fastDissolutionCatalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex]
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 2.0e-3;

    const std::array<double, maximumReactiveSoluteSpeciesCount> freshSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> dissolutionColumns(1U);
    dissolutionColumns[0U] = {
        makeStratifiedColumnSpan(0.0, 2.0, maficSilicateEndMemberSolidRowIndex, 0.08, 0.90, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.50, freshSolutes, fastDissolutionCatalog),
        makeStratifiedColumnSpan(2.0, 4.0, carbonateCrystallineEndMemberSolidRowIndex, 0.70, 0.40, 0.10, 293.15,
                                 aqueousCarrierFluidRowIndex, 1.0, freshSolutes, fastDissolutionCatalog),
        makeStratifiedColumnSpan(4.0, 6.0, ironOxideEndMemberSolidRowIndex, 0.10, 0.95, 0.0, 293.15,
                                 aqueousCarrierFluidRowIndex, 0.10, freshSolutes, fastDissolutionCatalog),
    };
    StratifiedMatterVolume dissolutionVolume = buildStratifiedVolumeFromColumnSpans(
        1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(dissolutionColumns), fastDissolutionCatalog);

    StratifiedEvolutionParameters dissolveParameters{};
    dissolveParameters.stepDeltaSeconds = 4'000.0;
    dissolveParameters.enablePercolationAndImbibition = false;
    dissolveParameters.enablePoreFluidSolidification = false;
    dissolveParameters.enableReactiveMineralTransfer = true;
    dissolveParameters.enableStressControlledWeathering = false;
    dissolveParameters.enableOverhangCollapse = false;
    const StratifiedEvolutionStepReport dissolveReport =
        advanceStratifiedContinuumStep(dissolutionVolume, fastDissolutionCatalog, dissolveParameters);
    if (!(dissolveReport.stepAccepted && dissolveReport.openedVoidSpanCount >= 1U &&
          dissolveReport.inventoryAfter.totalAirGapCount >= 1U &&
          dissolveReport.netDissolvedSolidMassKilograms > 100.0 && dissolveReport.maximumRelativeMassError < 1.0e-12)) {
        std::printf("stratifiedContinuum FAIL: dissolution void opened=%llu gaps=%llu error=%.3e\n",
                    static_cast<unsigned long long>(dissolveReport.openedVoidSpanCount),
                    static_cast<unsigned long long>(dissolveReport.inventoryAfter.totalAirGapCount),
                    dissolveReport.maximumRelativeMassError);
        return false;
    }

    // 3. Supersaturated evaporative precipitation & cementation reducing porosity and raising tensile strength.
    StratifiedContinuumMaterialCatalog cementCatalog = catalog;
    cementCatalog.carrierFluidRows[aqueousCarrierFluidRowIndex].evaporationRateMetersPerSecond = 2.0e-4;
    cementCatalog.reactiveSoluteSpeciesRows[ferricOxideSpeciesRowIndex]
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 2.0e-4;
    const std::array<double, maximumReactiveSoluteSpeciesCount> supersaturatedSolutes{0.40, 0.80, 120.0, 10.0};
    std::vector<std::vector<StratifiedColumnSpan>> cementColumns(1U);
    cementColumns[0U].push_back(makeStratifiedColumnSpan(0.0, 1.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.32,
                                                         0.15, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.85,
                                                         supersaturatedSolutes, cementCatalog));
    StratifiedMatterVolume cementVolume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(cementColumns), cementCatalog);
    const double initialPorosity = getColumnSpans(cementVolume, 0U, 0U)[0U].porosityFraction;
    const double initialStrength = getColumnSpans(cementVolume, 0U, 0U)[0U].effectiveTensileStrengthMegapascals;

    StratifiedEvolutionParameters cementParameters{};
    cementParameters.stepDeltaSeconds = 400.0;
    cementParameters.percolationSubstepCount = 4U;
    cementParameters.enableExposedFaceEvaporation = true;
    cementParameters.enableReactiveMineralTransfer = true;
    cementParameters.enableStressControlledWeathering = false;
    cementParameters.enableOverhangCollapse = false;
    const StratifiedEvolutionStepReport cementReport =
        advanceStratifiedContinuumStep(cementVolume, cementCatalog, cementParameters);
    const StratifiedColumnSpan& cementedSpan = getColumnSpans(cementVolume, 0U, 0U)[0U];
    if (!(cementReport.stepAccepted && cementReport.netPrecipitatedSolidMassKilograms > 10.0 &&
          cementReport.stepBoundaryFluxes.evaporatedCarrierFluidMassKilograms > 1.0 &&
          cementReport.maximumRelativeMassError < 1.0e-12 && cementedSpan.porosityFraction < initialPorosity &&
          cementedSpan.effectiveTensileStrengthMegapascals > initialStrength)) {
        std::printf("stratifiedContinuum FAIL: cementation error=%.3e\n", cementReport.maximumRelativeMassError);
        return false;
    }

    // 4. Explicit per-constituent conservation violation rejection check and P3-1 non-settling void-count guard.
    StratifiedVolumeMassInventory corruptedAfter = cementReport.inventoryAfter;
    corruptedAfter.totalSystemMassKilograms += 0.5;
    corruptedAfter.totalSolidMassKilograms += 0.5;
    double corruptedRelativeError = 0.0;
    double corruptedResidual = 0.0;
    if (verifyStratifiedStepMassConservation(cementReport.inventoryBefore, corruptedAfter,
                                             cementReport.stepBoundaryFluxes, cementReport.stepInternalPhaseTransfers,
                                             defaultConservationRelativeTolerance, corruptedRelativeError,
                                             corruptedResidual)) {
        std::printf("stratifiedContinuum FAIL: conservation check failed to reject injected mass defect\n");
        return false;
    }

    // Span with porosity above threshold whose settled thickness still equals its full thickness must not count as
    // void.
    StratifiedContinuumMaterialCatalog nonSettlingCatalog = catalog;
    nonSettlingCatalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex]
        .percolationCollapsePorosityThreshold = 0.35;
    std::vector<std::vector<StratifiedColumnSpan>> nonSettlingColumns(1U);
    nonSettlingColumns[0U].push_back(makeStratifiedColumnSpan(0.0, 1.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.38,
                                                              0.2, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                                              freshSolutes, nonSettlingCatalog));
    StratifiedMatterVolume nonSettlingVolume = buildStratifiedVolumeFromColumnSpans(
        1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(nonSettlingColumns), nonSettlingCatalog);
    const StratifiedEvolutionStepReport nonSettlingReport =
        advanceStratifiedContinuumStep(nonSettlingVolume, nonSettlingCatalog, dissolveParameters);
    if (!(nonSettlingReport.stepAccepted && nonSettlingReport.openedVoidSpanCount == 0U)) {
        std::printf("stratifiedContinuum FAIL: P3-1 non-settling span falsely incremented openedVoidSpanCount\n");
        return false;
    }

    StratifiedEvolutionParameters invalidParameters = cementParameters;
    invalidParameters.stepDeltaSeconds = -5.0;
    const StratifiedEvolutionStepReport rejectedReport =
        advanceStratifiedContinuumStep(cementVolume, cementCatalog, invalidParameters);
    return !rejectedReport.stepAccepted;
}

} // namespace derivean::engine::test
