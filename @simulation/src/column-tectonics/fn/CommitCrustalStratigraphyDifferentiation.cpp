#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/PreserveMarineSeaIcePoreFluidReturn.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

void depositExtrusiveCrystallineOntoColumn(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                           double extrusiveMaficPerArea, double extrusiveFelsicPerArea,
                                           float emplacementTimeGigayears) noexcept {
    if (!(extrusiveMaficPerArea > 0.0) && !(extrusiveFelsicPerArea > 0.0)) {
        return;
    }
    const double solidThicknessMeters =
        extrusiveMaficPerArea / columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter +
        extrusiveFelsicPerArea / columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    // Hot extrusive crystalline magma (~1,200-1,500 K >> H2O critical point 647 K) cools with dry vesicular/fracture
    // porosity without drawing liquid surface ocean water during tectonic emplacement.
    columnStratigraphy::StratigraphicDepositionRequest request{};
    request.maficSilicateMassPerAreaKilogramsPerSquareMeter = extrusiveMaficPerArea;
    request.felsicSilicateMassPerAreaKilogramsPerSquareMeter = extrusiveFelsicPerArea;
    request.initialPorosityFraction = columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(
        columnStratigraphy::extrusiveIgneousInitialPorosityFraction,
        columnStratigraphy::crystallineCompactionDecayPerMeter, solidThicknessMeters);
    request.initialCementationFraction = 1.0F;
    request.depositionTimeGigayears = emplacementTimeGigayears;
    request.isExtrusiveCrystallineEmplacement = true;
    static_cast<void>(columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, selfCell, request));
}

void emplaceMaficMagmaIntoStratigraphy(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                       double addedMaficPerArea, float emplacementTimeGigayears,
                                       double underplateFraction) noexcept {
    if (!(addedMaficPerArea > 0.0)) {
        return;
    }
    const double basalUnderplate = addedMaficPerArea * std::clamp(underplateFraction, 0.0, 1.0);
    const double extrusiveMaficMelt = std::max(0.0, addedMaficPerArea - basalUnderplate);
    if (basalUnderplate > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(columns.stratigraphy, selfCell, basalUnderplate,
                                                                    0.0, emplacementTimeGigayears, 0U);
    }
    depositExtrusiveCrystallineOntoColumn(columns, selfCell, extrusiveMaficMelt, 0.0, emplacementTimeGigayears);
}

void sumStratigraphySilicatePerArea(const columnStratigraphy::ColumnStratigraphyState& stratigraphy,
                                    std::uint32_t selfCell, double& maficOut, double& felsicOut) noexcept {
    maficOut = 0.0;
    felsicOut = 0.0;
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(stratigraphy.activeUnitCount[selfCell]),
                                               static_cast<std::uint32_t>(stratigraphy.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        maficOut += stratigraphy.layers[unitIndex].maficSilicateMassPerAreaKilogramsPerSquareMeter[selfCell];
        felsicOut += stratigraphy.layers[unitIndex].felsicSilicateMassPerAreaKilogramsPerSquareMeter[selfCell];
    }
}

void accumulateBasalRemovalVolatiles(const columnStratigraphy::BasalRemovalVolatileOutput& removal, double cellArea,
                                     CellDifferentiationCommitResult& commitResult) noexcept {
    commitResult.recycledCarbonateCarbonDioxideKilograms +=
        removal.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.recycledEvaporiteSaltKilograms +=
        removal.removedEvaporiteMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.recycledPoreFluidMassKilograms +=
        removal.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.surfaceSoluteExchange.dissolvedCarbonateSoluteMassKilograms +=
        removal.removedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.surfaceSoluteExchange.dissolvedSilicaSoluteMassKilograms +=
        removal.removedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.surfaceSoluteExchange.dissolvedHaliteSaltMassKilograms +=
        removal.removedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
    commitResult.segregatedCoreIronMassKilograms +=
        removal.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter * cellArea;
}

} // namespace

void applyCellDifferentiationStratigraphyMutations(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                                   double cellArea, double inverseArea,
                                                   const CellDifferentiationCommitInputs& commitInputs,
                                                   CellDifferentiationCommitResult& commitResult) noexcept {
    const float timeGigayears = commitInputs.emplacementTimeGigayears;
    constexpr double intraplateIntrusiveBasementFraction = 1.0 - decompressionMeltExtrusiveEdificeFraction;
    bool stratigraphyMutated = false;
    if (commitInputs.ridgeEmplacedMassKilograms > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.ridgeEmplacedMassKilograms * inverseArea, 0.0, timeGigayears,
            0U);
        stratigraphyMutated = true;
    }
    if (commitInputs.decompressionMeltMassKilograms > 0.0) {
        emplaceMaficMagmaIntoStratigraphy(columns, selfCell, commitInputs.decompressionMeltMassKilograms * inverseArea,
                                          timeGigayears, intraplateIntrusiveBasementFraction);
        stratigraphyMutated = true;
    }
    if (commitInputs.archeanCratonMeltedBasaltMassKilograms > 0.0) {
        columnStratigraphy::convertBasalMaficToFelsicInColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.archeanCratonMeltedBasaltMassKilograms * inverseArea,
            commitInputs.archeanCratonMassKilograms * inverseArea, timeGigayears);
        stratigraphyMutated = true;
    }
    if (commitInputs.delaminatedBasaltMassKilograms > 0.0) {
        const auto delaminatedVolatiles = columnStratigraphy::removeBasalDelaminatedMaficFromColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.delaminatedBasaltMassKilograms * inverseArea);
        accumulateBasalRemovalVolatiles(delaminatedVolatiles, cellArea, commitResult);
        stratigraphyMutated = true;
    }
    if (commitInputs.localRecycledBasaltMassKilograms > 0.0 || commitInputs.localRecycledFelsicMassKilograms > 0.0 ||
        commitInputs.localSubductedIronFraction > 0.0) {
        double currentMaficPerArea = 0.0;
        double currentFelsicPerArea = 0.0;
        sumStratigraphySilicatePerArea(columns.stratigraphy, selfCell, currentMaficPerArea, currentFelsicPerArea);
        const double maficRemovedFraction =
            currentMaficPerArea > 0.0
                ? std::clamp((commitInputs.localRecycledBasaltMassKilograms * inverseArea) / currentMaficPerArea, 0.0,
                             1.0)
                : 0.0;
        const double felsicRemovedFraction =
            currentFelsicPerArea > 0.0
                ? std::clamp((commitInputs.localRecycledFelsicMassKilograms * inverseArea) / currentFelsicPerArea, 0.0,
                             1.0)
                : 0.0;
        const auto subductedVolatiles = columnStratigraphy::recycleSubductedColumnStratigraphyFraction(
            columns.stratigraphy, selfCell, maficRemovedFraction, felsicRemovedFraction,
            commitInputs.localSubductionVolatileRecycleFraction, commitInputs.localSubductedIronFraction);
        accumulateBasalRemovalVolatiles(subductedVolatiles, cellArea, commitResult);
        stratigraphyMutated = true;
    }
    if (commitInputs.delaminatedSurfaceIronMassKilograms > 0.0) {
        const auto delaminatedIron = columnStratigraphy::removeBasalSurfaceIronFromColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.delaminatedSurfaceIronMassKilograms * inverseArea);
        accumulateBasalRemovalVolatiles(delaminatedIron, cellArea, commitResult);
        stratigraphyMutated = true;
    }
    commitResult.segregatedCoreIronEnergyJoules = commitInputs.segregatedCoreIronEnergyJoules;
    if (commitInputs.localAnatecticFelsicMassKilograms > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
            columns.stratigraphy, selfCell, 0.0, commitInputs.localAnatecticFelsicMassKilograms * inverseArea,
            timeGigayears, 0U);
        stratigraphyMutated = true;
    }
    if (commitInputs.incomingArcFelsicMassKilograms > 0.0) {
        const double addedArcPerArea = commitInputs.incomingArcFelsicMassKilograms * inverseArea;
        const double plutonicArcPerArea = addedArcPerArea * (1.0 - subductionArcExtrusiveEdificeFraction);
        const double extrusiveArcPerArea = std::max(0.0, addedArcPerArea - plutonicArcPerArea);
        if (plutonicArcPerArea > 0.0) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(columns.stratigraphy, selfCell, 0.0,
                                                                        plutonicArcPerArea, timeGigayears, 0U);
        }
        if (extrusiveArcPerArea > 0.0) {
            depositExtrusiveCrystallineOntoColumn(columns, selfCell, 0.0, extrusiveArcPerArea, timeGigayears);
        }
        stratigraphyMutated = true;
    }

    const double accountedBasaltDelta =
        commitInputs.ridgeEmplacedMassKilograms + commitInputs.decompressionMeltMassKilograms -
        commitInputs.archeanCratonMeltedBasaltMassKilograms - commitInputs.delaminatedBasaltMassKilograms -
        commitInputs.localRecycledBasaltMassKilograms;
    const double accountedFelsicDelta =
        commitInputs.archeanCratonMassKilograms + commitInputs.localAnatecticFelsicMassKilograms +
        commitInputs.incomingArcFelsicMassKilograms - commitInputs.localRecycledFelsicMassKilograms;
    const double residualBasaltDelta = commitInputs.basaltChangeKilograms - accountedBasaltDelta;
    const double residualFelsicDelta = commitInputs.felsicChangeKilograms - accountedFelsicDelta;
    if (residualBasaltDelta < -1.0e-6 && residualFelsicDelta > 1.0e-6) {
        columnStratigraphy::convertBasalMaficToFelsicInColumnStratigraphy(
            columns.stratigraphy, selfCell, (-residualBasaltDelta) * inverseArea, residualFelsicDelta * inverseArea,
            timeGigayears);
        stratigraphyMutated = true;
    } else {
        if (residualBasaltDelta > 1.0e-6 || residualFelsicDelta > 1.0e-6) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                columns.stratigraphy, selfCell, std::max(0.0, residualBasaltDelta) * inverseArea,
                std::max(0.0, residualFelsicDelta) * inverseArea, timeGigayears, 0U);
            stratigraphyMutated = true;
        }
        if (residualBasaltDelta < -1.0e-6) {
            const auto removedVolatiles = columnStratigraphy::removeBasalDelaminatedMaficFromColumnStratigraphy(
                columns.stratigraphy, selfCell, (-residualBasaltDelta) * inverseArea);
            accumulateBasalRemovalVolatiles(removedVolatiles, cellArea, commitResult);
            stratigraphyMutated = true;
        }
        if (residualFelsicDelta < -1.0e-6) {
            columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(columns.stratigraphy, selfCell,
                                                                          (-residualFelsicDelta) * inverseArea);
            stratigraphyMutated = true;
        }
    }
    if (commitResult.recycledCarbonateCarbonDioxideKilograms > 0.0) {
        commitResult.returnedCarbonateCationToMantleKilograms =
            commitResult.recycledCarbonateCarbonDioxideKilograms *
            atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;
    }
    if (commitResult.recycledPoreFluidMassKilograms > 0.0 && !columns.parameters.enableAtmosphere) {
        returnLiberatedPoreFluidPreservingMarineSeaIce(columns, selfCell, commitResult.recycledPoreFluidMassKilograms);
        commitResult.recycledPoreFluidMassKilograms = 0.0;
    }
    if (stratigraphyMutated) {
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, selfCell);
    }
}

void attenuateCellDifferentiationSurfaceOverlays(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                                 double resurfacingFraction) noexcept {
    if (!(resurfacingFraction > 0.0)) {
        return;
    }
    const double retention = std::clamp(1.0 - resurfacingFraction, 0.0, 1.0);
    columns.soilRegolithMassKilograms[selfCell] *= retention;
    columns.biogenicCarbonateCarbonDioxideMassKilograms[selfCell] =
        std::min(columns.biogenicCarbonateCarbonDioxideMassKilograms[selfCell] * retention,
                 columns.crustCarbonateCarbonDioxideMassKilograms[selfCell]);
    columns.maficVolcanicEdificeThicknessMeters[selfCell] *= retention;
    columns.felsicVolcanicEdificeThicknessMeters[selfCell] *= retention;
    columns.glacialErosionDepthMeters[selfCell] *= retention;
}

} // namespace derivean::simulation::columnTectonics::detail
