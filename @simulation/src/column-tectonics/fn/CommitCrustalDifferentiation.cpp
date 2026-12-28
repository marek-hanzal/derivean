// Cohesive single-column tectonic differentiation commit stage (425 lines): applies ridge basalt, decompression melt,
// Archean cratonization, Moho delamination, subduction recycling, core-iron segregation, arc magmatism, Jordan (1978)
// H_c + H_keel <= H_L clamping, and surface thermal/overlay synchronization atomically to authoritative Stratigraphy.
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

void attenuateSurfaceOverlaysOnly(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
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

} // namespace

CellDifferentiationCommitResult commitCellDifferentiationColumnState(
    planetColumns::PlanetColumns& columns, std::uint32_t selfCell, const CellDifferentiationCommitInputs& commitInputs,
    ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = equilibriumRidgeBasaltThicknessMeters;

    CellDifferentiationCommitResult commitResult{};
    const auto destroyVegetationFraction = [&](double fraction) noexcept {
        const double clampedFraction = std::clamp(fraction, 0.0, 1.0);
        const double currentVegetation = columns.vegetationCarbonMassKilograms[selfCell];
        if (clampedFraction > 0.0 && currentVegetation > 0.0) {
            const double destroyed = currentVegetation * clampedFraction;
            columns.vegetationCarbonMassKilograms[selfCell] = std::max(0.0, currentVegetation - destroyed);
            commitResult.destroyedVegetationCarbonKilograms += destroyed;
        }
    };

    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[selfCell], 1.0);
    const double inverseArea = 1.0 / cellArea;
    const float timeGigayears = commitInputs.emplacementTimeGigayears;

    // 1. Apply each tectonic magmatic, conversion, delamination, and subduction mechanism directly to its physical
    //    depth in authoritative ColumnStratigraphy (Moho unit 0 vs. extrusive surface vs. full recycled slab).
    //    Mid-ocean ridge spreading emplaces crystalline oceanic basement from the Moho upward; intraplate/plume
    //    decompression magmatism is ~85% intrusive plutonic/dike basement and ~15% extrusive surface flood basalt
    //    (Crisp 1984; White et al. 2006 intrusive:extrusive ~ 5:1-10:1).
    constexpr double intraplateIntrusiveBasementFraction = 0.85;
    if (commitInputs.ridgeEmplacedMassKilograms > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.ridgeEmplacedMassKilograms * inverseArea, 0.0, timeGigayears,
            0U);
    }
    if (commitInputs.decompressionMeltMassKilograms > 0.0) {
        emplaceMaficMagmaIntoStratigraphy(columns, selfCell, commitInputs.decompressionMeltMassKilograms * inverseArea,
                                          timeGigayears, intraplateIntrusiveBasementFraction);
    }
    if (commitInputs.archeanCratonMeltedBasaltMassKilograms > 0.0) {
        columnStratigraphy::convertBasalMaficToFelsicInColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.archeanCratonMeltedBasaltMassKilograms * inverseArea,
            commitInputs.archeanCratonMassKilograms * inverseArea, timeGigayears);
    }
    if (commitInputs.delaminatedBasaltMassKilograms > 0.0) {
        const auto delaminatedVolatiles = columnStratigraphy::removeBasalDelaminatedMaficFromColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.delaminatedBasaltMassKilograms * inverseArea);
        commitResult.recycledCarbonateCarbonDioxideKilograms +=
            delaminatedVolatiles.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
        commitResult.recycledPoreFluidMassKilograms +=
            delaminatedVolatiles.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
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
        commitResult.recycledCarbonateCarbonDioxideKilograms +=
            subductedVolatiles.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
        commitResult.recycledPoreFluidMassKilograms +=
            subductedVolatiles.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
        commitResult.segregatedCoreIronMassKilograms +=
            subductedVolatiles.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter * cellArea;
    }
    if (commitInputs.delaminatedSurfaceIronMassKilograms > 0.0) {
        const auto delaminatedIron = columnStratigraphy::removeBasalSurfaceIronFromColumnStratigraphy(
            columns.stratigraphy, selfCell, commitInputs.delaminatedSurfaceIronMassKilograms * inverseArea);
        commitResult.segregatedCoreIronMassKilograms +=
            delaminatedIron.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter * cellArea;
        commitResult.recycledPoreFluidMassKilograms +=
            delaminatedIron.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
    }
    commitResult.segregatedCoreIronEnergyJoules = commitInputs.segregatedCoreIronEnergyJoules;
    if (commitInputs.localAnatecticFelsicMassKilograms > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
            columns.stratigraphy, selfCell, 0.0, commitInputs.localAnatecticFelsicMassKilograms * inverseArea,
            timeGigayears, 0U);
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
    } else {
        if (residualBasaltDelta > 1.0e-6 || residualFelsicDelta > 1.0e-6) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                columns.stratigraphy, selfCell, std::max(0.0, residualBasaltDelta) * inverseArea,
                std::max(0.0, residualFelsicDelta) * inverseArea, timeGigayears, 0U);
        }
        if (residualBasaltDelta < -1.0e-6) {
            const auto removedVolatiles = columnStratigraphy::removeBasalDelaminatedMaficFromColumnStratigraphy(
                columns.stratigraphy, selfCell, (-residualBasaltDelta) * inverseArea);
            commitResult.recycledCarbonateCarbonDioxideKilograms +=
                removedVolatiles.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
            commitResult.recycledPoreFluidMassKilograms +=
                removedVolatiles.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
        }
        if (residualFelsicDelta < -1.0e-6) {
            columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(columns.stratigraphy, selfCell,
                                                                          (-residualFelsicDelta) * inverseArea);
        }
    }
    if (commitResult.recycledPoreFluidMassKilograms > 0.0 && !columns.parameters.enableAtmosphere) {
        planetColumns::returnLiberatedPoreFluidToColumn(columns, selfCell, commitResult.recycledPoreFluidMassKilograms);
        commitResult.recycledPoreFluidMassKilograms = 0.0;
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, selfCell);

    columns.mantleMassKilograms[selfCell] =
        std::max(1.0, columns.mantleMassKilograms[selfCell] + commitInputs.mantleChangeKilograms);
    columns.crustInternalEnergyJoules[selfCell] =
        std::max(0.0, columns.crustInternalEnergyJoules[selfCell] + commitInputs.crustEnergyChangeJoules);
    columns.mantleInternalEnergyJoules[selfCell] =
        std::max(1.0, columns.mantleInternalEnergyJoules[selfCell] + commitInputs.mantleEnergyChangeJoules);

    const double updatedCrustMassKilograms = columns.basaltMassKilograms[selfCell] +
                                             columns.felsicMassKilograms[selfCell] +
                                             columns.surfaceIronMassKilograms[selfCell];
    if (!(updatedCrustMassKilograms > 0.0) && columns.crustInternalEnergyJoules[selfCell] > 0.0) {
        columns.mantleInternalEnergyJoules[selfCell] += columns.crustInternalEnergyJoules[selfCell];
        columns.crustInternalEnergyJoules[selfCell] = 0.0;
    }

    const double updatedTotalCrustThicknessMeters = columns.crustalTotalThicknessMeters[selfCell];
    const double updatedSilicateAndIronMassPerArea = updatedCrustMassKilograms * inverseArea;
    const double carbonateRockMassPerArea =
        planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, selfCell, inverseArea) -
        updatedSilicateAndIronMassPerArea;
    const double addedDecompressionMassPerArea = commitInputs.decompressionMeltMassKilograms * inverseArea;
    const double addedMantleFelsicMassPerArea = commitInputs.incomingArcFelsicMassKilograms * inverseArea;

    if (commitInputs.freshRidgeFraction > 0.0) {
        const double postRidgeSilicateAndIronMassPerArea = std::max(
            0.0, updatedSilicateAndIronMassPerArea - addedDecompressionMassPerArea - addedMantleFelsicMassPerArea);
        const double postRidgeTotalCrustMassPerArea = postRidgeSilicateAndIronMassPerArea + carbonateRockMassPerArea;
        const double preRidgeTotalCrustMassPerArea =
            postRidgeSilicateAndIronMassPerArea * (1.0 - commitInputs.freshRidgeFraction) + carbonateRockMassPerArea;
        const double priorUnrelaxedResidual =
            preRidgeTotalCrustMassPerArea - columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell];
        columns.crustAgeSeconds[selfCell] *= (1.0 - commitInputs.freshRidgeFraction);
        columns.brittleDamage[selfCell] *= (1.0 - commitInputs.freshRidgeFraction);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] = std::max(
            0.0, postRidgeTotalCrustMassPerArea - priorUnrelaxedResidual * (1.0 - commitInputs.freshRidgeFraction));
        columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - commitInputs.freshRidgeFraction);
        // Newly erupted oceanic mid-ocean ridge basalt starts with a thin hydrothermal/conductive boundary layer
        // (6 km; Stein & Stein 1992; Korenaga 2008) even when hot Archean decompression crust is 20-25 km thick,
        // whereas cool differentiated continental crust retains H_L >= H_crust (smoothstep over [2, 6] km felsic).
        const double continentalCrustWeight =
            math::evaluateSmoothStep(2'000.0, 6'000.0, columns.felsicThicknessMeters[selfCell]);
        const double youngRidgeCrustFloorMeters = continentalCrustWeight * updatedTotalCrustThicknessMeters;
        const double effectiveYoungRidgeLithosphereMeters =
            std::min(planetColumns::maximumLithosphereThicknessMeters,
                     std::max(youngRidgeLithosphereThicknessMeters, youngRidgeCrustFloorMeters));
        columns.lithosphereThicknessMeters[selfCell] =
            std::max(minimumLithosphereMeters,
                     columns.lithosphereThicknessMeters[selfCell] * (1.0 - commitInputs.freshRidgeFraction) +
                         effectiveYoungRidgeLithosphereMeters * commitInputs.freshRidgeFraction);
        attenuateSurfaceOverlaysOnly(columns, selfCell, commitInputs.freshRidgeFraction);
        destroyVegetationFraction(commitInputs.freshRidgeFraction);
    }

    if (commitInputs.surfaceRecycleFraction > 0.0) {
        attenuateSurfaceOverlaysOnly(columns, selfCell, commitInputs.surfaceRecycleFraction);
        destroyVegetationFraction(commitInputs.surfaceRecycleFraction);
    }

    if (commitInputs.delaminatedLithosphereMeters > 0.0) {
        columns.lithosphereThicknessMeters[selfCell] =
            std::max(minimumLithosphereMeters,
                     columns.lithosphereThicknessMeters[selfCell] - commitInputs.delaminatedLithosphereMeters);
    }
    if (commitResult.segregatedCoreIronMassKilograms > 0.0) {
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] =
            std::max(0.0, columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] -
                              commitResult.segregatedCoreIronMassKilograms * inverseArea);
    }

    if (commitInputs.decompressionMeltMassKilograms > 0.0) {
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] +=
            decompressionMeltUnderplateFraction * addedDecompressionMassPerArea;
        const double addedDecompressionBasaltMeters = addedDecompressionMassPerArea / basaltDensity;
        columns.maficVolcanicEdificeThicknessMeters[selfCell] =
            std::min(planetColumns::maximumVolcanicEdificeThicknessMeters,
                     columns.maficVolcanicEdificeThicknessMeters[selfCell] +
                         decompressionMeltExtrusiveEdificeFraction * addedDecompressionBasaltMeters);
        const double effectiveDecompressionThinningFloorMeters =
            std::min(planetColumns::maximumLithosphereThicknessMeters,
                     std::max(decompressionMeltLithosphereThinningFloorMeters, updatedTotalCrustThicknessMeters));
        if (columns.lithosphereThicknessMeters[selfCell] > effectiveDecompressionThinningFloorMeters) {
            const double rejuvenationRetention =
                std::exp(-addedDecompressionBasaltMeters / decompressionMeltLithosphereRejuvenationScaleMeters);
            columns.lithosphereThicknessMeters[selfCell] =
                effectiveDecompressionThinningFloorMeters +
                (columns.lithosphereThicknessMeters[selfCell] - effectiveDecompressionThinningFloorMeters) *
                    rejuvenationRetention;
        }
        if (addedDecompressionBasaltMeters > 0.0 && columns.cratonicKeelThicknessMeters[selfCell] > 0.0) {
            columns.cratonicKeelThicknessMeters[selfCell] *=
                std::exp(-addedDecompressionBasaltMeters / decompressionMeltKeelRejuvenationScaleMeters);
        }
    }

    if (commitInputs.recycleFraction > 0.0) {
        columns.cratonicKeelThicknessMeters[selfCell] *= (1.0 - commitInputs.recycleFraction);
    }

    if (commitInputs.felsicChangeKilograms > 0.0) {
        const double addedFelsicMeters = (commitInputs.felsicChangeKilograms * inverseArea) / felsicDensity;
        const double newFelsicMeters = (columns.felsicMassKilograms[selfCell] * inverseArea) / felsicDensity;
        if (addedMantleFelsicMassPerArea > 0.0) {
            columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] += 0.5 * addedMantleFelsicMassPerArea;
        }
        const double archeanTtgFelsicMeters =
            std::min(addedFelsicMeters, (commitInputs.archeanCratonMassKilograms * inverseArea) / felsicDensity);
        const double otherAddedFelsicMeters = std::max(0.0, addedFelsicMeters - archeanTtgFelsicMeters);
        const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
        const double maturityWeight = (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
        const double highDegreeMeltingTemperatureWeight = math::evaluateSmoothStep(
            cratonicKeelFormationMinimumMantleTemperatureKelvin, cratonicKeelFormationFullMantleTemperatureKelvin,
            columns.mantleTemperatureKelvin[selfCell]);
        const double maximumTectosphereKeelMeters = std::min(
            maximumCratonicKeelThicknessMeters,
            std::max(0.0, planetColumns::maximumLithosphereThicknessMeters - updatedTotalCrustThicknessMeters));
        const double addedKeelMeters = cratonicKeelPerFelsicThicknessRatio * highDegreeMeltingTemperatureWeight *
                                       (archeanTtgFelsicMeters + maturityWeight * otherAddedFelsicMeters);
        if (addedKeelMeters > 0.0) {
            // High-degree Archean melt extraction leaves a chemically buoyant, dehydrated harzburgite tectosphere
            // root below the Moho (Jordan 1978; Lee, Luffi & Chin 2011; Bedard 2006) that extends the unified
            // thermal-chemical lid H_L downward up to H_crust + H_keel <= 250 km instead of being clamped to zero by
            // the thin pre-keel Archean oceanic thermal lid.
            const double updatedKeelMeters =
                std::min(maximumTectosphereKeelMeters, columns.cratonicKeelThicknessMeters[selfCell] + addedKeelMeters);
            columns.cratonicKeelThicknessMeters[selfCell] = updatedKeelMeters;
            columns.lithosphereThicknessMeters[selfCell] =
                std::min(planetColumns::maximumLithosphereThicknessMeters,
                         std::max(columns.lithosphereThicknessMeters[selfCell],
                                  updatedTotalCrustThicknessMeters + updatedKeelMeters));
        }
    }

    // Enforce Jordan (1978) sub-Moho keel invariant H_crust + H_keel <= H_L across all differentiation writers.
    planetColumns::enforceColumnLithosphereKeelInvariant(columns.lithosphereThicknessMeters[selfCell],
                                                         columns.cratonicKeelThicknessMeters[selfCell],
                                                         updatedTotalCrustThicknessMeters);

    if (commitInputs.incomingArcFelsicMassKilograms > 0.0) {
        const double addedArcFelsicMeters = (commitInputs.incomingArcFelsicMassKilograms * inverseArea) / felsicDensity;
        columns.felsicVolcanicEdificeThicknessMeters[selfCell] =
            std::min(planetColumns::maximumVolcanicEdificeThicknessMeters,
                     columns.felsicVolcanicEdificeThicknessMeters[selfCell] +
                         subductionArcExtrusiveEdificeFraction * addedArcFelsicMeters);
    }

    if (surfaceResurfacingOut != nullptr && selfCell < surfaceResurfacingOut->cellStepResurfacingFraction.size()) {
        const double substepSurvival = (1.0 - std::clamp(commitInputs.freshRidgeFraction, 0.0, 1.0)) *
                                       (1.0 - std::clamp(commitInputs.surfaceRecycleFraction, 0.0, 1.0));
        if (substepSurvival < 1.0) {
            const double priorSurvival = std::clamp(
                1.0 - static_cast<double>(surfaceResurfacingOut->cellStepResurfacingFraction[selfCell]), 0.0, 1.0);
            surfaceResurfacingOut->cellStepResurfacingFraction[selfCell] =
                static_cast<float>(std::clamp(1.0 - priorSurvival * substepSurvival, 0.0, 1.0));
        }
        double eruptiveBurialMeters = 0.0;
        if (commitInputs.decompressionMeltMassKilograms > 0.0) {
            eruptiveBurialMeters +=
                (1.0 - decompressionMeltUnderplateFraction) * (addedDecompressionMassPerArea / basaltDensity);
        }
        if (commitInputs.felsicChangeKilograms > 0.0) {
            eruptiveBurialMeters += 0.5 * ((commitInputs.felsicChangeKilograms * inverseArea) / felsicDensity);
        }
        if (eruptiveBurialMeters > 0.0 && selfCell < surfaceResurfacingOut->cellStepEruptiveBurialMeters.size()) {
            surfaceResurfacingOut->cellStepEruptiveBurialMeters[selfCell] =
                static_cast<float>(static_cast<double>(surfaceResurfacingOut->cellStepEruptiveBurialMeters[selfCell]) +
                                   eruptiveBurialMeters);
        }
    }

    recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, selfCell, inverseArea);
    const double currentSurfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[selfCell];
    const bool hasSurfaceAccessibleMelt = planetColumns::hasSurfaceAccessiblePercolatingMelt(
        currentSurfaceTemperatureKelvin, columns.surfaceLiquidFraction[selfCell],
        columns.lithosphereThicknessMeters[selfCell]);
    const bool hasSterilizedOrMoltenSurface =
        currentSurfaceTemperatureKelvin > columnBiosphere::terrestrialSterilizationTemperatureKelvin ||
        hasSurfaceAccessibleMelt;
    if (hasSterilizedOrMoltenSurface) {
        columns.soilRegolithMassKilograms[selfCell] = 0.0;
        if (currentSurfaceTemperatureKelvin > planetColumns::felsicSolidusTemperatureKelvin ||
            hasSurfaceAccessibleMelt) {
            columns.biogenicCarbonateCarbonDioxideMassKilograms[selfCell] = 0.0;
        }
        destroyVegetationFraction(1.0);
    }
    columns.slabPullLoadKilogramsPerSquareMeter[selfCell] =
        computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, selfCell);
    return commitResult;
}

} // namespace derivean::simulation::columnTectonics::detail
