#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

CellDifferentiationCommitResult commitCellDifferentiationColumnState(
    planetColumns::PlanetColumns& columns, std::uint32_t selfCell, const CellDifferentiationCommitInputs& commitInputs,
    double safeCationEnthalpyPerKilogram, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = 4'000.0;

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

    // 1. Apply magmatic emplacement, delamination, and subduction directly to authoritative ColumnStratigraphy.
    applyCellDifferentiationStratigraphyMutations(columns, selfCell, cellArea, inverseArea, commitInputs, commitResult);

    // Return stoichiometric CaO mass from subducted/delaminated carbonate into local mantle with closed enthalpy.
    const double returnedCalciumOxide = commitResult.returnedCarbonateCationToMantleKilograms;
    const double returnedCalciumOxideEnergy = std::max(0.0, returnedCalciumOxide * safeCationEnthalpyPerKilogram);
    if (returnedCalciumOxideEnergy > 0.0) {
        commitResult.deltaVolatileInternalEnergyJoules = -returnedCalciumOxideEnergy;
    }

    columns.mantleMassKilograms[selfCell] = std::max(
        1.0, columns.mantleMassKilograms[selfCell] + commitInputs.mantleChangeKilograms + returnedCalciumOxide);
    columns.crustInternalEnergyJoules[selfCell] =
        std::max(0.0, columns.crustInternalEnergyJoules[selfCell] + commitInputs.crustEnergyChangeJoules);
    columns.mantleInternalEnergyJoules[selfCell] =
        std::max(1.0, columns.mantleInternalEnergyJoules[selfCell] + commitInputs.mantleEnergyChangeJoules +
                          returnedCalciumOxideEnergy);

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
        const double continentalCrustWeight = math::evaluateSmoothStep(
            500.0, subductableOceanicVeneerThicknessLimitMeters, columns.felsicThicknessMeters[selfCell]);
        columns.cratonicKeelThicknessMeters[selfCell] *=
            (1.0 - (1.0 - continentalCrustWeight) * commitInputs.freshRidgeFraction);
        const double youngRidgeCrustFloorMeters = continentalCrustWeight * updatedTotalCrustThicknessMeters;
        const double effectiveYoungRidgeLithosphereMeters =
            std::min(planetColumns::maximumLithosphereThicknessMeters,
                     std::max(youngRidgeLithosphereThicknessMeters, youngRidgeCrustFloorMeters));
        const double survivingRidgeKeelFloorMeters =
            columns.cratonicKeelThicknessMeters[selfCell] > 0.0
                ? std::min(planetColumns::maximumLithosphereThicknessMeters,
                           updatedTotalCrustThicknessMeters + columns.cratonicKeelThicknessMeters[selfCell])
                : minimumLithosphereMeters;
        columns.lithosphereThicknessMeters[selfCell] =
            std::max({minimumLithosphereMeters, survivingRidgeKeelFloorMeters,
                      columns.lithosphereThicknessMeters[selfCell] * (1.0 - commitInputs.freshRidgeFraction) +
                          effectiveYoungRidgeLithosphereMeters * commitInputs.freshRidgeFraction});
        attenuateCellDifferentiationSurfaceOverlays(columns, selfCell, commitInputs.freshRidgeFraction);
        destroyVegetationFraction(commitInputs.freshRidgeFraction);
    }

    if (commitInputs.surfaceRecycleFraction > 0.0) {
        attenuateCellDifferentiationSurfaceOverlays(columns, selfCell, commitInputs.surfaceRecycleFraction);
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
        if (addedDecompressionBasaltMeters > 0.0 && columns.cratonicKeelThicknessMeters[selfCell] > 0.0) {
            columns.cratonicKeelThicknessMeters[selfCell] *=
                std::exp(-addedDecompressionBasaltMeters / decompressionMeltKeelRejuvenationScaleMeters);
        }
        const double survivingKeelLithosphereFloorMeters =
            columns.cratonicKeelThicknessMeters[selfCell] > 0.0
                ? std::min(planetColumns::maximumLithosphereThicknessMeters,
                           updatedTotalCrustThicknessMeters + columns.cratonicKeelThicknessMeters[selfCell])
                : std::min(planetColumns::maximumLithosphereThicknessMeters, updatedTotalCrustThicknessMeters);
        const double effectiveDecompressionThinningFloorMeters =
            std::min(planetColumns::maximumLithosphereThicknessMeters,
                     std::max(decompressionMeltLithosphereThinningFloorMeters, survivingKeelLithosphereFloorMeters));
        if (columns.lithosphereThicknessMeters[selfCell] > effectiveDecompressionThinningFloorMeters) {
            const double rejuvenationRetention =
                std::exp(-addedDecompressionBasaltMeters / decompressionMeltLithosphereRejuvenationScaleMeters);
            columns.lithosphereThicknessMeters[selfCell] =
                effectiveDecompressionThinningFloorMeters +
                (columns.lithosphereThicknessMeters[selfCell] - effectiveDecompressionThinningFloorMeters) *
                    rejuvenationRetention;
        } else if (columns.cratonicKeelThicknessMeters[selfCell] > 0.0) {
            columns.lithosphereThicknessMeters[selfCell] =
                std::max(columns.lithosphereThicknessMeters[selfCell], survivingKeelLithosphereFloorMeters);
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
        const double archeanTonaliteTrondhjemiteGranodioriteFelsicMeters =
            std::min(addedFelsicMeters, (commitInputs.archeanCratonMassKilograms * inverseArea) / felsicDensity);
        const double otherAddedFelsicMeters =
            std::max(0.0, addedFelsicMeters - archeanTonaliteTrondhjemiteGranodioriteFelsicMeters);
        const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
        const double maturityWeight = (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
        const double highDegreeMeltingTemperatureWeight = math::evaluateSmoothStep(
            cratonicKeelFormationMinimumMantleTemperatureKelvin, cratonicKeelFormationFullMantleTemperatureKelvin,
            columns.mantleTemperatureKelvin[selfCell]);
        const double maximumTectosphereKeelMeters = std::min(
            maximumCratonicKeelThicknessMeters,
            std::max(0.0, planetColumns::maximumLithosphereThicknessMeters - updatedTotalCrustThicknessMeters));
        const double addedKeelMeters =
            cratonicKeelPerFelsicThicknessRatio * highDegreeMeltingTemperatureWeight *
            (archeanTonaliteTrondhjemiteGranodioriteFelsicMeters + maturityWeight * otherAddedFelsicMeters);
        if (addedKeelMeters > 0.0) {
            const double updatedKeelMeters =
                std::min(maximumTectosphereKeelMeters, columns.cratonicKeelThicknessMeters[selfCell] + addedKeelMeters);
            columns.cratonicKeelThicknessMeters[selfCell] = updatedKeelMeters;
            columns.lithosphereThicknessMeters[selfCell] =
                std::min(planetColumns::maximumLithosphereThicknessMeters,
                         std::max(columns.lithosphereThicknessMeters[selfCell],
                                  updatedTotalCrustThicknessMeters + updatedKeelMeters));
        }
    }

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
        const double eruptiveBurialMeters =
            (commitInputs.decompressionMeltMassKilograms > 0.0
                 ? (1.0 - decompressionMeltUnderplateFraction) * (addedDecompressionMassPerArea / basaltDensity)
                 : 0.0) +
            (commitInputs.felsicChangeKilograms > 0.0
                 ? 0.5 * ((commitInputs.felsicChangeKilograms * inverseArea) / felsicDensity)
                 : 0.0);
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
    if (currentSurfaceTemperatureKelvin > columnBiosphere::terrestrialSterilizationTemperatureKelvin ||
        hasSurfaceAccessibleMelt) {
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
