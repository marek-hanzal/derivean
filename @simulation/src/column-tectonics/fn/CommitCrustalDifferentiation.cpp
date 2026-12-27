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

double commitCellDifferentiationColumnState(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                            const CellDifferentiationCommitInputs& commitInputs,
                                            ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = equilibriumRidgeBasaltThicknessMeters;
    double destroyedVegetationCarbonKilograms = 0.0;
    const auto destroyVegetationFraction = [&](double fraction) noexcept {
        const double clampedFraction = std::clamp(fraction, 0.0, 1.0);
        const double currentVegetation = columns.vegetationCarbonMassKilograms[selfCell];
        if (clampedFraction > 0.0 && currentVegetation > 0.0) {
            const double destroyed = currentVegetation * clampedFraction;
            columns.vegetationCarbonMassKilograms[selfCell] = std::max(0.0, currentVegetation - destroyed);
            destroyedVegetationCarbonKilograms += destroyed;
        }
    };

    columns.basaltMassKilograms[selfCell] =
        std::max(0.0, columns.basaltMassKilograms[selfCell] + commitInputs.basaltChangeKilograms);
    columns.felsicMassKilograms[selfCell] =
        std::max(0.0, columns.felsicMassKilograms[selfCell] + commitInputs.felsicChangeKilograms);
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

    const double inverseArea = 1.0 / std::max(columns.grid->cellAreasSquareMeters[selfCell], 1.0);
    const double updatedTotalCrustThicknessMeters =
        ((columns.basaltMassKilograms[selfCell] * inverseArea) / basaltDensity) +
        ((columns.felsicMassKilograms[selfCell] * inverseArea) / felsicDensity) +
        ((columns.surfaceIronMassKilograms[selfCell] * inverseArea) / ironDensity);
    const double updatedSilicateAndIronMassPerArea = updatedCrustMassKilograms * inverseArea;
    const double carbonateRockMassPerArea =
        planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, selfCell, inverseArea) -
        updatedSilicateAndIronMassPerArea;
    const double addedDecompressionMassPerArea = commitInputs.decompressionMeltMassKilograms * inverseArea;
    // Physical Archean TTG melts pre-existing thickened basalt in place; only incoming overriding-plate arc magma
    // represents net mantle-derived felsic mass added on top of pre-existing crust.
    const double addedMantleFelsicMassPerArea = commitInputs.incomingArcFelsicMassKilograms * inverseArea;

    if (commitInputs.freshRidgeFraction > 0.0) {
        // Match flexure's canonical 4-component crustal load (basalt + felsic + iron + stoichiometric CaCO3): ridge
        // emplacement replaces fraction freshRidgeFraction of silicate/iron crust while preserving pre-existing
        // carbonate rock mass across both pre-ridge and post-ridge columns (zero phantom unrelaxed carbonate load).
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
        // Enforce ColumnLithosphereGeometry (H_L >= H_crust) on thick Archean MORB ridges so emplacing ~20 km basalt
        // never pulls thermal lithosphere thinner than the new crust and destroys the sub-Moho mantle lid.
        const double effectiveYoungRidgeLithosphereMeters =
            std::min(planetColumns::maximumLithosphereThicknessMeters,
                     std::max(youngRidgeLithosphereThicknessMeters, updatedTotalCrustThicknessMeters));
        columns.lithosphereThicknessMeters[selfCell] =
            std::max(minimumLithosphereMeters,
                     columns.lithosphereThicknessMeters[selfCell] * (1.0 - commitInputs.freshRidgeFraction) +
                         effectiveYoungRidgeLithosphereMeters * commitInputs.freshRidgeFraction);
        planetColumns::attenuateColumnLithologyOnResurfacing(columns, selfCell, commitInputs.freshRidgeFraction);
        destroyVegetationFraction(commitInputs.freshRidgeFraction);
    }

    if (commitInputs.surfaceRecycleFraction > 0.0) {
        planetColumns::attenuateColumnLithologyOnResurfacing(columns, selfCell, commitInputs.surfaceRecycleFraction);
        destroyVegetationFraction(commitInputs.surfaceRecycleFraction);
    }

    if (commitInputs.delaminatedLithosphereMeters > 0.0) {
        // Dense sub-Moho mantle-lithosphere root delamination (Kay & Kay 1993; Bird 1979) detaches material from the
        // base of the lithosphere (H_L -> H_L') without disturbing surface soils, sediments, or vegetation; the
        // depleted sub-Moho cratonic keel [H_c, H_c + H_keel] is only truncated where H_L' rises above its base.
        const double updatedLithosphereMeters =
            std::max(minimumLithosphereMeters,
                     columns.lithosphereThicknessMeters[selfCell] - commitInputs.delaminatedLithosphereMeters);
        columns.lithosphereThicknessMeters[selfCell] = updatedLithosphereMeters;
        columns.cratonicKeelThicknessMeters[selfCell] =
            std::min(columns.cratonicKeelThicknessMeters[selfCell],
                     std::max(0.0, updatedLithosphereMeters - updatedTotalCrustThicknessMeters));
    }

    if (commitInputs.decompressionMeltMassKilograms > 0.0) {
        // Adiabatic decompression melt partitions strictly 35% into locally compensated Moho underplating and 65% into
        // unrelaxed surface volcanic edifice load flexing a Watts (2001) moat, preserving any pre-existing Weissel &
        // Karner (1989) flexural rift unloading (R_0 > M_0) continuously at decompressionMeltMass -> 0^+, with exact
        // semigroup-invariant conductive swell lid thinning toward max(25 km, H_crust) (Detrick & Crough 1978).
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
        // Thermochemical cratonic keel erosion by plume & rift decompression magmatism (Buck 2004, 2006).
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
        // Net mantle-derived magmatic arc emplacement (excluding in-place basalt-to-felsic anatexis & TTG whose mass
        // is already accounted in pre-existing relaxed crust) partitions ~50% into deep Moho underplating (locally
        // compensated; Watts 2001 Ch. 5) and ~50% into upper-crustal volcanic edifice loading.
        if (addedMantleFelsicMassPerArea > 0.0) {
            columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[selfCell] += 0.5 * addedMantleFelsicMassPerArea;
        }
        // Archean TTG differentiation extracts felsic melt directly from high-degree mantle-derived Archean plateau
        // basalt, leaving a co-genetic depleted harzburgite cratonic root without waiting for prior continental
        // thickness (Jordan 1978; Lee, Luffi & Chin 2011; Bedard 2006); non-TTG arc magmatism scales keel maturity
        // smoothly with crustal thickness and hot Archean mantle T_m (smooth ramp across [1720 K, 1850 K]).
        const double archeanTtgFelsicMeters =
            std::min(addedFelsicMeters, (commitInputs.archeanCratonMassKilograms * inverseArea) / felsicDensity);
        const double otherAddedFelsicMeters = std::max(0.0, addedFelsicMeters - archeanTtgFelsicMeters);
        const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
        const double maturityWeight = (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
        const double highDegreeMeltingTemperatureWeight = math::evaluateSmoothStep(
            cratonicKeelFormationMinimumMantleTemperatureKelvin, cratonicKeelFormationFullMantleTemperatureKelvin,
            columns.mantleTemperatureKelvin[selfCell]);
        const double maximumFeasibleKeelMeters = std::min(
            maximumCratonicKeelThicknessMeters,
            std::max(0.0, planetColumns::maximumLithosphereThicknessMeters - updatedTotalCrustThicknessMeters));
        columns.cratonicKeelThicknessMeters[selfCell] = std::min(
            maximumFeasibleKeelMeters, columns.cratonicKeelThicknessMeters[selfCell] +
                                           cratonicKeelPerFelsicThicknessRatio * highDegreeMeltingTemperatureWeight *
                                               (archeanTtgFelsicMeters + maturityWeight * otherAddedFelsicMeters));
    }

    // Deep-Moho lower-crustal anatexis and Archean TTG crystallize as plutonic batholiths at depth (0.0 volcanic cone
    // growth); only subduction arc magma contributes its extrusive fraction (0.15; Crisp 1984; White et al. 2006).
    if (commitInputs.incomingArcFelsicMassKilograms > 0.0) {
        const double addedArcFelsicMeters = (commitInputs.incomingArcFelsicMassKilograms * inverseArea) / felsicDensity;
        columns.felsicVolcanicEdificeThicknessMeters[selfCell] =
            std::min(planetColumns::maximumVolcanicEdificeThicknessMeters,
                     columns.felsicVolcanicEdificeThicknessMeters[selfCell] +
                         subductionArcExtrusiveEdificeFraction * addedArcFelsicMeters);
    }
    // Edifices are already clamped above and resurfacing attenuates all lithology fractions identically; only when
    // basalt or felsic mass decreased can coarse + fine + soil exceed updated silicate mass.
    if (commitInputs.basaltChangeKilograms < 0.0 || commitInputs.felsicChangeKilograms < 0.0) {
        const double totalSiliciclastic = columns.coarseSiliciclasticMassKilograms[selfCell] +
                                          columns.fineSiliciclasticMassKilograms[selfCell] +
                                          columns.soilRegolithMassKilograms[selfCell];
        if (totalSiliciclastic > columns.basaltMassKilograms[selfCell] + columns.felsicMassKilograms[selfCell]) {
            planetColumns::clampColumnSiliciclasticSubPartition(columns, selfCell);
        }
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
    // Wipe surficial soil, biogenic reefs, and flora only on an actually thermally sterilized or molten-lid surface
    // (never on a cool ocean/continental skin sitting over deep radiogenic or lower-crustal partial melt; partial
    // ridge/subduction resurfacing already attenuated lithology proportionally above).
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
    return destroyedVegetationCarbonKilograms;
}

} // namespace derivean::simulation::columnTectonics::detail
