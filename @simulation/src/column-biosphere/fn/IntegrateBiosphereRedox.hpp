// Cohesive global O2-C_org-CO2 biogeochemical redox ODE integrator (~290 lines): couples marine & terrestrial organic
// carbon burial, volcanic/hydrothermal/Fe2+ titration, oxidative kerogen weathering, and subduction redox recycling.
#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateChapmanOzoneColumn.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-biosphere/schema/ColumnBiosphereStepResult.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnBiosphere::detail {

struct BiosphereRedoxIntegrationInputs {
    double durationYears = 0.0;
    double areaScale = 1.0;
    double pressurePerKilogram = 0.0;
    double habitableSunlitOceanFraction = 0.0;
    double subaerialLandFraction = 0.0;
    double nutrientSupplyFactor = 1.0;
    double volcanicOxygenDemandRateKilogramsPerYear = 0.0;
    double totalSubductionDecayRate = 0.0;
    double stepWeatheredCarbonDioxideMassKilograms = 0.0;
    double terrestrialBurialBaseRateCarbonKilogramsPerYear = 0.0;
    double terrestrialBurialMeanAridityIndex = 1.0;
};

struct DaltonCarbonOxygenPressures {
    double carbonDioxidePascals = 0.0;
    double oxygenPascals = 0.0;
    double totalPressurePascals = 0.0;
};

[[nodiscard]] inline DaltonCarbonOxygenPressures evaluateCarbonDioxideAndOxygenPartialPressures(
    double carbonDioxideMassKilograms, double oxygenMassKilograms, double fixedOtherGasMassKilograms,
    double fixedOtherGasMoles, double pressurePerKilogram) noexcept {
    const double totalMass = carbonDioxideMassKilograms + oxygenMassKilograms + fixedOtherGasMassKilograms;
    if (!(totalMass > 0.0)) {
        return {};
    }
    const double carbonDioxideMoles =
        carbonDioxideMassKilograms / atmosphereState::carbonDioxideMolarMassKilogramsPerMole;
    const double oxygenMoles = oxygenMassKilograms / atmosphereState::oxygenMolarMassKilogramsPerMole;
    const double totalMoles = carbonDioxideMoles + oxygenMoles + fixedOtherGasMoles;
    if (!(totalMoles > 0.0)) {
        return {};
    }
    const double totalPressure = totalMass * pressurePerKilogram;
    return DaltonCarbonOxygenPressures{
        .carbonDioxidePascals = (carbonDioxideMoles / totalMoles) * totalPressure,
        .oxygenPascals = (oxygenMoles / totalMoles) * totalPressure,
        .totalPressurePascals = totalPressure,
    };
}

// Integrates the coupled global O2-C_org-CO2 redox ODE over substeps <= 0.25 Myr, returning exact diverted weathered
// carbonate mass [kg CO2] so callers keep spatial crust carbonate synchronized to machine precision.
[[nodiscard]] inline double integrateGlobalBiosphereRedox(atmosphereState::PlanetAtmosphereState& atmosphere,
                                                          const BiosphereRedoxIntegrationInputs& inputs,
                                                          ColumnBiosphereStepSummary& summary) noexcept {
    const double waterMass = std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms);
    const double nitrogenMass = std::max(0.0, atmosphere.atmosphericNitrogenMassKilograms);
    const double silicateMass = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);
    const double fixedOtherGasMass = waterMass + nitrogenMass + silicateMass;
    const double fixedOtherGasMoles = waterMass / atmosphereState::waterMolarMassKilogramsPerMole +
                                      nitrogenMass / atmosphereState::nitrogenMolarMassKilogramsPerMole +
                                      silicateMass / atmosphereState::silicateVaporMolarMassKilogramsPerMole;

    const std::uint32_t substepCount =
        std::clamp(static_cast<std::uint32_t>(std::ceil(inputs.durationYears / maximumBiosphereRedoxSubstepYears)), 1U,
                   maximumBiosphereRedoxSubsteps);
    const double substepYears = inputs.durationYears / static_cast<double>(substepCount);
    const double substepSubductionFraction =
        inputs.totalSubductionDecayRate > 0.0
            ? (1.0 - std::exp(-inputs.totalSubductionDecayRate / static_cast<double>(substepCount)))
            : 0.0;
    const double initialEquilibriumAtmosphericCarbonDioxide =
        std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms);
    double remainingStepWeatheredCarbonDioxide =
        std::min(std::max(0.0, inputs.stepWeatheredCarbonDioxideMassKilograms),
                 std::max(0.0, atmosphere.crustCarbonateCarbonDioxideMassKilograms));
    double divertedCarbonateTotal = 0.0;

    constexpr double carbonFraction = atmosphereState::carbonMassFractionOfCarbonDioxide;
    constexpr double oxygenFraction = atmosphereState::oxygenMassFractionOfCarbonDioxide;
    constexpr double carbonToOxygenRatio =
        atmosphereState::elementalCarbonMolarMassKilogramsPerMole / atmosphereState::oxygenMolarMassKilogramsPerMole;

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        const DaltonCarbonOxygenPressures preBurialPressures = evaluateCarbonDioxideAndOxygenPartialPressures(
            atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.atmosphericOxygenMassKilograms,
            fixedOtherGasMass, fixedOtherGasMoles, inputs.pressurePerKilogram);

        // 1. Marine + terrestrial oxygenic organic carbon burial (CO2 -> C_org + O2).
        double marineBurialRateCarbonKilogramsPerYear = 0.0;
        if (inputs.habitableSunlitOceanFraction > 0.0 && preBurialPressures.carbonDioxidePascals > 0.0) {
            const double carbonDioxideSubstrateFactor =
                preBurialPressures.carbonDioxidePascals /
                (preBurialPressures.carbonDioxidePascals + carbonDioxidePhotosynthesisHalfSaturationPascals);
            const double ironScavengingFactor =
                1.0 / (1.0 + preBurialPressures.oxygenPascals / anoxicIronPhosphateScavengingTransitionPascals);
            const double phosphorusAvailabilityFactor =
                1.0 - anoxicIronPhosphateScavengingReduction * ironScavengingFactor;
            const double oxicRemineralizationFactor =
                1.0 / (1.0 + oxicMarineRemineralizationSensitivity *
                                 (preBurialPressures.oxygenPascals / oxidativeWeatheringHalfSaturationOxygenPascals));
            marineBurialRateCarbonKilogramsPerYear =
                referenceMarineOrganicCarbonBurialRateKilogramsPerYear * inputs.areaScale *
                (inputs.habitableSunlitOceanFraction / referenceHabitableSunlitOceanFraction) *
                carbonDioxideSubstrateFactor * inputs.nutrientSupplyFactor * phosphorusAvailabilityFactor *
                oxicRemineralizationFactor;
        }
        double terrestrialBurialRateCarbonKilogramsPerYear = 0.0;
        if (inputs.terrestrialBurialBaseRateCarbonKilogramsPerYear > 0.0 &&
            preBurialPressures.carbonDioxidePascals > 0.0) {
            const double terrestrialCarbonDioxideFactor =
                evaluateTerrestrialCarbonDioxideProductivityFactor(preBurialPressures.carbonDioxidePascals);
            const double ozoneDobsonUnits = evaluateChapmanOzoneColumnDobsonUnits(preBurialPressures.oxygenPascals);
            const double ultravioletFactor = evaluateUltravioletOzoneShieldingFactor(ozoneDobsonUnits);
            const double oxygenMoleFraction =
                preBurialPressures.totalPressurePascals > 0.0
                    ? std::clamp(preBurialPressures.oxygenPascals / preBurialPressures.totalPressurePascals, 0.0, 1.0)
                    : 0.0;
            const double fireSurvival =
                evaluateWildfireSurvivalFactor(oxygenMoleFraction, inputs.terrestrialBurialMeanAridityIndex);
            const double peatFireSuppression =
                terrestrialPeatBurialWetMireRefugeFloor +
                (1.0 - terrestrialPeatBurialWetMireRefugeFloor) *
                    (1.0 - math::evaluateSmoothStep(terrestrialPeatBurialFireOnsetOxygenMoleFraction,
                                                    terrestrialPeatBurialFireSuppressionOxygenMoleFraction,
                                                    oxygenMoleFraction));
            const double peatCombustionFactor = fireSurvival * fireSurvival * peatFireSuppression;
            terrestrialBurialRateCarbonKilogramsPerYear = inputs.terrestrialBurialBaseRateCarbonKilogramsPerYear *
                                                          terrestrialCarbonDioxideFactor * ultravioletFactor *
                                                          peatCombustionFactor;
        }
        const double totalBurialRateCarbonKilogramsPerYear =
            marineBurialRateCarbonKilogramsPerYear + terrestrialBurialRateCarbonKilogramsPerYear;
        if (totalBurialRateCarbonKilogramsPerYear > 0.0) {
            const double desiredDrawdown = (totalBurialRateCarbonKilogramsPerYear / carbonFraction) * substepYears;
            const double availableAtmosphere = std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms);
            const double atmosphericExcess =
                std::max(0.0, availableAtmosphere - initialEquilibriumAtmosphericCarbonDioxide);
            const double takenFromExcess = std::min(desiredDrawdown, atmosphericExcess);
            const double remainingAfterExcess = std::max(0.0, desiredDrawdown - takenFromExcess);
            // Only the current step's freshly weathered CO2 flux can be partitioned between organic carbon burial and
            // inorganic carbonate deposition; pre-existing sedimentary limestone CaCO3 is never cannibalized into
            // C_org.
            const double availableStepWeatheredCarbonate =
                std::min(remainingStepWeatheredCarbonDioxide,
                         std::max(0.0, atmosphere.crustCarbonateCarbonDioxideMassKilograms));
            const double takenFromStepWeathered = std::min(remainingAfterExcess, availableStepWeatheredCarbonate);
            const double remainingAfterWeathered = std::max(0.0, remainingAfterExcess - takenFromStepWeathered);
            const double availableDirectAtmosphere = std::max(0.0, availableAtmosphere - takenFromExcess);
            double takenFromDirect = 0.0;
            if (remainingAfterWeathered > 0.0 && availableDirectAtmosphere > 0.0 &&
                preBurialPressures.carbonDioxidePascals > 0.0) {
                // Positivity-preserving backward-Euler Michaelis-Menten drawdown so coarse substeps never overshoot
                // atmospheric CO2 artificially to 0 Pa when direct atmospheric uptake approaches K_CO2.
                const double terrestrialShareForSaturation =
                    terrestrialBurialRateCarbonKilogramsPerYear / totalBurialRateCarbonKilogramsPerYear;
                const double effectiveHalfSaturationPascals =
                    (1.0 - terrestrialShareForSaturation) * carbonDioxidePhotosynthesisHalfSaturationPascals +
                    terrestrialShareForSaturation * terrestrialCarbonDioxideHalfSaturationPascals;
                const double halfSaturationMassKilograms =
                    availableDirectAtmosphere *
                    (effectiveHalfSaturationPascals / preBurialPressures.carbonDioxidePascals);
                const double saturatedDemandKilograms =
                    remainingAfterWeathered *
                    ((preBurialPressures.carbonDioxidePascals + effectiveHalfSaturationPascals) /
                     preBurialPressures.carbonDioxidePascals);
                const double linearCoefficient =
                    halfSaturationMassKilograms + saturatedDemandKilograms - availableDirectAtmosphere;
                const double discriminant = std::sqrt(linearCoefficient * linearCoefficient +
                                                      4.0 * availableDirectAtmosphere * halfSaturationMassKilograms);
                const double postDrawdownDirectAtmosphere =
                    linearCoefficient >= 0.0 ? ((2.0 * availableDirectAtmosphere * halfSaturationMassKilograms) /
                                                std::max(linearCoefficient + discriminant, 1.0e-30))
                                             : (0.5 * (-linearCoefficient + discriminant));
                takenFromDirect = std::clamp(availableDirectAtmosphere - postDrawdownDirectAtmosphere, 0.0,
                                             availableDirectAtmosphere);
            }
            const double takenFromAtmosphere = std::min(availableAtmosphere, takenFromExcess + takenFromDirect);
            const double totalCommittedCarbonDioxide = takenFromStepWeathered + takenFromAtmosphere;
            if (totalCommittedCarbonDioxide > 0.0) {
                const double buriedCarbon = totalCommittedCarbonDioxide * carbonFraction;
                const double producedOxygen = totalCommittedCarbonDioxide - buriedCarbon;
                const double terrestrialShare =
                    terrestrialBurialRateCarbonKilogramsPerYear / totalBurialRateCarbonKilogramsPerYear;
                atmosphere.crustCarbonateCarbonDioxideMassKilograms =
                    std::max(0.0, atmosphere.crustCarbonateCarbonDioxideMassKilograms - takenFromStepWeathered);
                remainingStepWeatheredCarbonDioxide =
                    std::max(0.0, remainingStepWeatheredCarbonDioxide - takenFromStepWeathered);
                divertedCarbonateTotal += takenFromStepWeathered;
                atmosphere.atmosphericCarbonDioxideMassKilograms =
                    std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms - takenFromAtmosphere);
                atmosphere.buriedOrganicCarbonMassKilograms += buriedCarbon;
                atmosphere.atmosphericOxygenMassKilograms += producedOxygen;
                summary.buriedOrganicCarbonMassKilograms += buriedCarbon;
                summary.terrestrialBuriedOrganicCarbonMassKilograms += buriedCarbon * terrestrialShare;
                summary.oxygenProducedMassKilograms += producedOxygen;
            }
        }

        // 2. Volcanic reduced gas + surface crustal Fe2+ reductant titration (atmospheric O2 -> crustal oxidized O2).
        if (atmosphere.atmosphericOxygenMassKilograms > 0.0) {
            const double titrationExponent =
                std::min(atmosphere.crustalOxidizedOxygenMassKilograms /
                             std::max(crustalFerrousTitrationCapacityKilograms * inputs.areaScale, 1.0),
                         60.0);
            const double crustalFerrousRateKilogramsPerYear =
                initialCrustalFerrousTitrationRateKilogramsPerYear * inputs.areaScale * std::exp(-titrationExponent);
            const double totalTitrationDemand =
                (inputs.volcanicOxygenDemandRateKilogramsPerYear + crustalFerrousRateKilogramsPerYear) * substepYears;
            const double titratedOxygen = std::min(atmosphere.atmosphericOxygenMassKilograms, totalTitrationDemand);
            if (titratedOxygen > 0.0) {
                atmosphere.atmosphericOxygenMassKilograms -= titratedOxygen;
                atmosphere.crustalOxidizedOxygenMassKilograms += titratedOxygen;
                summary.volcanicAndCrustalOxygenTitratedMassKilograms += titratedOxygen;
            }
        }

        // 3. Oxidative kerogen weathering & aerobic shelf sediment oxidation negative feedback (C_org + O2 -> CO2).
        const bool hasTemperateOxidativeSurface =
            inputs.subaerialLandFraction > 0.0 || inputs.habitableSunlitOceanFraction > 0.0;
        if (atmosphere.buriedOrganicCarbonMassKilograms > 0.0 && atmosphere.atmosphericOxygenMassKilograms > 0.0 &&
            hasTemperateOxidativeSurface) {
            const DaltonCarbonOxygenPressures postTitrationPressures = evaluateCarbonDioxideAndOxygenPartialPressures(
                atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.atmosphericOxygenMassKilograms,
                fixedOtherGasMass, fixedOtherGasMoles, inputs.pressurePerKilogram);
            if (postTitrationPressures.oxygenPascals > 0.0) {
                const double rootOxygenRatio =
                    std::sqrt(postTitrationPressures.oxygenPascals / oxidativeWeatheringHalfSaturationOxygenPascals);
                const double oxygenSaturationFactor = rootOxygenRatio / (1.0 + rootOxygenRatio);
                const double continentalExposureRatio =
                    std::clamp(inputs.subaerialLandFraction / oxidativeWeatheringReferenceLandFraction, 0.0, 2.5);
                const double effectiveOxidativeExposure =
                    marineShelfOxidativeExposureBaseline +
                    (1.0 - marineShelfOxidativeExposureBaseline) * continentalExposureRatio;
                const double oxidativeRateCarbonKilogramsPerYear = oxidativeKerogenWeatheringRateConstantPerYear *
                                                                   atmosphere.buriedOrganicCarbonMassKilograms *
                                                                   effectiveOxidativeExposure * oxygenSaturationFactor;
                const double desiredCarbonDioxideReturn =
                    (oxidativeRateCarbonKilogramsPerYear / carbonFraction) * substepYears;
                const double maximumFromCarbon = atmosphere.buriedOrganicCarbonMassKilograms / carbonFraction;
                const double maximumFromOxygen = atmosphere.atmosphericOxygenMassKilograms / oxygenFraction;
                const double boundedCarbonDioxideReturn =
                    std::min({desiredCarbonDioxideReturn, maximumFromCarbon, maximumFromOxygen});
                const double oxidizedCarbon =
                    std::min(atmosphere.buriedOrganicCarbonMassKilograms, boundedCarbonDioxideReturn * carbonFraction);
                const double consumedOxygen =
                    std::min(atmosphere.atmosphericOxygenMassKilograms, boundedCarbonDioxideReturn - oxidizedCarbon);
                const double returnedCarbonDioxide = oxidizedCarbon + consumedOxygen;
                if (returnedCarbonDioxide > 0.0) {
                    atmosphere.buriedOrganicCarbonMassKilograms -= oxidizedCarbon;
                    atmosphere.atmosphericOxygenMassKilograms -= consumedOxygen;
                    atmosphere.atmosphericCarbonDioxideMassKilograms += returnedCarbonDioxide;
                    summary.oxidativeWeatheringCarbonMassKilograms += oxidizedCarbon;
                }
            }
        }

        // 4. Oceanic subduction redox recycling: recombine paired buried C_org + crustal oxidized O2 into mantle CO2.
        if (substepSubductionFraction > 0.0 && atmosphere.buriedOrganicCarbonMassKilograms > 0.0 &&
            atmosphere.crustalOxidizedOxygenMassKilograms > 0.0) {
            const double candidateCarbon = atmosphere.buriedOrganicCarbonMassKilograms * substepSubductionFraction;
            const double candidateOxygen = atmosphere.crustalOxidizedOxygenMassKilograms * substepSubductionFraction;
            const double pairedCarbon = std::min(candidateCarbon, candidateOxygen * carbonToOxygenRatio);
            const double pairedCarbonDioxide = pairedCarbon / carbonFraction;
            const double subductedCarbon =
                std::min(atmosphere.buriedOrganicCarbonMassKilograms, pairedCarbonDioxide * carbonFraction);
            const double subductedOxygen =
                std::min(atmosphere.crustalOxidizedOxygenMassKilograms, pairedCarbonDioxide - subductedCarbon);
            const double mantleReturnCarbonDioxide = subductedCarbon + subductedOxygen;
            if (mantleReturnCarbonDioxide > 0.0) {
                atmosphere.buriedOrganicCarbonMassKilograms -= subductedCarbon;
                atmosphere.crustalOxidizedOxygenMassKilograms -= subductedOxygen;
                atmosphere.mantleCarbonDioxideMassKilograms += mantleReturnCarbonDioxide;
                summary.subductedRedoxCarbonDioxideMassKilograms += mantleReturnCarbonDioxide;
            }
        }
    }
    return divertedCarbonateTotal;
}

} // namespace derivean::simulation::columnBiosphere::detail
