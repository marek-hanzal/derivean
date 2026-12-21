// Cohesive planetary atmospheric escape owner (~260 lines): computes Ribas et al. (2005) solar XUV flux, cold-trap-
// gated energy-limited hydrodynamic escape, thermal Jeans & non-thermal escape, and tangent-plane hypervelocity
// impact atmospheric erosion with exact conserved mass/energy ledger updates.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/ImpactAtmosphericErosionResult.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnAtmosphere {

// Evaluates Ribas et al. (2005) solar extreme-ultraviolet flux [W/m^2] scaled to the planet's present solar constant.
[[nodiscard]] inline double computeSolarExtremeUltravioletFluxWattsPerSquareMeter(
    double presentSolarConstantWattsPerSquareMeter, double elapsedSeconds) noexcept {
    if (!(presentSolarConstantWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double presentAgeSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    const double effectiveAgeSeconds = std::max(elapsedSeconds, extremeUltravioletSaturationAgeSeconds);
    const double ageRatio = std::clamp(effectiveAgeSeconds / presentAgeSeconds, 1.0e-3, 10.0);
    return modernSolarExtremeUltravioletFluxAtOneAstronomicalUnitWattsPerSquareMeter *
           (presentSolarConstantWattsPerSquareMeter / 1361.0) *
           std::pow(ageRatio, -extremeUltravioletEvolutionPowerLawExponent);
}

// Evaluates thermal Jeans mass-loss rate [kg/s] from the unit-Knudsen exobase column
// M_exo,i = 4 * pi * R_p^2 * x_i * (mu_i / N_A) / sigma_coll (Catling & Zahnle 2009; Catling & Kasting 2017 Ch. 5).
[[nodiscard]] inline double computeThermalJeansMassLossRateKilogramsPerSecond(
    double speciesMassKilograms, double speciesMoleFraction, double molarMassKilogramsPerMole,
    double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared, double exobaseTemperatureKelvin) noexcept {
    if (!(speciesMassKilograms > 0.0) || !(speciesMoleFraction > 0.0) || !(molarMassKilogramsPerMole > 0.0) ||
        !(planetRadiusMeters > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(exobaseTemperatureKelvin > 0.0)) {
        return 0.0;
    }
    const double escapeVelocity = std::sqrt(2.0 * surfaceGravityMetersPerSecondSquared * planetRadiusMeters);
    const double jeansParameter = (molarMassKilogramsPerMole * escapeVelocity * escapeVelocity) /
                                  (2.0 * material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperatureKelvin);
    if (jeansParameter >= 80.0) {
        return 0.0;
    }
    const double thermalJeansFactor = (1.0 + jeansParameter) * std::exp(-jeansParameter);
    const double thermalSpeed =
        std::sqrt((2.0 * material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperatureKelvin) /
                  molarMassKilogramsPerMole);
    const double scaleHeightExobase = (material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperatureKelvin) /
                                      (molarMassKilogramsPerMole * surfaceGravityMetersPerSecondSquared);
    const double planetAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double moleculeMassKilograms = molarMassKilogramsPerMole / avogadroConstantPerMole;
    const double unitKnudsenExobaseMassKilograms =
        planetAreaSquareMeters * std::clamp(speciesMoleFraction, 0.0, 1.0) *
        (moleculeMassKilograms / nominalAtmosphericCollisionCrossSectionSquareMeters);
    const double effectiveExobaseMassKilograms = std::min(speciesMassKilograms, unitKnudsenExobaseMassKilograms);
    return effectiveExobaseMassKilograms * (thermalSpeed / (2.0 * std::sqrt(std::numbers::pi) * scaleHeightExobase)) *
           thermalJeansFactor;
}

// Applies XUV energy-limited hydrodynamic H2O escape (Watson et al. 1981; Ribas et al. 2005) and gravity-scaled
// thermal Jeans + non-thermal solar-wind ion pickup escape of heavy gases (Catling & Zahnle 2009), returning total
// escaped atmospheric mass [kg] and updating cumulative escaped mass & enthalpy ledgers identically.
inline double applySecularAtmosphericEscape(planetColumns::PlanetColumns& columns,
                                            const GlobalColumnSurfaceSummary& surface,
                                            const time::PhysicalInterval& interval) noexcept {
    auto& atmosphere = columns.atmosphere;
    const double durationSeconds = interval.durationSeconds.toDouble();
    const double midpointSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double meanSurfaceTemperature = std::max(surface.meanSurfaceTemperatureKelvin, 10.0);

    const double extremeUltravioletFlux = computeSolarExtremeUltravioletFluxWattsPerSquareMeter(
        columns.parameters.presentSolarConstantWattsPerSquareMeter, midpointSeconds);
    double totalEscapedMass = 0.0;
    double totalEscapedEnthalpy = 0.0;

    const double waterMoles =
        std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms) / waterMolarMassKilogramsPerMole;
    const double carbonDioxideMoles =
        std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms) / carbonDioxideMolarMassKilogramsPerMole;
    const double nitrogenMoles =
        std::max(0.0, atmosphere.atmosphericNitrogenMassKilograms) / nitrogenMolarMassKilogramsPerMole;
    const double silicateMoles =
        std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms) / silicateVaporMolarMassKilogramsPerMole;
    const double totalMoles = std::max(waterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles, 1.0e-30);

    if (extremeUltravioletFlux > 0.0 && atmosphere.atmosphericWaterVaporMassKilograms > 0.0) {
        const double energyLimitedRateKilogramsPerSecond =
            (extremeUltravioletEscapeEfficiencyFactor * std::numbers::pi * planetRadiusMeters *
             extremeUltravioletFlux) /
            gravity;
        const double waterMoleFraction = std::clamp(waterMoles / totalMoles, 0.0, 1.0);
        const double coldTrapFactor =
            std::clamp(waterMoleFraction * (0.01 + 0.99 * smoothStep(295.0, coldTrapReferenceTemperatureKelvin,
                                                                     meanSurfaceTemperature)),
                       0.0, 1.0);
        const double waterLoss = std::min(atmosphere.atmosphericWaterVaporMassKilograms,
                                          energyLimitedRateKilogramsPerSecond * coldTrapFactor * durationSeconds);
        if (waterLoss > 0.0) {
            atmosphere.atmosphericWaterVaporMassKilograms -= waterLoss;
            atmosphere.cumulativeEscapedWaterMassKilograms += waterLoss;
            totalEscapedMass += waterLoss;
            totalEscapedEnthalpy +=
                waterLoss * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature);
        }
    }

    const double remainingWaterMoles =
        std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms) / waterMolarMassKilogramsPerMole;
    const double remainingTotalMoles =
        std::max(remainingWaterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles, 1.0e-30);
    const double totalHeavyMass = std::max(atmosphere.totalAtmosphericGasMassKilograms(), 1.0);
    const auto applyHeavyGasEscape = [&](double& speciesMassKilograms, double& escapedLedgerKilograms,
                                         double speciesMoleFraction, double molarMassKilogramsPerMole,
                                         double specificHeatJoulesPerKilogramKelvin) noexcept {
        if (!(speciesMassKilograms > 0.0)) {
            return;
        }
        const double speciesMassShare = std::clamp(speciesMassKilograms / totalHeavyMass, 0.0, 1.0);
        const double gravityEscapeAmplification =
            std::pow(earthReferenceSurfaceGravityMetersPerSecondSquared / gravity, 2.5);
        const double nonThermalLossRateKilogramsPerSecond =
            (extremeUltravioletFlux > 0.0)
                ? (1.5e-4 * extremeUltravioletEscapeEfficiencyFactor * std::numbers::pi * planetRadiusMeters *
                   extremeUltravioletFlux * gravityEscapeAmplification * speciesMassShare / gravity)
                : 0.0;
        const double thermalRateKilogramsPerSecond = computeThermalJeansMassLossRateKilogramsPerSecond(
            speciesMassKilograms, speciesMoleFraction, molarMassKilogramsPerMole, planetRadiusMeters, gravity,
            nominalExobaseTemperatureKelvin);
        const double combinedRatePerSecond =
            (thermalRateKilogramsPerSecond + nonThermalLossRateKilogramsPerSecond) / speciesMassKilograms;
        const double lostMass = speciesMassKilograms * (1.0 - std::exp(-combinedRatePerSecond * durationSeconds));
        if (lostMass > 0.0) {
            speciesMassKilograms -= lostMass;
            escapedLedgerKilograms += lostMass;
            totalEscapedMass += lostMass;
            totalEscapedEnthalpy += lostMass * specificHeatJoulesPerKilogramKelvin * meanSurfaceTemperature;
        }
    };

    applyHeavyGasEscape(atmosphere.atmosphericCarbonDioxideMassKilograms,
                        atmosphere.cumulativeEscapedCarbonDioxideMassKilograms,
                        std::clamp(carbonDioxideMoles / remainingTotalMoles, 0.0, 1.0),
                        carbonDioxideMolarMassKilogramsPerMole, carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin);
    applyHeavyGasEscape(atmosphere.atmosphericNitrogenMassKilograms, atmosphere.cumulativeEscapedNitrogenMassKilograms,
                        std::clamp(nitrogenMoles / remainingTotalMoles, 0.0, 1.0), nitrogenMolarMassKilogramsPerMole,
                        nitrogenGasSpecificHeatJoulesPerKilogramKelvin);

    const double clampedEscapedEnergy =
        std::min(totalEscapedEnthalpy, atmosphere.volatileAndAtmosphereInternalEnergyJoules);
    atmosphere.volatileAndAtmosphereInternalEnergyJoules -= clampedEscapedEnergy;
    atmosphere.cumulativeEscapedAtmosphericEnergyJoules += clampedEscapedEnergy;
    return totalEscapedMass;
}

// Applies Schlichting, Sari & Yalinewich (2015) / Shuvalov (2009) geometric atmospheric-column impact erosion using
// exact projectile radius, capping removed mass both by the tangent-plane atmospheric cap and by available mechanical
// escape energy (0.5 * m_eroded * v_esc^2 <= availableKineticEnergyJoules), and immediately refreshes derived
// hydrostatic/Dalton atmospheric state so callers never observe stale pressures.
// Hemispherical tangent-plane blowoff is azimuthally symmetric around the local surface normal with mean outward
// direction cosine <cos theta> = 0.5 (strictly satisfying Cauchy-Schwarz |p_atm| <= sqrt(2 * m_atm * E_atm) and zero
// radial torque r x p_atm = 0 about the planetary center).
[[nodiscard]] inline ImpactAtmosphericErosionResult applyImpactAtmosphericErosionKernel(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin = -1.0, bool deferRadiativeRefresh = false) noexcept {
    ImpactAtmosphericErosionResult result{};
    auto& atmosphere = columns.atmosphere;
    if (!columns.parameters.enableAtmosphere || !(projectileRadiusMeters > 0.0) ||
        !(impactSpeedMetersPerSecond > escapeVelocityMetersPerSecond) || !(escapeVelocityMetersPerSecond > 0.0) ||
        !(availableKineticEnergyJoules > 0.0)) {
        return result;
    }
    const double totalAtmosphericMass = atmosphere.totalAtmosphericGasMassKilograms();
    if (!(totalAtmosphericMass > 0.0)) {
        return result;
    }
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double scaleHeightMeters = std::clamp(atmosphere.scaleHeightMeters, 1000.0, 250'000.0);
    const double tangentCapMass = totalAtmosphericMass * std::min(0.5, scaleHeightMeters / (2.0 * planetRadiusMeters));
    const double interceptedAtmosphereColumnMass =
        totalAtmosphericMass * std::min(0.5, (projectileRadiusMeters * projectileRadiusMeters) /
                                                 (4.0 * planetRadiusMeters * planetRadiusMeters));
    const double speedRatioSquared = (impactSpeedMetersPerSecond * impactSpeedMetersPerSecond) /
                                     (escapeVelocityMetersPerSecond * escapeVelocityMetersPerSecond);
    const double excessKineticFactor = std::max(0.0, speedRatioSquared - 1.0);
    const double scaleHeightBreakout = smoothStep(0.15, 1.0, projectileRadiusMeters / scaleHeightMeters);
    const double rawErodedMass = interceptedAtmosphereColumnMass * excessKineticFactor *
                                 (1.0 + projectileRadiusMeters / scaleHeightMeters) * scaleHeightBreakout;
    const double specificEscapeEnergyJoulesPerKilogram =
        0.5 * escapeVelocityMetersPerSecond * escapeVelocityMetersPerSecond;
    const double energyLimitedErodedMass = availableKineticEnergyJoules / specificEscapeEnergyJoulesPerKilogram;
    const double erodedMass =
        std::min({tangentCapMass, rawErodedMass, 0.25 * totalAtmosphericMass, energyLimitedErodedMass});
    if (!(erodedMass > 0.0)) {
        return result;
    }

    const double removeFraction = std::clamp(erodedMass / totalAtmosphericMass, 0.0, 0.25);
    const double removedWater = atmosphere.atmosphericWaterVaporMassKilograms * removeFraction;
    const double removedCarbonDioxide = atmosphere.atmosphericCarbonDioxideMassKilograms * removeFraction;
    const double removedNitrogen = atmosphere.atmosphericNitrogenMassKilograms * removeFraction;
    const double removedSilicate = atmosphere.atmosphericSilicateVaporMassKilograms * removeFraction;
    const double actualRemovedMass = removedWater + removedCarbonDioxide + removedNitrogen + removedSilicate;
    if (!(actualRemovedMass > 0.0)) {
        return result;
    }

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfaceArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double derivedTemperature = effectiveAtmosphereTemperatureKelvin > 0.0
                                          ? effectiveAtmosphereTemperatureKelvin
                                          : ((scaleHeightMeters * atmosphere.meanMolarMassKilogramsPerMole * gravity) /
                                             material::universalGasConstantJoulesPerMoleKelvin);
    const double meanAtmosphereTemperature = std::clamp(derivedTemperature, 50.0, 6000.0);
    const double removedEnthalpy =
        removedWater * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanAtmosphereTemperature) +
        removedCarbonDioxide * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * meanAtmosphereTemperature +
        removedNitrogen * nitrogenGasSpecificHeatJoulesPerKilogramKelvin * meanAtmosphereTemperature +
        removedSilicate * computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(meanAtmosphereTemperature);
    const double clampedRemovedEnergy = std::min(removedEnthalpy, atmosphere.volatileAndAtmosphereInternalEnergyJoules);

    atmosphere.atmosphericWaterVaporMassKilograms -= removedWater;
    atmosphere.atmosphericCarbonDioxideMassKilograms -= removedCarbonDioxide;
    atmosphere.atmosphericNitrogenMassKilograms -= removedNitrogen;
    atmosphere.atmosphericSilicateVaporMassKilograms -= removedSilicate;
    atmosphere.volatileAndAtmosphereInternalEnergyJoules -= clampedRemovedEnergy;

    atmosphere.cumulativeEscapedWaterMassKilograms += removedWater;
    atmosphere.cumulativeEscapedCarbonDioxideMassKilograms += removedCarbonDioxide;
    atmosphere.cumulativeEscapedNitrogenMassKilograms += removedNitrogen;
    atmosphere.cumulativeEscapedSilicateVaporMassKilograms += removedSilicate;
    atmosphere.cumulativeEscapedAtmosphericEnergyJoules += clampedRemovedEnergy;

    if (deferRadiativeRefresh) {
        refreshHydrostaticAtmosphereState(atmosphere, gravity, surfaceArea, meanAtmosphereTemperature);
    } else {
        refreshDerivedAtmosphereState(atmosphere, gravity, surfaceArea, meanAtmosphereTemperature);
    }

    result.erodedMassKilograms = actualRemovedMass;
    result.removedThermalEnthalpyJoules = clampedRemovedEnergy;
    result.mechanicalEscapeWorkJoules =
        std::min(availableKineticEnergyJoules, actualRemovedMass * specificEscapeEnergyJoulesPerKilogram);
    // Axisymmetric hemispherical tangent-plane cap: mean outward cosine = 0.5 -> |p_atm| = 0.5 * sqrt(2 * m * E).
    result.escapedLinearMomentumMagnitudeKilogramMetersPerSecond =
        0.5 * std::sqrt(std::max(0.0, 2.0 * actualRemovedMass * result.mechanicalEscapeWorkJoules));
    return result;
}

} // namespace derivean::simulation::columnAtmosphere
