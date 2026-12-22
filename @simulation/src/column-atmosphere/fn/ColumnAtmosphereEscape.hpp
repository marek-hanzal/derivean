// Cohesive planetary atmospheric escape owner (340 lines): computes Ribas et al. (2005) solar XUV flux, cold-trap-
// gated dt-invariant hydrodynamic H2O escape, energy-bounded thermal Jeans & non-thermal escape (CO2, N2, SiO), and
// Shuvalov (2009) oblique impact atmospheric blowoff capped by Schlichting, Sari & Yalinewich (2015) tangent-plane cap.
#pragma once

#include "astronomy/solar/constant/ReferenceSolarConstant.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/ImpactAtmosphericErosionResult.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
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
           (presentSolarConstantWattsPerSquareMeter / astronomy::referencePresentSolarConstantWattsPerSquareMeter) *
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

    double usedWaterExtremeUltravioletFraction = 0.0;
    if (extremeUltravioletFlux > 0.0 && atmosphere.atmosphericWaterVaporMassKilograms > 0.0) {
        const double energyLimitedRateKilogramsPerSecond =
            (extremeUltravioletEscapeEfficiencyFactor * std::numbers::pi * planetRadiusMeters *
             extremeUltravioletFlux) /
            gravity;
        const double waterMoleFraction = std::clamp(waterMoles / totalMoles, 0.0, 1.0);
        const double coldTrapFactor = std::clamp(
            waterMoleFraction * (0.01 + 0.99 * math::evaluateSmoothStep(295.0, coldTrapReferenceTemperatureKelvin,
                                                                        meanSurfaceTemperature)),
            0.0, 1.0);
        usedWaterExtremeUltravioletFraction = coldTrapFactor;
        const double waterEscapeRateKilogramsPerSecond = energyLimitedRateKilogramsPerSecond * coldTrapFactor;
        if (waterEscapeRateKilogramsPerSecond > 0.0) {
            // Step-size-invariant coupled surface-water escape: while a condensed ocean reservoir persists it
            // replenishes saturated vapor at constant XUV loss rate; once depleted (or on dry worlds) remaining vapor
            // decays exponentially so single-step and subdivided multi-Myr losses agree identically.
            const double initialVaporMass = atmosphere.atmosphericWaterVaporMassKilograms;
            const double initialCondensedMass = std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms);
            double condensedLoss = 0.0;
            double remainingDurationSeconds = durationSeconds;
            if (initialCondensedMass > 0.0) {
                const double oceanDepletionSeconds = initialCondensedMass / waterEscapeRateKilogramsPerSecond;
                if (durationSeconds <= oceanDepletionSeconds) {
                    condensedLoss = std::min(initialCondensedMass, waterEscapeRateKilogramsPerSecond * durationSeconds);
                    remainingDurationSeconds = 0.0;
                } else {
                    condensedLoss = initialCondensedMass;
                    remainingDurationSeconds = std::max(0.0, durationSeconds - oceanDepletionSeconds);
                }
            }
            double vaporLoss = 0.0;
            if (remainingDurationSeconds > 0.0 && initialVaporMass > 0.0) {
                const double decayRatePerSecond = waterEscapeRateKilogramsPerSecond / initialVaporMass;
                vaporLoss = std::clamp(initialVaporMass * (-std::expm1(-decayRatePerSecond * remainingDurationSeconds)),
                                       0.0, initialVaporMass);
            }
            const double totalWaterLoss = condensedLoss + vaporLoss;
            if (totalWaterLoss > 0.0) {
                atmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, initialCondensedMass - condensedLoss);
                atmosphere.atmosphericWaterVaporMassKilograms = std::max(0.0, initialVaporMass - vaporLoss);
                atmosphere.cumulativeEscapedWaterMassKilograms += totalWaterLoss;
                totalEscapedMass += totalWaterLoss;
                totalEscapedEnthalpy +=
                    vaporLoss * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature) +
                    condensedLoss * computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature);
            }
        }
    }

    const double remainingWaterMoles =
        std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms) / waterMolarMassKilogramsPerMole;
    const double remainingTotalMoles =
        std::max(remainingWaterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles, 1.0e-30);
    const double totalHeavyMass = std::max(atmosphere.totalAtmosphericGasMassKilograms(), 1.0);
    const double effectiveExobaseTemperatureKelvin = std::max(nominalExobaseTemperatureKelvin, meanSurfaceTemperature);
    const double remainingExtremeUltravioletFraction = std::max(0.0, 1.0 - usedWaterExtremeUltravioletFraction);
    const auto applyHeavyGasEscape = [&](double& speciesMassKilograms, double& escapedLedgerKilograms,
                                         double speciesMoleFraction, double molarMassKilogramsPerMole,
                                         double speciesSpecificEnthalpyJoulesPerKilogram) noexcept {
        if (!(speciesMassKilograms > 0.0)) {
            return;
        }
        const double speciesMassShare = std::clamp(speciesMassKilograms / totalHeavyMass, 0.0, 1.0);
        // Strictly cap non-thermal solar-wind ion pickup by the remaining energy-limited XUV budget so low-gravity
        // worlds (g < 0.28 m/s^2) can never exceed 100% XUV energy conservation (Watson et al. 1981).
        const double nonThermalEnergyFraction =
            std::min(remainingExtremeUltravioletFraction,
                     1.5e-4 * std::pow(earthReferenceSurfaceGravityMetersPerSecondSquared / gravity, 2.5));
        const double nonThermalLossRateKilogramsPerSecond =
            (extremeUltravioletFlux > 0.0)
                ? (nonThermalEnergyFraction * extremeUltravioletEscapeEfficiencyFactor * std::numbers::pi *
                   planetRadiusMeters * extremeUltravioletFlux * speciesMassShare / gravity)
                : 0.0;
        const double thermalRateKilogramsPerSecond = computeThermalJeansMassLossRateKilogramsPerSecond(
            speciesMassKilograms, speciesMoleFraction, molarMassKilogramsPerMole, planetRadiusMeters, gravity,
            effectiveExobaseTemperatureKelvin);
        const double combinedRatePerSecond =
            (thermalRateKilogramsPerSecond + nonThermalLossRateKilogramsPerSecond) / speciesMassKilograms;
        const double lostMass = std::clamp(
            speciesMassKilograms * (-std::expm1(-combinedRatePerSecond * durationSeconds)), 0.0, speciesMassKilograms);
        if (lostMass > 0.0) {
            speciesMassKilograms -= lostMass;
            escapedLedgerKilograms += lostMass;
            totalEscapedMass += lostMass;
            totalEscapedEnthalpy += lostMass * speciesSpecificEnthalpyJoulesPerKilogram;
        }
    };

    applyHeavyGasEscape(
        atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.cumulativeEscapedCarbonDioxideMassKilograms,
        std::clamp(carbonDioxideMoles / remainingTotalMoles, 0.0, 1.0), carbonDioxideMolarMassKilogramsPerMole,
        carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperature);
    applyHeavyGasEscape(atmosphere.atmosphericNitrogenMassKilograms, atmosphere.cumulativeEscapedNitrogenMassKilograms,
                        std::clamp(nitrogenMoles / remainingTotalMoles, 0.0, 1.0), nitrogenMolarMassKilogramsPerMole,
                        nitrogenGasSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperature);
    applyHeavyGasEscape(
        atmosphere.atmosphericSilicateVaporMassKilograms, atmosphere.cumulativeEscapedSilicateVaporMassKilograms,
        std::clamp(silicateMoles / remainingTotalMoles, 0.0, 1.0), silicateVaporMolarMassKilogramsPerMole,
        computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature));

    const double clampedEscapedEnergy =
        std::min(totalEscapedEnthalpy, atmosphere.volatileAndAtmosphereInternalEnergyJoules);
    atmosphere.volatileAndAtmosphereInternalEnergyJoules -= clampedEscapedEnergy;
    atmosphere.cumulativeEscapedAtmosphericEnergyJoules += clampedEscapedEnergy;
    return totalEscapedMass;
}

// Applies Shuvalov (2009, MAPS 44, 1095-1105) 3D oblique SOVA hydrocode atmospheric impact erosion scaling
// capped by the Schlichting, Sari & Yalinewich (2015, Icarus 247) tangent-plane atmospheric cap
// M_cap = M_atm * H / (2 * R_p) and available mechanical escape energy
// (0.5 * m_eroded * v_esc^2 <= availableKineticEnergyJoules), then immediately refreshes derived atmospheric state.
// Hemispherical tangent-plane blowoff is azimuthally symmetric around the local surface normal with mean outward
// direction cosine <cos theta> = 0.5 (strictly satisfying Cauchy-Schwarz |p_atm| <= sqrt(2 * m_atm * E_atm) and zero
// radial torque r x p_atm = 0 about the planetary center).
[[nodiscard]] inline ImpactAtmosphericErosionResult applyImpactAtmosphericErosionKernel(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin = -1.0, bool deferRadiativeRefresh = false,
    double projectileMassKilograms = 0.0) noexcept {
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
    const double surfaceArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double scaleHeightMeters = std::clamp(atmosphere.scaleHeightMeters, 1000.0, 250'000.0);
    const double tangentCapMass = totalAtmosphericMass * std::min(0.5, scaleHeightMeters / (2.0 * planetRadiusMeters));
    const double surfaceAirDensityKilogramsPerCubicMeter = totalAtmosphericMass / (surfaceArea * scaleHeightMeters);
    const double projectileVolumeCubicMeters =
        (4.0 / 3.0) * std::numbers::pi * projectileRadiusMeters * projectileRadiusMeters * projectileRadiusMeters;
    const double effectiveProjectileMassKilograms =
        projectileMassKilograms > 0.0
            ? projectileMassKilograms
            : (projectileVolumeCubicMeters * planetColumns::referenceMantleDensityKilogramsPerCubicMeter);
    const double projectileDensityKilogramsPerCubicMeter =
        effectiveProjectileMassKilograms / std::max(projectileVolumeCubicMeters, 1.0e-12);
    const double targetDensityKilogramsPerCubicMeter = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double speedRatioSquared = (impactSpeedMetersPerSecond * impactSpeedMetersPerSecond) /
                                     (escapeVelocityMetersPerSecond * escapeVelocityMetersPerSecond);
    const double excessKineticFactor = std::max(0.0, speedRatioSquared - 1.0);
    const double diameterToScaleHeight = (2.0 * projectileRadiusMeters) / scaleHeightMeters;
    const double reducedDensityRatio =
        (projectileDensityKilogramsPerCubicMeter * targetDensityKilogramsPerCubicMeter) /
        std::max(surfaceAirDensityKilogramsPerCubicMeter *
                     (projectileDensityKilogramsPerCubicMeter + targetDensityKilogramsPerCubicMeter),
                 1.0e-30);
    // Shuvalov (2009) dimensionless erosional power xi = (D/H)^3 * ((v/v_esc)^2 - 1) *
    // (rho_i*rho_t)/(rho_0*(rho_i+rho_t)).
    const double erosionalPower = diameterToScaleHeight * diameterToScaleHeight * diameterToScaleHeight *
                                  excessKineticFactor * reducedDensityRatio;
    double erosionalEfficiency = 0.0;
    if (erosionalPower > 1.0) {
        const double baseTenLogarithmErosionalPower = std::min(std::log10(erosionalPower), 6.0);
        const double baseTenLogarithmErosionalPowerSquared =
            baseTenLogarithmErosionalPower * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalPowerCubed =
            baseTenLogarithmErosionalPowerSquared * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalPowerFourthPower =
            baseTenLogarithmErosionalPowerSquared * baseTenLogarithmErosionalPowerSquared;
        const double baseTenLogarithmErosionalPowerFifthPower =
            baseTenLogarithmErosionalPowerFourthPower * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalEfficiency =
            -6.375 + 5.239 * baseTenLogarithmErosionalPower - 2.121 * baseTenLogarithmErosionalPowerSquared +
            0.397 * baseTenLogarithmErosionalPowerCubed - 0.037 * baseTenLogarithmErosionalPowerFourthPower +
            0.0013 * baseTenLogarithmErosionalPowerFifthPower;
        erosionalEfficiency = std::pow(10.0, baseTenLogarithmErosionalEfficiency);
    } else if (erosionalPower > 0.0) {
        // Smooth C^0 tail below xi = 1 matching log10(chi_a(1)) = -6.375 without abrupt cutoff.
        constexpr double thresholdEfficiency = 4.216965034285822e-7; // 10^(-6.375)
        erosionalEfficiency = thresholdEfficiency * erosionalPower * erosionalPower;
    }
    const double rawErodedMass = effectiveProjectileMassKilograms * excessKineticFactor * erosionalEfficiency;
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
