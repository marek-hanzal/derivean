#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"

#include "astronomy/solar/constant/ReferenceSolarConstant.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnAtmosphere {

double computeSolarExtremeUltravioletFluxWattsPerSquareMeter(double presentSolarConstantWattsPerSquareMeter,
                                                             double elapsedSeconds) noexcept {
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

double computeThermalJeansMassLossRateKilogramsPerSecond(double speciesMassKilograms, double speciesMoleFraction,
                                                         double molarMassKilogramsPerMole, double planetRadiusMeters,
                                                         double surfaceGravityMetersPerSecondSquared,
                                                         double exobaseTemperatureKelvin) noexcept {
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

double applySecularAtmosphericEscape(planetColumns::PlanetColumns& columns, const GlobalColumnSurfaceSummary& surface,
                                     const time::PhysicalInterval& interval, core::WorkQueue* workQueue,
                                     double* postEscapeSpatialWaterMassOut, double* postEscapeSpatialIceMassOut) {
    if (postEscapeSpatialWaterMassOut != nullptr) {
        *postEscapeSpatialWaterMassOut = surface.totalSpatialSurfaceWaterMassKilograms;
    }
    if (postEscapeSpatialIceMassOut != nullptr) {
        *postEscapeSpatialIceMassOut = surface.totalSpatialSurfaceIceMassKilograms;
    }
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
    const double oxygenMoles =
        std::max(0.0, atmosphere.atmosphericOxygenMassKilograms) / oxygenMolarMassKilogramsPerMole;
    const double silicateMoles =
        std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms) / silicateVaporMolarMassKilogramsPerMole;
    const double totalMoles =
        std::max(waterMoles + carbonDioxideMoles + nitrogenMoles + oxygenMoles + silicateMoles, 1.0e-30);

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
            const double initialBufferMass = std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms);
            const double initialSpatialMass = std::max(0.0, surface.totalSpatialSurfaceWaterMassKilograms);
            const double initialCondensedMass = initialBufferMass + initialSpatialMass;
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
            const double bufferLoss = std::min(initialBufferMass, condensedLoss);
            const double requestedSpatialLoss = std::max(0.0, condensedLoss - bufferLoss);
            const double spatialLoss = requestedSpatialLoss > 0.0
                                           ? columnHydrosphere::withdrawSpatialSurfaceWaterMassKilograms(
                                                 columns, requestedSpatialLoss, workQueue)
                                           : 0.0;
            double remainingSpatialIceMass = surface.totalSpatialSurfaceIceMassKilograms;
            if (spatialLoss > 0.0) {
                remainingSpatialIceMass = columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns, workQueue);
                if (postEscapeSpatialWaterMassOut != nullptr) {
                    *postEscapeSpatialWaterMassOut =
                        columnHydrosphere::sumTotalSpatialSurfaceWaterEquivalentMassKilograms(columns, workQueue);
                }
                if (postEscapeSpatialIceMassOut != nullptr) {
                    *postEscapeSpatialIceMassOut = remainingSpatialIceMass;
                }
            }
            const double lostIceMass =
                spatialLoss > 0.0 ? std::clamp(surface.totalSpatialSurfaceIceMassKilograms - remainingSpatialIceMass,
                                               0.0, spatialLoss)
                                  : 0.0;
            const double actualCondensedLoss = bufferLoss + spatialLoss;
            const double totalWaterLoss = actualCondensedLoss + vaporLoss;
            if (totalWaterLoss > 0.0) {
                atmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, initialBufferMass - bufferLoss);
                atmosphere.atmosphericWaterVaporMassKilograms = std::max(0.0, initialVaporMass - vaporLoss);
                atmosphere.cumulativeEscapedWaterMassKilograms += totalWaterLoss;
                totalEscapedMass += totalWaterLoss;
                const double condensedLiquidEnthalpy =
                    actualCondensedLoss *
                    computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature);
                const double iceFusionOffset =
                    std::min(lostIceMass * waterLatentHeatOfFusionJoulesPerKilogram, condensedLiquidEnthalpy);
                totalEscapedEnthalpy +=
                    vaporLoss * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperature) +
                    (condensedLiquidEnthalpy - iceFusionOffset);
            }
        }
    }

    const double remainingWaterMoles =
        std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms) / waterMolarMassKilogramsPerMole;
    const double remainingTotalMoles =
        std::max(remainingWaterMoles + carbonDioxideMoles + nitrogenMoles + oxygenMoles + silicateMoles, 1.0e-30);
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
    applyHeavyGasEscape(atmosphere.atmosphericOxygenMassKilograms, atmosphere.cumulativeEscapedOxygenMassKilograms,
                        std::clamp(oxygenMoles / remainingTotalMoles, 0.0, 1.0), oxygenMolarMassKilogramsPerMole,
                        oxygenGasSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperature);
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

} // namespace derivean::simulation::columnAtmosphere
