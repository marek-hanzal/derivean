#include "crustal-impacts/fn/BolideImpactPhysics.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

BolideImpactSurfaceResponse computeBolideImpactResponse(const PhysicalBolideImpactEvent& bolide,
                                                        const LocalImpactTargetProperties& target) noexcept {
    BolideImpactSurfaceResponse response{};
    if (!(bolide.projectileMassKilograms > 0.0) || !(bolide.projectileDensityKilogramsPerCubicMeter > 0.0) ||
        !(bolide.impactSpeedMetersPerSecond > 0.0)) {
        return response;
    }

    const double projectileVolumeCubicMeters =
        bolide.projectileMassKilograms / bolide.projectileDensityKilogramsPerCubicMeter;
    const double projectileDiameterMeters = std::cbrt((6.0 * projectileVolumeCubicMeters) / std::numbers::pi);
    const double sineAngle = std::clamp(std::sin(bolide.impactAngleRadians), 1.0e-3, 1.0);
    const double kineticEnergyJoules = bolide.kineticEnergyJoules > 0.0
                                           ? bolide.kineticEnergyJoules
                                           : (0.5 * bolide.projectileMassKilograms * bolide.impactSpeedMetersPerSecond *
                                              bolide.impactSpeedMetersPerSecond);
    const double solidCrustCompetenceFactor = computeSolidCrustCompetenceFactor(
        target.surfaceSkinTemperatureKelvin, target.structuralSolidusTemperatureKelvin,
        target.structuralLiquidusTemperatureKelvin, target.surfaceFluidMobilityFactor);
    const double splashDispersalRadiusMeters = std::max(10.0 * projectileDiameterMeters, 5'000.0);

    // Physical atmospheric entry deceleration, stagnation ram-pressure fragmentation, and pancake airburst screening
    // (Chyba, Thomas & Zahnle 1993; Hills & Goda 1993; Collins, Melosh & Marcus 2005 Eqs. 7-18).
    // Exact vacuum invariance: when surfaceAtmosphericDensityKilogramsPerCubicMeter <= 0, entry is a pure pass-through.
    const BolideAtmosphericEntryResult atmosphericEntry = evaluateBolideAtmosphericEntry(
        bolide, target.surfaceAtmosphericDensityKilogramsPerCubicMeter, target.atmosphericScaleHeightMeters);
    if (atmosphericEntry.airburstOccurred) {
        response.hitSolidCrust = false;
        response.airburstOccurred = true;
        response.airburstAltitudeMeters = atmosphericEntry.airburstAltitudeMeters;
        response.surfaceImpactSpeedMetersPerSecond = 0.0;
        response.solidCrustCompetenceFactor = solidCrustCompetenceFactor;
        response.projectileDiameterMeters = projectileDiameterMeters;
        response.escapeMassFraction = 0.0;
        response.accretedMassKilograms = bolide.projectileMassKilograms;
        response.escapedMassKilograms = 0.0;
        response.accretedVolumeCubicMeters = projectileVolumeCubicMeters;
        response.deliveredKineticEnergyJoules = kineticEnergyJoules;
        response.surfaceDeliveredKineticEnergyJoules = 0.0;
        response.atmosphericHeatingEnergyJoules = atmosphericEntry.atmosphericHeatingEnergyJoules;
        response.dispersalRadiusMeters = std::max(atmosphericEntry.dispersionLengthMeters, splashDispersalRadiusMeters);
        return response;
    }

    const double effectiveImpactSpeedMetersPerSecond = atmosphericEntry.surfaceImpactSpeedMetersPerSecond;
    const double surfaceKineticEnergyJoules = atmosphericEntry.surfaceDeliveredKineticEnergyJoules;
    const double verticalSpeedMetersPerSecond = effectiveImpactSpeedMetersPerSecond * sineAngle;

    // Smooth impact-ejecta escape fraction (Melosh & Vickery 1989): near zero when v_i <= v_esc, rising smoothly
    // for hypervelocity impacts on low-escape-speed bodies. Exact mass conservation: accreted + escaped == total.
    const double safeEscapeSpeed = std::max(target.escapeVelocityMetersPerSecond, 100.0);
    const double speedToEscapeRatio = effectiveImpactSpeedMetersPerSecond / safeEscapeSpeed;
    const double escapeRamp = evaluateCubicSmoothstep(1.0, 4.0, speedToEscapeRatio);
    const double rawEscapeFactor = 0.02 * speedToEscapeRatio * speedToEscapeRatio;
    const double escapeMassFraction = std::clamp((rawEscapeFactor / (1.0 + rawEscapeFactor)) * escapeRamp, 0.0, 0.50);

    const double accretedMassKilograms = (1.0 - escapeMassFraction) * bolide.projectileMassKilograms;
    const double escapedMassKilograms = std::max(0.0, bolide.projectileMassKilograms - accretedMassKilograms);
    const double accretedVolumeCubicMeters = accretedMassKilograms / bolide.projectileDensityKilogramsPerCubicMeter;

    // Planar-impact impedance-match shock pressure P_0 = rho_t * u_p * (c_0 + s * u_p) (Melosh 1989 Ch. 4).
    const double targetDensity = std::max(target.targetDensityKilogramsPerCubicMeter, 500.0);
    const double particleSpeedMetersPerSecond =
        verticalSpeedMetersPerSecond /
        (1.0 + std::sqrt(targetDensity / bolide.projectileDensityKilogramsPerCubicMeter));
    const double peakShockPressurePascals =
        targetDensity * particleSpeedMetersPerSecond *
        (silicateShockSoundSpeedMetersPerSecond + silicateShockHugoniotSlope * particleSpeedMetersPerSecond);

    // Complete 100% kinetic-energy partition (O'Keefe & Ahrens 1977; Pierazzo & Melosh 2000; Teanby & Wookey 2011):
    //   shockThermal + seismicRadiated + ejectaAndExcavation + escapedEjecta + atmosphericHeating == kineticEnergy.
    const double escapedEjectaKineticEnergyJoules =
        std::min(surfaceKineticEnergyJoules, 0.5 * escapedMassKilograms * safeEscapeSpeed * safeEscapeSpeed);
    const double planetRetainedKineticEnergyJoules =
        std::max(0.0, surfaceKineticEnergyJoules - escapedEjectaKineticEnergyJoules);
    const double thermalCouplingFraction = 0.35 * (0.40 + 0.60 * sineAngle);
    const double shockThermalEnergyJoules =
        std::min(planetRetainedKineticEnergyJoules, thermalCouplingFraction * surfaceKineticEnergyJoules);
    const double remainingAfterThermalJoules =
        std::max(0.0, planetRetainedKineticEnergyJoules - shockThermalEnergyJoules);
    const double seismicRadiatedEnergyJoules = std::min(
        remainingAfterThermalJoules, impactSeismicRadiatedEnergyEfficiency * planetRetainedKineticEnergyJoules);
    const double ejectaAndExcavationEnergyJoules =
        std::max(0.0, remainingAfterThermalJoules - seismicRadiatedEnergyJoules);

    response.solidCrustCompetenceFactor = solidCrustCompetenceFactor;
    response.hitSolidCrust = (solidCrustCompetenceFactor > 0.0);
    response.airburstOccurred = false;
    response.airburstAltitudeMeters = std::max(0.0, atmosphericEntry.airburstAltitudeMeters);
    response.surfaceImpactSpeedMetersPerSecond = effectiveImpactSpeedMetersPerSecond;
    response.projectileDiameterMeters = projectileDiameterMeters;
    response.escapeMassFraction = escapeMassFraction;
    response.accretedMassKilograms = accretedMassKilograms;
    response.escapedMassKilograms = escapedMassKilograms;
    response.accretedVolumeCubicMeters = accretedVolumeCubicMeters;
    response.deliveredKineticEnergyJoules = kineticEnergyJoules;
    response.surfaceDeliveredKineticEnergyJoules = surfaceKineticEnergyJoules;
    response.atmosphericHeatingEnergyJoules = atmosphericEntry.atmosphericHeatingEnergyJoules;
    response.shockThermalEnergyJoules = shockThermalEnergyJoules;
    response.impactMeltEnthalpyJoules = 0.0;
    response.residualShockHeatEnergyJoules = shockThermalEnergyJoules;
    response.seismicRadiatedEnergyJoules = seismicRadiatedEnergyJoules;
    response.ejectaAndExcavationEnergyJoules = ejectaAndExcavationEnergyJoules;
    response.escapedEjectaKineticEnergyJoules = escapedEjectaKineticEnergyJoules;
    response.peakShockPressurePascals = peakShockPressurePascals;

    if (!(solidCrustCompetenceFactor > 0.0) ||
        effectiveImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
        // Fully molten magma ocean OR sub-hypervelocity atmospherically braked meteorite fall: accreted mass &
        // residual thermal energy are conserved without excavating a hypervelocity shock crater or cracking plates.
        response.dispersalRadiusMeters = splashDispersalRadiusMeters;
        return response;
    }

    // Reconciled Holsapple (1993) Table 1 competent-rock & Collins, Melosh & Marcus (2005) Eqs. 21, 22 & 27 Pi-group
    // scaling via the canonical helper in ImpactCraterScaling.hpp.
    const double effectiveTargetStrengthPascals =
        std::max(target.targetCohesionPascals * (1.0 - 0.85 * std::clamp(target.localPlasticDamage, 0.0, 1.0)), 1.0e5);
    const PiGroupCraterDiameterScaling diameterScaling = computePiGroupCraterDiameterScaling(
        projectileDiameterMeters, bolide.projectileDensityKilogramsPerCubicMeter, targetDensity,
        target.surfaceGravityMetersPerSecondSquared, effectiveImpactSpeedMetersPerSecond, sineAngle,
        effectiveTargetStrengthPascals);
    const double fullSolidTransientCraterDiameterMeters = diameterScaling.transientCraterDiameterMeters;
    const double complexityBlend = diameterScaling.complexityBlend;
    const double fullSolidRawFinalRimDiameterMeters = diameterScaling.rawFinalRimDiameterMeters;
    // Physical planetary basin diameter bound (0.45 * R_planet, ~2,867 km on Earth): unlocks resolved L5/L6 giant
    // impact basins without the artificial 300 km ceiling while preventing single basins from swallowing the globe.
    const double maximumPlanetaryBasinDiameterMeters =
        maximumPlanetaryBasinDiameterRadiusFraction * std::max(target.planetRadiusMeters, 10'000.0);
    const double fullSolidFinalRimDiameterMeters =
        std::clamp(fullSolidRawFinalRimDiameterMeters, 1.0, std::max(maximumPlanetaryBasinDiameterMeters, 1.0));

    // Smoothly attenuate retained solid cavity diameter and new solid-to-melt enthalpy with solidCrustCompetenceFactor
    // across [T_solidus, T_liquidus] and fluidMobility [0.25, 0.75] (zero discontinuity at 1,320 K or 0.5 mobility).
    const double transientCraterDiameterMeters = solidCrustCompetenceFactor * fullSolidTransientCraterDiameterMeters;
    const double rawFinalRimDiameterMeters = solidCrustCompetenceFactor * fullSolidRawFinalRimDiameterMeters;
    const double finalRimDiameterMeters = solidCrustCompetenceFactor * fullSolidFinalRimDiameterMeters;

    // Pierazzo, Vickery & Melosh (1997) / Pierazzo & Melosh (2000) adiabatic-release shock melting on solid rock,
    // with exact energy conservation: impactMeltEnthalpyJoules + residualShockHeatEnergyJoules == shockThermalEnergy.
    const double equilibriumMeltEnthalpyJoulesPerKilogram = std::max(
        std::max(target.targetSpecificHeatJoulesPerKilogramKelvin, 100.0) *
                std::max(target.structuralLiquidusTemperatureKelvin - target.surfaceSkinTemperatureKelvin, 0.0) +
            std::max(target.targetLatentHeatJoulesPerKilogram, 1.0e4),
        1.0e5);
    const double effectiveShockMeltEnergyJoulesPerKilogram =
        pierazzoShockMeltEnergyMultiplier * equilibriumMeltEnthalpyJoulesPerKilogram;
    const double effectiveShockSpeedMetersPerSecond =
        effectiveImpactSpeedMetersPerSecond * std::pow(sineAngle, shockMeltingObliqueVelocityExponent);
    const double meltOnsetFactor =
        evaluateCubicSmoothstep(shockMeltingOnsetEffectiveSpeedMetersPerSecond,
                                shockMeltingFullEffectiveSpeedMetersPerSecond, effectiveShockSpeedMetersPerSecond);
    const double shockMeltEnergyBudgetJoules = 0.65 * meltOnsetFactor * shockThermalEnergyJoules;
    const double transientBowlVolumeCubicMeters =
        transientBowlVolumeGeometricFactor * fullSolidTransientCraterDiameterMeters *
        fullSolidTransientCraterDiameterMeters * fullSolidTransientCraterDiameterMeters;
    const double energyLimitedMeltVolumeCubicMeters =
        shockMeltEnergyBudgetJoules / (targetDensity * effectiveShockMeltEnergyJoulesPerKilogram);
    const double thermodynamicCeilingVolumeCubicMeters =
        shockThermalEnergyJoules / (targetDensity * equilibriumMeltEnthalpyJoulesPerKilogram);
    const double fullSolidMeltVolumeCubicMeters =
        std::min({energyLimitedMeltVolumeCubicMeters, thermodynamicCeilingVolumeCubicMeters,
                  0.60 * transientBowlVolumeCubicMeters});
    const double impactMeltVolumeCubicMeters = solidCrustCompetenceFactor * fullSolidMeltVolumeCubicMeters;
    const double impactMeltEnthalpyJoules =
        std::min(shockThermalEnergyJoules,
                 impactMeltVolumeCubicMeters * targetDensity * equilibriumMeltEnthalpyJoulesPerKilogram);
    const double residualShockHeatEnergyJoules = std::max(0.0, shockThermalEnergyJoules - impactMeltEnthalpyJoules);

    const double outerMultiple = computeEjectaOuterRadiusMultiple(complexityBlend);
    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(bolide.impactAngleRadians, complexityBlend);
    const double fullSolidDispersalRadiusMeters =
        0.5 * fullSolidFinalRimDiameterMeters * outerMultiple * semiMajorFactor;
    response.transientCraterDiameterMeters = transientCraterDiameterMeters;
    response.rawFinalRimDiameterMeters = rawFinalRimDiameterMeters;
    response.finalRimDiameterMeters = finalRimDiameterMeters;
    response.impactMeltEnthalpyJoules = impactMeltEnthalpyJoules;
    response.residualShockHeatEnergyJoules = residualShockHeatEnergyJoules;
    response.impactMeltVolumeCubicMeters = impactMeltVolumeCubicMeters;
    response.dispersalRadiusMeters =
        splashDispersalRadiusMeters +
        solidCrustCompetenceFactor * (fullSolidDispersalRadiusMeters - splashDispersalRadiusMeters);

    // Physical through-lithosphere transient-cavity penetration ratio d_tc / H_lith (Melosh 1989 Ch. 5 & 7; O'Neill
    // et al. 2017): thin Hadean lithosphere cracks cleanly for smaller basin impactors while thick cratonic keels
    // resist without a hardcoded Earth-only 380-500 km threshold.
    const double transientDepthMeters = transientCraterDiameterMeters / (2.0 * std::numbers::sqrt2);
    response.lithosphericPenetrationRatio =
        transientDepthMeters /
        std::max(target.lithosphereThicknessMeters, minimumPlateCrackingLithosphereThicknessMeters);
    response.triggersLithosphericPlateCracking =
        response.lithosphericPenetrationRatio > 1.0 && peakShockPressurePascals > giantImpactShockPressureOnsetPascals;
    return response;
}

} // namespace derivean::simulation::crustalImpacts
