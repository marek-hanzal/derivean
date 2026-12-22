// Cohesive bolide impact physics module (381 lines): smooth C^1 solid-crust load-bearing competence, authoritative
// ShearViscosity.cpp crustal relaxation viscosity, Collins (2005) atmospheric entry deceleration & airburst screening,
// reconciled Holsapple (1993) / Collins (2005) Pi-group scaling, exact 100% mass & kinetic-energy partition, and
// axisymmetric Melosh (1989) shock-pressure fracture attenuation.
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double evaluateEquationRelaxationViscosityPascalSeconds(
    const thermodynamics::MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    double solidusTemperatureKelvin, double liquidusTemperatureKelvin, double surfaceFluidMobilityFactor) noexcept {
    const double clampedPressure = std::max(pressurePascals, 0.0);
    const double safeTemperature = std::max(temperatureKelvin, rheology::minimumArrheniusTemperatureKelvin);
    const auto [equationSolidus, equationLiquidus] =
        thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedPressure);
    const double thermalLiquidFraction =
        std::clamp((safeTemperature - solidusTemperatureKelvin) /
                       std::max(liquidusTemperatureKelvin - solidusTemperatureKelvin, 50.0),
                   0.0, 1.0);
    const double equationLiquidFraction =
        std::clamp((safeTemperature - equationSolidus) / std::max(equationLiquidus - equationSolidus, 50.0), 0.0, 1.0);
    // Map surfaceFluidMobilityFactor (0.5 at crystal percolation threshold 0.40) continuously into equivalent
    // liquid fraction so Costa et al. (2009) erf softening in ShearViscosity.cpp matches surface mush mobility.
    const double mobilityEquivalentLiquidFraction = std::clamp(
        2.0 * equation.meltPercolationThreshold * std::clamp(surfaceFluidMobilityFactor, 0.0, 1.0), 0.0, 1.0);
    const double effectiveLiquidFraction =
        std::max({thermalLiquidFraction, equationLiquidFraction, mobilityEquivalentLiquidFraction});
    return rheology::computeEffectiveShearViscosityFromEquationOfState(equation, clampedPressure, safeTemperature,
                                                                       effectiveLiquidFraction);
}

} // namespace

double computeSolidCrustCompetenceFactor(double surfaceSkinTemperatureKelvin, double structuralSolidusTemperatureKelvin,
                                         double structuralLiquidusTemperatureKelvin,
                                         double surfaceFluidMobilityFactor) noexcept {
    const double safeSolidus = std::max(structuralSolidusTemperatureKelvin, 500.0);
    const double safeLiquidus = std::max(structuralLiquidusTemperatureKelvin, safeSolidus + 100.0);
    const double thermalCompetence =
        1.0 - evaluateCubicSmoothstep(safeSolidus, safeLiquidus, surfaceSkinTemperatureKelvin);
    const double mobilityCompetence =
        1.0 - evaluateCubicSmoothstep(solidCrustMobilityCompetenceStart, solidCrustMobilityCompetenceEnd,
                                      std::clamp(surfaceFluidMobilityFactor, 0.0, 1.0));
    return std::clamp(thermalCompetence * mobilityCompetence, 0.0, 1.0);
}

double computeCrustalRelaxationViscosityPascalSeconds(double targetRockDensityKilogramsPerCubicMeter,
                                                      double pressurePascals, double temperatureKelvin,
                                                      double solidusTemperatureKelvin, double liquidusTemperatureKelvin,
                                                      double surfaceFluidMobilityFactor) noexcept {
    const double density = std::clamp(targetRockDensityKilogramsPerCubicMeter, 2000.0, 4000.0);
    const auto blendLogViscosity = [&](const thermodynamics::MaterialEquationOfState& firstEquation,
                                       const thermodynamics::MaterialEquationOfState& secondEquation,
                                       double weight) noexcept -> double {
        const double clampedWeight = std::clamp(weight, 0.0, 1.0);
        if (clampedWeight <= 1.0e-6) {
            return evaluateEquationRelaxationViscosityPascalSeconds(firstEquation, pressurePascals, temperatureKelvin,
                                                                    solidusTemperatureKelvin, liquidusTemperatureKelvin,
                                                                    surfaceFluidMobilityFactor);
        }
        if (clampedWeight >= 1.0 - 1.0e-6) {
            return evaluateEquationRelaxationViscosityPascalSeconds(secondEquation, pressurePascals, temperatureKelvin,
                                                                    solidusTemperatureKelvin, liquidusTemperatureKelvin,
                                                                    surfaceFluidMobilityFactor);
        }
        const double firstViscosity = evaluateEquationRelaxationViscosityPascalSeconds(
            firstEquation, pressurePascals, temperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin,
            surfaceFluidMobilityFactor);
        const double secondViscosity = evaluateEquationRelaxationViscosityPascalSeconds(
            secondEquation, pressurePascals, temperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin,
            surfaceFluidMobilityFactor);
        const double safeFirst = std::max(firstViscosity, 1.0e-3);
        const double safeSecond = std::max(secondViscosity, 1.0e-3);
        const double blended =
            std::exp((1.0 - clampedWeight) * std::log(safeFirst) + clampedWeight * std::log(safeSecond));
        return std::isfinite(blended) ? std::min(blended, rheology::maximumShearViscosityPascalSeconds)
                                      : rheology::maximumShearViscosityPascalSeconds;
    };

    const double felsicDensity = thermodynamics::felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;
    const double basaltDensity = thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
    const double forsteriteDensity = thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter;
    const double eclogiteDensity = thermodynamics::eclogiteEquationOfState.referenceDensityKilogramsPerCubicMeter;

    if (density <= felsicDensity) {
        return evaluateEquationRelaxationViscosityPascalSeconds(thermodynamics::felsicEquationOfState, pressurePascals,
                                                                temperatureKelvin, solidusTemperatureKelvin,
                                                                liquidusTemperatureKelvin, surfaceFluidMobilityFactor);
    }
    if (density <= basaltDensity) {
        return blendLogViscosity(thermodynamics::felsicEquationOfState, thermodynamics::basaltEquationOfState,
                                 (density - felsicDensity) / (basaltDensity - felsicDensity));
    }
    if (density <= forsteriteDensity) {
        return blendLogViscosity(thermodynamics::basaltEquationOfState, thermodynamics::forsteriteEquationOfState,
                                 (density - basaltDensity) / (forsteriteDensity - basaltDensity));
    }
    return blendLogViscosity(thermodynamics::forsteriteEquationOfState, thermodynamics::eclogiteEquationOfState,
                             (density - forsteriteDensity) / (eclogiteDensity - forsteriteDensity));
}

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
    response.airburstAltitudeMeters = 0.0;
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

    // Reconciled Holsapple (1993) Table 1 competent-rock & Collins, Melosh & Marcus (2005) Eq. 21 Pi-group scaling:
    // pi_2 = g * a / v^2 (with radius a = L / 2) paired with Table 1 hard-rock K_2 = 1.0 (zero 3.22x mismatch).
    const double safeGravity = std::clamp(target.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double speedSquared = effectiveImpactSpeedMetersPerSecond * effectiveImpactSpeedMetersPerSecond;
    const double effectiveTargetStrengthPascals =
        std::max(target.targetCohesionPascals * (1.0 - 0.85 * std::clamp(target.localPlasticDamage, 0.0, 1.0)), 1.0e5);
    const double projectileRadiusMeters = 0.5 * projectileDiameterMeters;
    const double gravityParameterPi2 = (safeGravity * projectileRadiusMeters) / speedSquared;
    const double strengthParameterPi3 = effectiveTargetStrengthPascals / (targetDensity * speedSquared);
    const double strengthExponent = 0.5 * (2.0 + piGroupCouplingExponentMu);
    const double combinedPiParameter =
        gravityParameterPi2 + piGroupStrengthCouplingCoefficient * std::pow(strengthParameterPi3, strengthExponent);

    const double densityFactor = std::cbrt(bolide.projectileDensityKilogramsPerCubicMeter / targetDensity);
    const double angleFactor = std::cbrt(sineAngle);
    const double fullSolidTransientCraterDiameterMeters =
        piGroupTransientDiameterCoefficient * projectileDiameterMeters * densityFactor * angleFactor *
        std::pow(std::max(combinedPiParameter, 1.0e-18), -piGroupGravityExponentBeta);

    // Collins, Melosh & Marcus (2005) Eqs. 22 & 27 smooth simple-to-complex final rim diameter.
    const double transitionDiameterMeters = computeSimpleToComplexTransitionDiameterMeters(safeGravity);
    const double simpleFinalDiameterMeters = simpleRimToTransientDiameterRatio * fullSolidTransientCraterDiameterMeters;
    const double complexFinalDiameterMeters =
        complexRimToTransientDiameterCoefficient * fullSolidTransientCraterDiameterMeters *
        std::pow(std::max(fullSolidTransientCraterDiameterMeters / transitionDiameterMeters, 1.0),
                 complexRimTransientDiameterExponent - 1.0);
    const double complexityBlend = computeCraterComplexityBlend(simpleFinalDiameterMeters, safeGravity);
    const double fullSolidRawFinalRimDiameterMeters =
        (1.0 - complexityBlend) * simpleFinalDiameterMeters +
        complexityBlend * std::max(complexFinalDiameterMeters, simpleFinalDiameterMeters);
    // Catalog/mesh macro-basin diameter cap (300 km on Earth-sized planets) bounds baked/cataloged topography without
    // censoring the physical uncapped rawFinalRimDiameterMeters used for through-lithosphere plate cracking below.
    const double maximumPlanetaryBasinDiameterMeters =
        std::min(maximumMacroCraterDiameterMeters, 0.45 * std::max(target.planetRadiusMeters, 10'000.0));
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

    // Smooth through-lithosphere penetration ratio evaluated against uncapped rawFinalRimDiameterMeters:
    // triggersLithosphericPlateCracking is strictly a non-zero activation flag; actual damage starts smoothly at 0.0.
    const double minimumPenetrationDiameterMeters = giantImpactPlateCrackingMinimumDiameterToLithosphereRatio *
                                                    std::max(target.lithosphereThicknessMeters, 10'000.0);
    response.lithosphericPenetrationRatio = rawFinalRimDiameterMeters / std::max(minimumPenetrationDiameterMeters, 1.0);
    response.triggersLithosphericPlateCracking =
        rawFinalRimDiameterMeters > giantImpactPlateCrackingMinimumDiameterMeters &&
        response.lithosphericPenetrationRatio > 1.0 && peakShockPressurePascals > giantImpactShockPressureOnsetPascals;
    return response;
}

double evaluateGiantImpactCookieCrackDamage(double radialDistanceMeters, double /*azimuthRadians*/,
                                            double rimRadiusMeters, double projectileDiameterMeters,
                                            double peakShockPressurePascals, double targetYieldStressPascals,
                                            std::uint64_t /*impactFractureSeed*/, double lithosphericPenetrationRatio,
                                            double solidCrustCompetenceFactor) noexcept {
    const double clampedCompetence = std::clamp(solidCrustCompetenceFactor, 0.0, 1.0);
    if (!(rimRadiusMeters > 0.0) || !(radialDistanceMeters >= 0.0) || !(clampedCompetence > 0.0)) {
        return 0.0;
    }
    const double normalizedRadius = radialDistanceMeters / rimRadiusMeters;
    if (normalizedRadius >= giantImpactFractureOuterRadiusMultiple) {
        return 0.0;
    }

    // Smooth C^1 through-lithosphere onset starting continuously from exact 0.0 (eliminates 0 -> 0.98 cliff at 250 km
    // and 0.54 -> 0 cliff at D / (3.5 * H_lith) == 1.0).
    const double diameterRamp =
        evaluateCubicSmoothstep(giantImpactPlateCrackingMinimumDiameterMeters,
                                giantImpactPlateCrackingFullDiameterMeters, 2.0 * rimRadiusMeters);
    const double penetrationRamp =
        evaluateCubicSmoothstep(1.0, giantImpactPlateCrackingFullPenetrationRatio, lithosphericPenetrationRatio);
    const double peakShockRamp = evaluateCubicSmoothstep(giantImpactShockPressureOnsetPascals,
                                                         giantImpactShockPressureFullPascals, peakShockPressurePascals);
    const double throughLithosphereWeight = clampedCompetence * diameterRamp * penetrationRamp * peakShockRamp;
    if (!(throughLithosphereWeight > 0.0)) {
        return 0.0;
    }

    // Pure axisymmetric Melosh (1989) spherical shock-wave pressure attenuation outside the isobaric core (r_0 ~=
    // 0.5 * L_p): brittle damage rises smoothly from 0 at P(r) <= sigma_y to full dynamic Hugoniot-elastic-limit
    // shattering (~200 * sigma_y) without any procedural 4-ray radial cookie-cutter wedges.
    const double isobaricCoreRadiusMeters = std::max(0.5 * projectileDiameterMeters, 500.0);
    const double shockPressureAtRadiusPascals =
        peakShockPressurePascals *
        std::pow(isobaricCoreRadiusMeters / std::max(radialDistanceMeters, isobaricCoreRadiusMeters), 1.87);
    const double safeYieldStress = std::max(targetYieldStressPascals, 1.0e6);
    const double shockOverpressureRatio = shockPressureAtRadiusPascals / safeYieldStress;
    if (!(shockOverpressureRatio > 1.0)) {
        return 0.0;
    }

    const double logOverpressure = std::log(shockOverpressureRatio);
    static const double logShatteringMultiple = std::log(rockShockDynamicShatteringYieldMultiple);
    const double shockFractureFraction = evaluateCubicSmoothstep(0.0, logShatteringMultiple, logOverpressure);
    const double outerFootprintTaper = evaluateQuinticTaper(
        std::clamp((normalizedRadius - 2.5) / (giantImpactFractureOuterRadiusMultiple - 2.5), 0.0, 1.0));
    return std::clamp(0.98 * throughLithosphereWeight * shockFractureFraction * outerFootprintTaper, 0.0, 0.98);
}

} // namespace derivean::simulation::crustalImpacts
