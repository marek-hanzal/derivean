#include "crustal-impacts/fn/BolideImpactPhysics.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <algorithm>
#include <array>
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
    const double verticalSpeedMetersPerSecond = bolide.impactSpeedMetersPerSecond * sineAngle;
    const double kineticEnergyJoules = bolide.kineticEnergyJoules > 0.0
                                           ? bolide.kineticEnergyJoules
                                           : (0.5 * bolide.projectileMassKilograms * bolide.impactSpeedMetersPerSecond *
                                              bolide.impactSpeedMetersPerSecond);

    // Smooth impact-ejecta escape fraction (Melosh & Vickery 1989): near zero when v_i <= v_esc, rising smoothly
    // for hypervelocity impacts on low-escape-speed bodies.
    const double safeEscapeSpeed = std::max(target.escapeVelocityMetersPerSecond, 100.0);
    const double speedToEscapeRatio = bolide.impactSpeedMetersPerSecond / safeEscapeSpeed;
    const double escapeRamp = evaluateCubicSmoothstep(1.0, 4.0, speedToEscapeRatio);
    const double rawEscapeFactor = 0.02 * speedToEscapeRatio * speedToEscapeRatio;
    const double escapeMassFraction = std::clamp((rawEscapeFactor / (1.0 + rawEscapeFactor)) * escapeRamp, 0.0, 0.50);

    const double accretedMassKilograms = (1.0 - escapeMassFraction) * bolide.projectileMassKilograms;
    const double accretedVolumeCubicMeters = accretedMassKilograms / bolide.projectileDensityKilogramsPerCubicMeter;

    // Planar-impact impedance-match shock pressure P_0 = rho_t * u_p * (c_0 + s * u_p) (Melosh 1989 Ch. 4).
    const double targetDensity = std::max(target.targetDensityKilogramsPerCubicMeter, 500.0);
    const double particleSpeedMetersPerSecond =
        verticalSpeedMetersPerSecond /
        (1.0 + std::sqrt(targetDensity / bolide.projectileDensityKilogramsPerCubicMeter));
    const double peakShockPressurePascals =
        targetDensity * particleSpeedMetersPerSecond *
        (silicateShockSoundSpeedMetersPerSecond + silicateShockHugoniotSlope * particleSpeedMetersPerSecond);

    // Shock waste-heat coupling (O'Keefe & Ahrens 1977; Pierazzo & Melosh 2000; Abramov et al. 2012):
    // applies identically on both solid crust and molten magma oceans so impact thermal energy is always accounted.
    const double thermalCouplingFraction = 0.35 * (0.40 + 0.60 * sineAngle);
    const double shockThermalEnergyJoules = thermalCouplingFraction * kineticEnergyJoules;

    response.projectileDiameterMeters = projectileDiameterMeters;
    response.escapeMassFraction = escapeMassFraction;
    response.accretedMassKilograms = accretedMassKilograms;
    response.accretedVolumeCubicMeters = accretedVolumeCubicMeters;
    response.deliveredKineticEnergyJoules = kineticEnergyJoules;
    response.shockThermalEnergyJoules = shockThermalEnergyJoules;
    response.impactMeltEnthalpyJoules = 0.0;
    response.residualShockHeatEnergyJoules = shockThermalEnergyJoules;
    response.peakShockPressurePascals = peakShockPressurePascals;
    // A solid structural crater requires BOTH a sub-solidus skin AND a mechanically locked crust (fluidMobility < 0.5)
    // so a centimeter-thin chilled crust floating over a super-percolation molten magma ocean cannot record a deep
    // solid crater bowl.
    response.hitSolidCrust = (target.surfaceSkinTemperatureKelvin < target.structuralSolidusTemperatureKelvin) &&
                             (target.surfaceFluidMobilityFactor < 0.5);

    if (!response.hitSolidCrust) {
        // Molten magma ocean: full accreted mass & shock thermal energy are absorbed over the splash footprint,
        // while zero solid crater topography or brittle plate cracking survives.
        response.dispersalRadiusMeters = std::max(10.0 * projectileDiameterMeters, 5'000.0);
        return response;
    }

    // Holsapple (1993) / Schmidt & Housen (1987) / Collins, Melosh & Marcus (2005) Eq. 21 unified gravity-strength
    // Pi-group transient crater diameter scaling.
    const double safeGravity = std::clamp(target.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double speedSquared = bolide.impactSpeedMetersPerSecond * bolide.impactSpeedMetersPerSecond;
    const double effectiveTargetStrengthPascals =
        std::max(target.targetCohesionPascals * (1.0 - 0.85 * std::clamp(target.localPlasticDamage, 0.0, 1.0)), 1.0e5);
    const double gravityParameterPi2 = (1.61 * safeGravity * projectileDiameterMeters) / speedSquared;
    const double strengthParameterPi3 = effectiveTargetStrengthPascals / (targetDensity * speedSquared);
    const double strengthExponent = 0.5 * (2.0 + piGroupCouplingExponentMu);
    const double combinedPiParameter =
        gravityParameterPi2 + piGroupStrengthCouplingCoefficient * std::pow(strengthParameterPi3, strengthExponent);

    const double densityFactor = std::cbrt(bolide.projectileDensityKilogramsPerCubicMeter / targetDensity);
    const double angleFactor = std::cbrt(sineAngle);
    const double transientCraterDiameterMeters =
        piGroupTransientDiameterCoefficient * projectileDiameterMeters * densityFactor * angleFactor *
        std::pow(std::max(combinedPiParameter, 1.0e-18), -piGroupGravityExponentBeta);

    // Collins, Melosh & Marcus (2005) Eqs. 22 & 27 smooth simple-to-complex final rim diameter.
    const double transitionDiameterMeters = computeSimpleToComplexTransitionDiameterMeters(safeGravity);
    const double simpleFinalDiameterMeters = simpleRimToTransientDiameterRatio * transientCraterDiameterMeters;
    const double complexFinalDiameterMeters =
        complexRimToTransientDiameterCoefficient * transientCraterDiameterMeters *
        std::pow(std::max(transientCraterDiameterMeters / transitionDiameterMeters, 1.0),
                 complexRimTransientDiameterExponent - 1.0);
    const double complexityBlend = computeCraterComplexityBlend(simpleFinalDiameterMeters, safeGravity);
    const double rawFinalRimDiameterMeters =
        (1.0 - complexityBlend) * simpleFinalDiameterMeters +
        complexityBlend * std::max(complexFinalDiameterMeters, simpleFinalDiameterMeters);
    // Catalog/mesh macro-basin diameter cap (300 km on Earth-sized planets) bounds baked/cataloged topography without
    // censoring the physical uncapped rawFinalRimDiameterMeters used for through-lithosphere plate cracking below.
    const double maximumPlanetaryBasinDiameterMeters =
        std::min(maximumMacroCraterDiameterMeters, 0.45 * std::max(target.planetRadiusMeters, 10'000.0));
    const double finalRimDiameterMeters =
        std::clamp(rawFinalRimDiameterMeters, 1.0, std::max(maximumPlanetaryBasinDiameterMeters, 1.0));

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
        bolide.impactSpeedMetersPerSecond * std::pow(sineAngle, shockMeltingObliqueVelocityExponent);
    const double meltOnsetFactor =
        evaluateCubicSmoothstep(shockMeltingOnsetEffectiveSpeedMetersPerSecond,
                                shockMeltingFullEffectiveSpeedMetersPerSecond, effectiveShockSpeedMetersPerSecond);
    const double shockMeltEnergyBudgetJoules = 0.65 * meltOnsetFactor * shockThermalEnergyJoules;
    const double transientBowlVolumeCubicMeters = transientBowlVolumeGeometricFactor * transientCraterDiameterMeters *
                                                  transientCraterDiameterMeters * transientCraterDiameterMeters;
    const double energyLimitedMeltVolumeCubicMeters =
        shockMeltEnergyBudgetJoules / (targetDensity * effectiveShockMeltEnergyJoulesPerKilogram);
    const double thermodynamicCeilingVolumeCubicMeters =
        shockThermalEnergyJoules / (targetDensity * equilibriumMeltEnthalpyJoulesPerKilogram);
    const double impactMeltVolumeCubicMeters =
        std::min({energyLimitedMeltVolumeCubicMeters, thermodynamicCeilingVolumeCubicMeters,
                  0.60 * transientBowlVolumeCubicMeters});
    const double impactMeltEnthalpyJoules =
        std::min(shockThermalEnergyJoules,
                 impactMeltVolumeCubicMeters * targetDensity * equilibriumMeltEnthalpyJoulesPerKilogram);
    const double residualShockHeatEnergyJoules = std::max(0.0, shockThermalEnergyJoules - impactMeltEnthalpyJoules);

    const double outerMultiple = computeEjectaOuterRadiusMultiple(complexityBlend);
    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(bolide.impactAngleRadians, complexityBlend);
    response.transientCraterDiameterMeters = transientCraterDiameterMeters;
    response.finalRimDiameterMeters = finalRimDiameterMeters;
    response.impactMeltEnthalpyJoules = impactMeltEnthalpyJoules;
    response.residualShockHeatEnergyJoules = residualShockHeatEnergyJoules;
    response.impactMeltVolumeCubicMeters = impactMeltVolumeCubicMeters;
    response.dispersalRadiusMeters = 0.5 * finalRimDiameterMeters * outerMultiple * semiMajorFactor;
    // Model-calibrated through-lithosphere plate-cracking threshold motivated by O'Neill et al. (2017, 2020):
    // evaluate against uncapped rawFinalRimDiameterMeters (D_raw >= 250 km and >= 3.5 * H_lith with P_shock > 2 GPa)
    // so thick >86 km plates remain crackable by true basin-forming impacts despite the 300 km macro-basin catalog cap.
    const double minimumPenetrationDiameterMeters = giantImpactPlateCrackingMinimumDiameterToLithosphereRatio *
                                                    std::max(target.lithosphereThicknessMeters, 10'000.0);
    response.triggersLithosphericPlateCracking =
        rawFinalRimDiameterMeters >= giantImpactPlateCrackingMinimumDiameterMeters &&
        rawFinalRimDiameterMeters >= minimumPenetrationDiameterMeters && peakShockPressurePascals > 2.0e9;
    if (response.triggersLithosphericPlateCracking) {
        response.lithosphericPenetrationRatio =
            rawFinalRimDiameterMeters / std::max(minimumPenetrationDiameterMeters, 1.0);
    }
    return response;
}

double evaluateGiantImpactCookieCrackDamage(double radialDistanceMeters, double azimuthRadians, double rimRadiusMeters,
                                            double projectileDiameterMeters, double peakShockPressurePascals,
                                            double targetYieldStressPascals, std::uint64_t impactFractureSeed,
                                            double lithosphericPenetrationRatio) noexcept {
    if (!(rimRadiusMeters > 0.0) || !(radialDistanceMeters >= 0.0) || !(lithosphericPenetrationRatio >= 1.0) ||
        2.0 * rimRadiusMeters < giantImpactPlateCrackingMinimumDiameterMeters) {
        return 0.0;
    }
    const double normalizedRadius = radialDistanceMeters / rimRadiusMeters;
    if (normalizedRadius >= giantImpactFractureOuterRadiusMultiple) {
        return 0.0;
    }

    // Melosh (1989) spherical shock-wave pressure attenuation outside the isobaric core (r_0 ~= 0.5 * L_p).
    const double isobaricCoreRadiusMeters = std::max(0.5 * projectileDiameterMeters, 500.0);
    const double shockPressureAtRadiusPascals =
        peakShockPressurePascals *
        std::pow(isobaricCoreRadiusMeters / std::max(radialDistanceMeters, isobaricCoreRadiusMeters), 1.87);
    const double safeYieldStress = std::max(targetYieldStressPascals, 1.0e6);
    const double shockStressRatio = shockPressureAtRadiusPascals / safeYieldStress;
    const double shockDrivingScale = evaluateCubicSmoothstep(0.60, 3.0, shockStressRatio);
    const double sizeScale =
        evaluateCubicSmoothstep(0.5 * giantImpactPlateCrackingMinimumDiameterMeters,
                                1.5 * giantImpactPlateCrackingMinimumDiameterMeters, 2.0 * rimRadiusMeters);
    const double penetrationWeight =
        std::clamp(0.55 + 0.45 * evaluateCubicSmoothstep(1.0, 1.8, lithosphericPenetrationRatio), 0.0, 1.0);
    const double amplitude = penetrationWeight * std::max(shockDrivingScale, 0.85 * sizeScale);
    if (!(amplitude > 1.0e-4)) {
        return 0.0;
    }

    const double outerRadialTaper = evaluateQuinticTaper(
        std::clamp((normalizedRadius - 1.35) / (giantImpactFractureOuterRadiusMultiple - 1.35), 0.0, 1.0));

    // 1. Cavity-centered through-lithosphere fracture core (r <= R_rim) plus concentric rim/outer ring faults
    //    (O'Neill et al. 2017): strictly gated behind triggersLithosphericPlateCracking (D >= 250 km && D >= 3.5
    //    H_lith) so sub-250 km baked craters never write optical breccia into full-lithosphere tectonic plasticDamage.
    const double cavityCoreFracture = 0.98 * (1.0 - evaluateCubicSmoothstep(1.05, 1.55, normalizedRadius));
    const double primaryRimDistance = (normalizedRadius - 1.0) / 0.38;
    const double outerRingDistance = (normalizedRadius - 1.85) / 0.32;
    const double concentricFaultDamage = 0.92 * std::exp(-0.5 * primaryRimDistance * primaryRimDistance) +
                                         0.62 * std::exp(-0.5 * outerRingDistance * outerRingDistance);

    // 2. O'Neill et al. (2017) asymmetric radial lithospheric cracks ("efekt sušenky"): 4 deterministic fracture rays
    //    propagating through the surrounding rigid plate out to ~3.4 R_rim so the visco-plastic thin-shell solver
    //    spontaneously breaks and mobilizes the surrounding lithosphere.
    constexpr std::uint32_t radialCrackCount = 4U;
    std::uint64_t hashState = advanceDeterministicImpactHash(impactFractureSeed);
    const double baseAzimuth = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
    double maximumRadialRay = 0.0;
    constexpr double crackHalfWidthRadians = 0.30;
    for (std::uint32_t rayIndex = 0U; rayIndex < radialCrackCount; ++rayIndex) {
        hashState = advanceDeterministicImpactHash(hashState);
        const double jitter = (hashToUnitOpenClosedDouble(hashState) - 0.5) * 0.62;
        const double rayAngle =
            baseAzimuth +
            (2.0 * std::numbers::pi * static_cast<double>(rayIndex)) / static_cast<double>(radialCrackCount) + jitter;
        const double angularDelta = std::remainder(azimuthRadians - rayAngle, 2.0 * std::numbers::pi);
        const double rayProfile =
            std::exp(-0.5 * (angularDelta * angularDelta) / (crackHalfWidthRadians * crackHalfWidthRadians));
        maximumRadialRay = std::max(maximumRadialRay, rayProfile);
    }
    const double radialCrackDamage = 0.94 * maximumRadialRay * outerRadialTaper;

    return std::clamp(amplitude *
                          std::max({cavityCoreFracture, concentricFaultDamage * outerRadialTaper, radialCrackDamage}),
                      0.0, 0.98);
}

} // namespace derivean::simulation::crustalImpacts
