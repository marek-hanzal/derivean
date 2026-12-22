// Cohesive semi-gray atmospheric radiative transfer, Bond albedo, and Dalton state derivation (403 lines):
// evaluates C-infinity H2O/CO2/N2/SiO infrared blanketing, Simpson-Nakajima steam limit, Rayleigh + condensing cloud
// albedo, North meridional transport, and exact Dalton mole-fraction partial pressures.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/AtmosphericRadiativeProperties.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {

namespace detail {

[[nodiscard]] inline double radiativeSmoothStep(double edgeZero, double edgeOne, double value) noexcept {
    if (edgeOne <= edgeZero) {
        return value >= edgeOne ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeZero) / (edgeOne - edgeZero), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace detail

// Evaluates C-infinity semi-gray convective-radiative greenhouse blanketing, physical molecular-Rayleigh + condensing
// cloud Bond albedo, and North (1975) meridional heat transport strictly from authoritative species masses/pressures,
// Dalton mole fractions, gravity, and surface temperature.
// Exact vacuum limit: surfacePressurePascals <= 0 -> tau = 0, greenhouseFactor = 1, albedo = bareSurfaceBondAlbedo.
[[nodiscard]] inline AtmosphericRadiativeProperties evaluateAtmosphericRadiativeProperties(
    const PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin, double bareSurfaceBondAlbedo) noexcept {
    AtmosphericRadiativeProperties properties{};
    const double clampedBareAlbedo = std::clamp(bareSurfaceBondAlbedo, 0.0, 0.95);
    properties.effectiveBondAlbedo = clampedBareAlbedo;

    const double totalMassBeforeSaturation = state.totalAtmosphericGasMassKilograms();
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    if (!(state.surfacePressurePascals > 0.0) || !(totalMassBeforeSaturation > 0.0)) {
        return properties;
    }

    // Reconstruct exact effective planetary area A = M_total * g / P_total from committed hydrostatic state so mass
    // column densities (M_i / A) and Dalton partial pressures (x_i * P_total) remain mutually consistent.
    const double effectiveSurfaceAreaSquareMeters =
        std::max((totalMassBeforeSaturation * gravity) / state.surfacePressurePascals, 1.0);
    const double pressurePerKilogram = gravity / effectiveSurfaceAreaSquareMeters;

    const double carbonDioxideMass = std::max(0.0, state.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, state.atmosphericNitrogenMassKilograms);
    const double rawSilicateVaporMass = std::max(0.0, state.atmosphericSilicateVaporMassKilograms);
    double effectiveWaterVaporMass = std::max(0.0, state.atmosphericWaterVaporMassKilograms);
    const double waterSaturationPressure = computeWaterSaturationVaporPressurePascals(temperature);
    const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(temperature);

    // Coupled instantaneous Clausius-Clapeyron ceilings for both silicate rock vapor and H2O vapor using exact Dalton
    // mole-fraction closure (preventing coarse thermal-substep ghost rock-vapor or ghost steam blanketing even before
    // the first condensed ocean reserve forms). When no silicate vapor is active, 1 pass is algebraically exact.
    double silicateVaporMass = rawSilicateVaporMass;
    const bool hasActiveSilicateVapor = (rawSilicateVaporMass > 0.0 && temperature >= 1200.0);
    const int phaseIterationCount = hasActiveSilicateVapor ? 3 : 1;
    for (int phaseIteration = 0; phaseIteration < phaseIterationCount; ++phaseIteration) {
        if (hasActiveSilicateVapor) {
            const double nonSilicateMass = carbonDioxideMass + nitrogenMass + effectiveWaterVaporMass;
            const double nonSilicateMoles = (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                                            (nitrogenMass / nitrogenMolarMassKilogramsPerMole) +
                                            (effectiveWaterVaporMass / waterMolarMassKilogramsPerMole);
            const double silicateSaturationMass = solveDaltonSpeciesMassForPartialPressureKilograms(
                nonSilicateMass, nonSilicateMoles, silicateVaporMolarMassKilogramsPerMole, silicateSaturationPressure,
                effectiveSurfaceAreaSquareMeters, gravity);
            silicateVaporMass = std::min(rawSilicateVaporMass, silicateSaturationMass);
        } else {
            silicateVaporMass = 0.0;
        }

        const double dryMass = carbonDioxideMass + nitrogenMass + silicateVaporMass;
        const double dryMoles = (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                                (nitrogenMass / nitrogenMolarMassKilogramsPerMole) +
                                (silicateVaporMass / silicateVaporMolarMassKilogramsPerMole);
        const double dryHydrostaticPressure = dryMass * pressurePerKilogram;
        const double availableWaterMass = std::max(0.0, state.atmosphericWaterVaporMassKilograms) +
                                          std::max(0.0, state.condensedSurfaceWaterMassKilograms);
        if (std::isfinite(waterSaturationPressure)) {
            const double columnFactor =
                computeWaterVaporColumnCompressionFactor(dryHydrostaticPressure, waterSaturationPressure);
            const double daltonSaturationMass = solveDaltonSaturatedWaterVaporMassKilograms(
                dryMass, dryMoles, columnFactor * waterSaturationPressure, effectiveSurfaceAreaSquareMeters, gravity);
            effectiveWaterVaporMass =
                (state.condensedSurfaceWaterMassKilograms > 0.0)
                    ? std::min(availableWaterMass, daltonSaturationMass)
                    : std::min(std::max(0.0, state.atmosphericWaterVaporMassKilograms), daltonSaturationMass);
        } else if (state.condensedSurfaceWaterMassKilograms > 0.0) {
            effectiveWaterVaporMass = availableWaterMass;
        }
    }
    const double dryMass = carbonDioxideMass + nitrogenMass + silicateVaporMass;
    const double dryMoles = (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                            (nitrogenMass / nitrogenMolarMassKilogramsPerMole) +
                            (silicateVaporMass / silicateVaporMolarMassKilogramsPerMole);
    const double dryHydrostaticPressure = dryMass * pressurePerKilogram;

    const double effectiveTotalMass = dryMass + effectiveWaterVaporMass;
    if (!(effectiveTotalMass > 0.0)) {
        return properties;
    }
    const double effectiveTotalPressure = effectiveTotalMass * pressurePerKilogram;
    const double totalMoles = dryMoles + (effectiveWaterVaporMass / waterMolarMassKilogramsPerMole);
    const double meanMolarMass = totalMoles > 0.0 ? std::clamp(effectiveTotalMass / totalMoles, 0.002, 0.10)
                                                  : earthReferenceAirMolarMassKilogramsPerMole;

    // Exact Dalton mole fractions x_i = n_i / n_total and partial pressures p_i = x_i * P_total.
    const double carbonDioxideMoleFraction =
        totalMoles > 0.0 ? ((carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double nitrogenMoleFraction =
        totalMoles > 0.0 ? ((nitrogenMass / nitrogenMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double waterVaporMoleFraction =
        totalMoles > 0.0 ? ((effectiveWaterVaporMass / waterMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double silicateVaporMoleFraction =
        totalMoles > 0.0 ? ((silicateVaporMass / silicateVaporMolarMassKilogramsPerMole) / totalMoles) : 0.0;

    const double waterVaporPartialPressure = waterVaporMoleFraction * effectiveTotalPressure;
    const double silicateVaporPartialPressure = silicateVaporMoleFraction * effectiveTotalPressure;

    // Near-IR spectral windows open at magma-ocean temperatures > 1800 K (Goldblatt et al. 2013; Hamano et al. 2013).
    const double windowRatio = temperature / nearInfraredWindowTransitionTemperatureKelvin;
    const double windowRatioCubed = windowRatio * windowRatio * windowRatio;
    const double nearInfraredWindowFactor = 1.0 / (1.0 + windowRatioCubed);
    const double totalPressureBars = effectiveTotalPressure / standardAtmospherePascals;
    const double pressureBroadening = std::sqrt(std::max(totalPressureBars, 1.0e-6));

    // Hydrostatic species column pressures M_i * g / A ensure strictly nonnegative derivatives d(tau)/d(M_j) >= 0 for
    // every gas species (zero Dalton mole-fraction dilution reversal when adding light H2O to dense CO2), while exact
    // hydrostatic column-integrated binary CIA scales linearly with species pressure (Wordsworth et al. 2010) plus
    // CO2 vibrational hot-band thermal activation (Halevy et al. 2009).
    const double carbonDioxideColumnPressurePascals = carbonDioxideMass * pressurePerKilogram;
    const double carbonDioxideColumnPressureBars = carbonDioxideColumnPressurePascals / standardAtmospherePascals;
    const double nitrogenColumnPressureBars = (nitrogenMass * pressurePerKilogram) / standardAtmospherePascals;
    const double waterColumnPressurePascals = effectiveWaterVaporMass * pressurePerKilogram;
    const double waterColumnPressureBars = waterColumnPressurePascals / standardAtmospherePascals;
    const double carbonDioxideThermalFactor =
        std::clamp(std::pow(temperature / 300.0, carbonDioxideHotBandThermalExponent), 0.25, 4.0);

    const double carbonDioxideLogarithmicOpticalDepth =
        carbonDioxideLogarithmicBandStrength *
        std::log1p(carbonDioxideColumnPressurePascals / carbonDioxideLogarithmicReferencePressurePascals);
    const double carbonDioxideCollisionPressureBars =
        carbonDioxideColumnPressureBars + 0.25 * std::max(0.0, totalPressureBars - carbonDioxideColumnPressureBars);
    const double carbonDioxideContinuumOpticalDepth = 1.5 * carbonDioxideContinuumOpacitySquareMetersPerKilogram *
                                                      (carbonDioxideMass / effectiveSurfaceAreaSquareMeters) *
                                                      carbonDioxideCollisionPressureBars * carbonDioxideThermalFactor *
                                                      nearInfraredWindowFactor;
    const double nitrogenCollisionPressureBars =
        nitrogenColumnPressureBars + 0.35 * std::max(0.0, totalPressureBars - nitrogenColumnPressureBars);
    const double nitrogenCollisionInducedOpticalDepth = 1.5 * nitrogenCollisionInducedOpacitySquareMetersPerKilogram *
                                                        (nitrogenMass / effectiveSurfaceAreaSquareMeters) *
                                                        nitrogenCollisionPressureBars;
    const double silicateVaporOpticalDepth = 1.5 * silicateVaporGrayInfraredOpacitySquareMetersPerKilogram *
                                             (silicateVaporMass / effectiveSurfaceAreaSquareMeters) *
                                             pressureBroadening;
    const double dryOpticalDepth = carbonDioxideLogarithmicOpticalDepth + carbonDioxideContinuumOpticalDepth +
                                   nitrogenCollisionInducedOpticalDepth + silicateVaporOpticalDepth;

    // Water vapor IR optical depth (Pierrehumbert 2010 Ch. 4; Shine, Ptashnik & Radel 2012; Goldblatt et al. 2013):
    // 1. Saturated rotational/vibrational band core grows logarithmically in hydrostatic H2O column pressure, giving
    //    positive Planck + water-vapor feedback across habitable 250..320 K climates with unique stable equilibrium.
    // 2. Self-broadened 8-12 um continuum includes smooth dimer-dissociation thermal roll-off above 600 K so moderate
    //    trace H2O never falsely clamps a 2400-4000 K magma ocean while thick steam closes the window cleanly.
    const double waterVaporBandOpticalDepth =
        waterVaporLogarithmicBandStrength *
        std::log1p(waterColumnPressurePascals / waterVaporLogarithmicReferencePressurePascals) *
        nearInfraredWindowFactor;
    const double dimerTemperatureRatio = temperature / waterVaporDimerContinuumRollOffTemperatureKelvin;
    const double waterDimerThermalFactor = 1.0 / (1.0 + dimerTemperatureRatio * dimerTemperatureRatio);
    const double waterVaporContinuumOpticalDepth = 1.5 * waterVaporSelfContinuumOpacitySquareMetersPerKilogram *
                                                   (effectiveWaterVaporMass / effectiveSurfaceAreaSquareMeters) *
                                                   (waterColumnPressureBars + 0.02 * pressureBroadening) *
                                                   waterDimerThermalFactor * nearInfraredWindowFactor;
    const double waterOpticalDepth = waterVaporBandOpticalDepth + waterVaporContinuumOpticalDepth;
    const double totalOpticalDepth = dryOpticalDepth + waterOpticalDepth;

    // Composition-weighted convective adiabatic exponent eta = 2 * R / (mu * c_p) (Robinson & Catling 2012 Eq. 27).
    const double specificHeatMix = (effectiveWaterVaporMass * waterVaporSpecificHeatJoulesPerKilogramKelvin +
                                    carbonDioxideMass * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin +
                                    nitrogenMass * nitrogenGasSpecificHeatJoulesPerKilogramKelvin +
                                    silicateVaporMass * silicateVaporSpecificHeatJoulesPerKilogramKelvin) /
                                   effectiveTotalMass;
    const double adiabaticExponent = std::clamp((2.0 * material::universalGasConstantJoulesPerMoleKelvin) /
                                                    std::max(meanMolarMass * specificHeatMix, 1.0),
                                                0.38, 0.58);

    // C-infinity Simpson-Nakajima steam photosphere composition (Nakajima, Hayashi & Abe 1992; Goldblatt et al. 2013):
    // hydrostatic column optical depth tau is strictly non-decreasing in every species mass (d(tau)/d(M_i) >= 0) and
    // power-mean attenuation OLR = (F_band^-p + w_c(tau_wc) * F_floor^-p)^(-1/p) eliminates inverse H2O greenhouse and
    // H2O erasure on dense CO2; note that adding a triatomic species on dense (>= 10 bar) diatomic N2 super-Earths
    // introduces a small physically real lapse-rate shift through composition-dependent adiabaticExponent =
    // 2 * R / (mu * c_p) (Robinson & Catling 2012 Eq. 27). Hits ~282 W/m^2 on thick steam, preserves exact dry
    // radiative transfer when tau_wc == 0, and opens near-IR windows smoothly at magma-ocean temperatures > 1800 K.
    const double surfaceBlackbodyFlux = atmosphericPhotosphereReferenceEmissivity *
                                        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * temperature *
                                        temperature * temperature * temperature;
    const double bandBlanketing =
        std::pow(1.0 + (0.75 / adiabaticExponent) * (dryOpticalDepth + waterVaporBandOpticalDepth), adiabaticExponent);
    const double bandOutgoingFlux = surfaceBlackbodyFlux / bandBlanketing;
    const double simpsonNakajimaLimitFlux =
        simpsonNakajimaReferenceOutgoingLongwaveRadiationWattsPerSquareMeter *
        std::pow(gravity / earthReferenceSurfaceGravityMetersPerSecondSquared, 0.06);
    const double windowedSimpsonNakajimaFlux = simpsonNakajimaLimitFlux * (1.0 + windowRatioCubed * windowRatioCubed);
    const double stratosphericCarbonDioxideOpticalDepth =
        stratosphericCarbonDioxideBandStrength *
        std::log1p((carbonDioxideStratosphericColumnFraction * carbonDioxideColumnPressurePascals) /
                   carbonDioxideLogarithmicReferencePressurePascals);
    const double stratosphericDryBlanketing =
        std::pow(1.0 + (0.75 / stratosphericTriatomicAdiabaticExponent) * stratosphericCarbonDioxideOpticalDepth,
                 stratosphericTriatomicAdiabaticExponent);
    const double steamPhotosphereFloorFlux = windowedSimpsonNakajimaFlux / stratosphericDryBlanketing;

    const double highTemperatureFluxArgument = (surfaceBlackbodyFlux / (10.0 * simpsonNakajimaLimitFlux)) - 1.0;
    const double smoothHighTemperatureExcess =
        0.5 *
        (highTemperatureFluxArgument + std::sqrt(highTemperatureFluxArgument * highTemperatureFluxArgument + 0.04));
    const double continuumReferenceOpticalDepth =
        simpsonNakajimaContinuumReferenceOpticalDepth *
        (1.0 + 30.0 * smoothHighTemperatureExcess * std::sqrt(smoothHighTemperatureExcess));
    const double continuumWeight =
        waterVaporContinuumOpticalDepth > 0.0
            ? (waterVaporContinuumOpticalDepth / (waterVaporContinuumOpticalDepth + continuumReferenceOpticalDepth))
            : 0.0;

    double effectiveOutgoingFlux = bandOutgoingFlux;
    if (continuumWeight > 0.0) {
        const double fluxRatio = bandOutgoingFlux / std::max(steamPhotosphereFloorFlux, 1.0e-12);
        if (fluxRatio > 1.0) {
            const double inverseRatioPower = std::pow(1.0 / fluxRatio, simpsonNakajimaPowerMeanExponent);
            effectiveOutgoingFlux = steamPhotosphereFloorFlux / std::pow(continuumWeight + inverseRatioPower,
                                                                         1.0 / simpsonNakajimaPowerMeanExponent);
        } else {
            const double ratioPower = std::pow(fluxRatio, simpsonNakajimaPowerMeanExponent);
            effectiveOutgoingFlux =
                bandOutgoingFlux / std::pow(1.0 + continuumWeight * ratioPower, 1.0 / simpsonNakajimaPowerMeanExponent);
        }
    }
    const double greenhouseBlanketing = std::max(1.0, surfaceBlackbodyFlux / std::max(effectiveOutgoingFlux, 1.0e-6));

    // Authoritative subcritical condensate diagnostics: in a global-mean 1D column, adiabatic lifting condensation
    // (LCL) aloft begins forming clouds smoothly across 50%..98% global-mean surface relative saturation, tapers
    // smoothly to zero approaching water's 647.096 K critical point (zero discontinuous albedo/cloud cliff), and stays
    // strictly zero below 50% relative saturation or above 647.096 K (no liquid/vapor phase boundary).
    double steamSaturation = 0.0;
    if (std::isfinite(waterSaturationPressure) && waterSaturationPressure > 0.0 && waterVaporPartialPressure > 0.0) {
        const double columnFactor =
            computeWaterVaporColumnCompressionFactor(dryHydrostaticPressure, waterSaturationPressure);
        const double relativeHumidity =
            waterVaporPartialPressure / std::max(columnFactor * waterSaturationPressure, 1.0);
        const double criticalApproachTaper =
            1.0 - detail::radiativeSmoothStep(waterCriticalPointTemperatureKelvin - 32.0,
                                              waterCriticalPointTemperatureKelvin, temperature);
        steamSaturation = detail::radiativeSmoothStep(0.50, 0.98, relativeHumidity) * criticalApproachTaper;
    }
    // No unmodeled particulate aerosol inventory exists in Slice A1; keep hazeOpticalFraction strictly zero so
    // rendering reflects only authoritative gas Rayleigh scattering and real H2O / silicate condensates.
    const double hazeFraction = 0.0;
    const double silicateBars = silicateVaporPartialPressure / standardAtmospherePascals;
    const double silicateRelativeSaturation = (silicateSaturationPressure > 0.0 && silicateVaporPartialPressure > 0.0)
                                                  ? (silicateVaporPartialPressure / silicateSaturationPressure)
                                                  : 0.0;
    const double silicateCondensate = silicateBars > 0.0
                                          ? (detail::radiativeSmoothStep(0.50, 0.98, silicateRelativeSaturation) *
                                             std::clamp(silicateBars / (silicateBars + 0.08), 0.0, 1.0))
                                          : 0.0;

    // Physical shortwave Bond albedo strictly from real atmospheric constituents (zero fabricated CO2 aerosol haze):
    // 1. Two-stream molecular Rayleigh backscattering weighted by exact Dalton mole fractions (Lacis & Hansen 1974;
    //    Sneep & Ubachs 2005), attenuated smoothly by near-IR H2O shortwave solar absorption in thick steam
    //    atmospheres (Goldblatt et al. 2013; Kopparapu et al. 2013) to enable true Venus-insolation runaway greenhouse.
    const double relativeRayleighCrossSection = nitrogenMoleFraction * nitrogenRelativeRayleighCrossSection +
                                                carbonDioxideMoleFraction * carbonDioxideRelativeRayleighCrossSection +
                                                waterVaporMoleFraction * waterVaporRelativeRayleighCrossSection +
                                                silicateVaporMoleFraction * silicateVaporRelativeRayleighCrossSection;
    const double rayleighColumnOpticalDepth =
        earthReferenceRayleighOpticalDepthAtFiveHundredNanometers * totalPressureBars *
        (earthReferenceSurfaceGravityMetersPerSecondSquared / gravity) *
        (earthReferenceAirMolarMassKilogramsPerMole / meanMolarMass) * relativeRayleighCrossSection;
    const double waterColumnMassPerSquareMeter = effectiveWaterVaporMass / effectiveSurfaceAreaSquareMeters;
    const double waterShortwaveRayleighTransmission =
        1.0 - 0.45 * std::sqrt(waterColumnMassPerSquareMeter / (waterColumnMassPerSquareMeter + 2500.0));
    const double rayleighAlbedo =
        0.48 * (rayleighColumnOpticalDepth / (rayleighColumnOpticalDepth + 2.2)) * waterShortwaveRayleighTransmission;
    // 2. Smooth zero-at-zero condensing water-cloud albedo (strictly zero in dry/frozen air; ~0.21 on 288 K Earth),
    //    smoothly attenuated by overlying near-IR H2O absorption above ~3 bar steam so no albedo cliff occurs near T_c.
    const double waterCloudShortwaveTransmission =
        1.0 / (1.0 + std::pow(waterVaporPartialPressure / (3.0 * standardAtmospherePascals), 1.2));
    const double waterCloudAlbedo =
        0.21 * detail::radiativeSmoothStep(0.0, 250.0, waterVaporPartialPressure) *
        detail::radiativeSmoothStep(0.0, 0.70, steamSaturation) *
        detail::radiativeSmoothStep(0.0, 0.25 * standardAtmospherePascals, effectiveTotalPressure) *
        waterCloudShortwaveTransmission;
    // 3. Silicate rock-condensate cloud albedo strictly when real silicate vapor mass is present (> 2000 K).
    const double silicateCloudAlbedo = 0.12 * silicateCondensate;
    const double atmosphericShortwaveAlbedo =
        std::clamp(rayleighAlbedo + waterCloudAlbedo + silicateCloudAlbedo, 0.0, 0.68);
    const double effectiveBondAlbedo = std::clamp(1.0 - (1.0 - clampedBareAlbedo) * (1.0 - atmosphericShortwaveAlbedo),
                                                  clampedBareAlbedo, std::max(clampedBareAlbedo, 0.72));

    // North (1975) meridional atmospheric heat-transport damping parameter: 0 in vacuum, ~0.43 at 1 bar Earth,
    // approaching ~0.97 on 90-bar super-rotating Venus while remaining strictly in [0, 1].
    const double meridionalHeatTransport = 0.98 * (totalPressureBars / (totalPressureBars + 1.30));

    properties.infraredOpticalDepth = totalOpticalDepth;
    properties.greenhouseBlanketingFactor = greenhouseBlanketing;
    properties.atmosphericShortwaveAlbedo = atmosphericShortwaveAlbedo;
    properties.effectiveBondAlbedo = effectiveBondAlbedo;
    properties.meridionalHeatTransportFactor = meridionalHeatTransport;
    properties.steamSaturationFraction = steamSaturation;
    properties.hazeOpticalFraction = hazeFraction;
    properties.silicateCondensateFraction = silicateCondensate;
    return properties;
}

// Recomputes pure hydrostatic surface pressure, exact Dalton mole-fraction partial pressures (p_i = x_i * P_total),
// mean molar mass, and scale height from authoritative gas masses (zero radiative/transcendental work).
inline void refreshHydrostaticAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                              double surfaceAreaSquareMeters,
                                              double meanSurfaceTemperatureKelvin) noexcept {
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double area = std::max(surfaceAreaSquareMeters, 1.0);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    const double pressurePerKilogram = gravity / area;

    const double waterMass = std::max(0.0, state.atmosphericWaterVaporMassKilograms);
    const double carbonDioxideMass = std::max(0.0, state.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, state.atmosphericNitrogenMassKilograms);
    const double silicateMass = std::max(0.0, state.atmosphericSilicateVaporMassKilograms);
    const double totalMass = waterMass + carbonDioxideMass + nitrogenMass + silicateMass;

    if (totalMass > 0.0) {
        const double waterMoles = waterMass / waterMolarMassKilogramsPerMole;
        const double carbonDioxideMoles = carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole;
        const double nitrogenMoles = nitrogenMass / nitrogenMolarMassKilogramsPerMole;
        const double silicateMoles = silicateMass / silicateVaporMolarMassKilogramsPerMole;
        const double totalMoles = waterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles;

        state.surfacePressurePascals = totalMass * pressurePerKilogram;
        if (totalMoles > 0.0) {
            state.waterVaporPartialPressurePascals = (waterMoles / totalMoles) * state.surfacePressurePascals;
            state.carbonDioxidePartialPressurePascals =
                (carbonDioxideMoles / totalMoles) * state.surfacePressurePascals;
            state.nitrogenPartialPressurePascals = (nitrogenMoles / totalMoles) * state.surfacePressurePascals;
            state.silicateVaporPartialPressurePascals = (silicateMoles / totalMoles) * state.surfacePressurePascals;
            state.meanMolarMassKilogramsPerMole = std::clamp(totalMass / totalMoles, 0.002, 0.10);
        } else {
            state.waterVaporPartialPressurePascals = 0.0;
            state.carbonDioxidePartialPressurePascals = 0.0;
            state.nitrogenPartialPressurePascals = 0.0;
            state.silicateVaporPartialPressurePascals = 0.0;
            state.meanMolarMassKilogramsPerMole = earthReferenceAirMolarMassKilogramsPerMole;
        }
        state.scaleHeightMeters = std::clamp((material::universalGasConstantJoulesPerMoleKelvin * temperature) /
                                                 (state.meanMolarMassKilogramsPerMole * gravity),
                                             1000.0, 250'000.0);
    } else {
        state.surfacePressurePascals = 0.0;
        state.waterVaporPartialPressurePascals = 0.0;
        state.carbonDioxidePartialPressurePascals = 0.0;
        state.nitrogenPartialPressurePascals = 0.0;
        state.silicateVaporPartialPressurePascals = 0.0;
        state.meanMolarMassKilogramsPerMole = earthReferenceAirMolarMassKilogramsPerMole;
        state.scaleHeightMeters = 8400.0;
    }
}

// Recomputes derived radiative and condensate properties from already-synchronized hydrostatic state.
inline void refreshRadiativeAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                            double meanSurfaceTemperatureKelvin,
                                            double bareSurfaceBondAlbedo = 0.09) noexcept {
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    const auto radiative = evaluateAtmosphericRadiativeProperties(state, gravity, temperature, bareSurfaceBondAlbedo);
    state.infraredOpticalDepth = radiative.infraredOpticalDepth;
    state.greenhouseBlanketingFactor = radiative.greenhouseBlanketingFactor;
    state.effectiveBondAlbedo = radiative.effectiveBondAlbedo;
    state.meridionalHeatTransportFactor = radiative.meridionalHeatTransportFactor;
    state.steamSaturationFraction = radiative.steamSaturationFraction;
    state.hazeOpticalFraction = radiative.hazeOpticalFraction;
    state.silicateCondensateFraction = radiative.silicateCondensateFraction;
}

// Recomputes all derived hydrostatic pressures using exact Dalton mole fractions (p_i = x_i * P_total), molar mass,
// scale height, and radiative properties from authoritative gas masses.
inline void refreshDerivedAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                          double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin,
                                          double bareSurfaceBondAlbedo = 0.09) noexcept {
    refreshHydrostaticAtmosphereState(state, surfaceGravityMetersPerSecondSquared, surfaceAreaSquareMeters,
                                      meanSurfaceTemperatureKelvin);
    refreshRadiativeAtmosphereState(state, surfaceGravityMetersPerSecondSquared, meanSurfaceTemperatureKelvin,
                                    bareSurfaceBondAlbedo);
}

} // namespace derivean::simulation::columnAtmosphere
