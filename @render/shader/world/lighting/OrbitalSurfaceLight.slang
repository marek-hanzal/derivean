#pragma once

// --- Unified atmospheric optical constants (identical to EvaluateSkyLight.cpp) ---
// Physically derived sea-level Rayleigh zenith optical depth (Bruneton & Neyret 2008):
// {5.8e-6, 1.35e-5, 3.31e-5} m^-1 * 8400 m = {0.04872, 0.11340, 0.27804} (dimensionless).
static const float3 kRayleighZenithOpticalDepth = float3(0.04872, 0.11340, 0.27804);
// Clear-atmosphere Mie aerosol zenith optical depth at 550 nm (dimensionless), Angstrom ratios,
// single-scattering albedo, and Henyey-Greenstein asymmetry g (Henyey & Greenstein 1941).
static const float kBaselineAerosolOpticalDepth = 0.024;
static const float3 kAerosolSpectralScaling = float3(0.82, 1.0, 1.24);
static const float3 kAerosolSingleScatteringAlbedo = float3(0.92, 0.90, 0.87);
static const float kAerosolPhaseAsymmetry = 0.72;
// Chappuis-band column ozone zenith optical depth (~300 Dobson Units, dimensionless).
static const float3 kOzoneChappuisOpticalDepth = float3(0.022, 0.036, 0.002);
// Maximum horizon relative optical air mass [dimensionless] at -1 deg apparent elevation (Kasten & Young 1989).
static const float kMaximumOpticalAirMass = 38.0;

// Radiance calibration constants shared with EvaluateSkyLight.cpp.
static const float kDirectSolarIrradianceExposureScale = 4.60;
static const float kSkyDomeRadianceExposureScale = 2.85;
static const float kSkyHemisphereIrradianceWeight = 0.52;
static const float3 kNightAirglowRadiance = float3(0.0028, 0.0044, 0.0082);
static const float3 kNightScotopicVisibilityFloor = float3(0.036, 0.048, 0.072);

// Dimensionless Kasten & Young (1989) relative optical air mass for apparent elevation [radians].
float evaluateKastenYoungOpticalAirMass(float elevationRadians) {
    const float elevationDegrees = max(-1.0, elevationRadians * (180.0 * kInvPi));
    const float denominator =
        sin(max(0.0, elevationDegrees) * (kPi / 180.0)) +
        0.50572 * pow(elevationDegrees + 6.07995, -1.6364);
    return min(kMaximumOpticalAirMass, 1.0 / max(denominator, 1.0e-3));
}

// Bennett (1982) atmospheric horizon refraction [radians] scaled by atmospheric optical-depth scale.
float applyBennettHorizonRefractionRadians(float trueElevationRadians, float atmosphericOpticalDepthScale) {
    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        return trueElevationRadians;
    }
    const float elevationDegrees = trueElevationRadians * (180.0 * kInvPi);
    if (elevationDegrees <= -2.5 || elevationDegrees > 89.5) {
        return trueElevationRadians;
    }
    const float clampedDegrees = max(-0.5, elevationDegrees);
    const float fadeRamp = (elevationDegrees >= -0.5) ? 1.0 : (elevationDegrees + 2.5) * 0.5;
    const float smoothFade = fadeRamp * fadeRamp * (3.0 - 2.0 * fadeRamp);
    const float refractionArcminutes =
        1.0 / tan((clampedDegrees + 7.31 / (clampedDegrees + 4.4)) * (kPi / 180.0));
    const float refractionRadians =
        (refractionArcminutes / 60.0) * (kPi / 180.0) * smoothFade * min(atmosphericOpticalDepthScale, 10.0);
    return min(kPi * 0.5 - 1.0e-5, trueElevationRadians + refractionRadians);
}

// Pressure-gated single + multiple scattering Rayleigh + Mie + Chappuis Ozone hemisphere irradiance
// (zenith 55% + representative horizon 45%) with pressure-scaled optical depths passed from the caller
// so Rayleigh, Mie, and Ozone columns are never recomputed redundantly across direct & sky paths
// (Bruneton & Neyret 2008).
float3 evaluateUnifiedOrbitalSkyHemisphereRadiance(
    float apparentSunElevationSine,
    float apparentSunElevationDegrees,
    float solarAirMass,
    float3 rayleighOpticalDepth,
    float3 ozoneOpticalDepth,
    float aerosolOpticalDepth,
    float atmosphericPresence,
    float solarIrradianceScale
) {
    const float solarDrivenAtmosphericPresence = atmosphericPresence * saturate(solarIrradianceScale);
    const float twilightAttenuation = (apparentSunElevationDegrees >= 0.0) ? 1.0 : exp(apparentSunElevationDegrees * 0.34);
    if (twilightAttenuation < 1.0e-5 || solarIrradianceScale <= 1.0e-7) {
        return kNightAirglowRadiance * (kPi * kSkyHemisphereIrradianceWeight * solarDrivenAtmosphericPresence);
    }

    const float lowSunFactor = exp(-max(0.0, apparentSunElevationDegrees) / 9.0);
    const float twilightHorizonWindow =
        (1.0 - smoothstep(-0.6, 4.2, apparentSunElevationDegrees)) *
        smoothstep(-6.5, -1.8, apparentSunElevationDegrees);
    const float aerosolReddening = min(1.6, 0.35 + aerosolOpticalDepth * 4.5);
    const float radianceScale = kSkyDomeRadianceExposureScale * 0.44 * twilightAttenuation * solarIrradianceScale;

    const float ozoneTwilightWindow =
        (1.0 - smoothstep(-0.5, 5.0, apparentSunElevationDegrees)) *
        smoothstep(-16.0, -7.0, apparentSunElevationDegrees);
    float ozoneTwilightBase = 0.0;
    if (ozoneTwilightWindow > 0.0) {
        const float ozoneOffset = (apparentSunElevationDegrees + 3.8) / 4.2;
        ozoneTwilightBase =
            exp(-ozoneOffset * ozoneOffset) * ozoneTwilightWindow * exp(-aerosolOpticalDepth * 0.5) *
            atmosphericPresence * solarIrradianceScale;
    }

    static const float3 kTwilightAngstromRatios = float3(0.78, 1.05, 1.48);
    static const float3 kOzoneTwilightTint = float3(0.006, 0.012, 0.026);
    static const float3 kTwilightHorizonArchTint = float3(0.24, 0.032, 0.055);

    const float3 mieOpticalDepth =
        aerosolOpticalDepth *
        kAerosolSpectralScaling *
        (float3(1.0, 1.0, 1.0) + twilightHorizonWindow * (kTwilightAngstromRatios - float3(1.0, 1.0, 1.0)));
    const float3 solarTransmittance = exp(
        -(rayleighOpticalDepth +
          mieOpticalDepth * 0.95 +
          ozoneOpticalDepth * (1.0 + lowSunFactor * 2.1 + twilightHorizonWindow * 1.4)) *
        solarAirMass
    );
    const float3 multiScatterSolarFactor =
        0.28 * exp(-ozoneOpticalDepth * (solarAirMass * 0.8)) *
        max(float3(0.08, 0.08, 0.08), solarTransmittance);
    const float3 mieAlbedoLowSun = kAerosolSingleScatteringAlbedo * (1.0 + lowSunFactor * 0.65);
    const float asymmetrySquared = kAerosolPhaseAsymmetry * kAerosolPhaseAsymmetry;
    const float3 multiScatterOpticalDepth =
        rayleighOpticalDepth * 0.65 + mieOpticalDepth * 0.45;
    const float3 scaledNightAirglowRadiance = kNightAirglowRadiance * solarDrivenAtmosphericPresence;

    // Zenith path: viewElevationSine = 1.0, Kasten-Young air mass = 0.999712, cosTheta = max(0, sunY).
    static const float kZenithViewAirMass = 0.99971199;
    const float zenithScatteringCosine = max(0.0, apparentSunElevationSine);
    const float zenithRayleighPhase = 0.75 * (1.0 + zenithScatteringCosine * zenithScatteringCosine);
    const float zenithMieDenominator =
        max(0.04, 1.0 + asymmetrySquared - 2.0 * kAerosolPhaseAsymmetry * zenithScatteringCosine);
    const float zenithMiePhase =
        ((1.0 - asymmetrySquared) / (zenithMieDenominator * sqrt(zenithMieDenominator))) * 0.22;
    const float zenithHorizonArchWeight =
        (twilightHorizonWindow > 0.0 && zenithScatteringCosine > 0.0)
            ? (twilightHorizonWindow * aerosolReddening * pow(zenithScatteringCosine, 2.2) * 0.00822975 *
               atmosphericPresence * solarIrradianceScale)
            : 0.0;
    const float3 zenithRadiance =
        (solarTransmittance *
             ((float3(1.0, 1.0, 1.0) - exp(-rayleighOpticalDepth * kZenithViewAirMass)) * zenithRayleighPhase +
              (float3(1.0, 1.0, 1.0) - exp(-mieOpticalDepth * kZenithViewAirMass)) * zenithMiePhase * mieAlbedoLowSun) +
         (float3(1.0, 1.0, 1.0) - exp(-multiScatterOpticalDepth * kZenithViewAirMass)) * multiScatterSolarFactor) *
            radianceScale +
        ozoneTwilightBase * kOzoneTwilightTint +
        zenithHorizonArchWeight * kTwilightHorizonArchTint +
        scaledNightAirglowRadiance;

    // Representative horizon path: viewElevationSine = 0.095, Kasten-Young air mass = 9.592105, cosTheta = 0.0.
    static const float kHorizonViewAirMass = 9.59210534;
    static const float kHorizonRayleighPhase = 0.75;
    static const float kHorizonMiePhase = 0.05660372; // ((1 - g^2) / (1 + g^2)^1.5) * 0.22 for g = 0.72
    const float3 horizonRadiance =
        (solarTransmittance *
             ((float3(1.0, 1.0, 1.0) - exp(-rayleighOpticalDepth * kHorizonViewAirMass)) * kHorizonRayleighPhase +
              (float3(1.0, 1.0, 1.0) - exp(-mieOpticalDepth * kHorizonViewAirMass)) * kHorizonMiePhase * mieAlbedoLowSun) +
         (float3(1.0, 1.0, 1.0) - exp(-multiScatterOpticalDepth * kHorizonViewAirMass)) * multiScatterSolarFactor) *
            radianceScale +
        (ozoneTwilightBase * (0.38 + 0.62 * 0.095)) * kOzoneTwilightTint +
        scaledNightAirglowRadiance;

    return (zenithRadiance * 0.55 + horizonRadiance * 0.45) * (kPi * kSkyHemisphereIrradianceWeight);
}

// Unified spherical-planet solar irradiance for OrbitalGlobe & high-altitude space flight sharing the
// exact pressure-gated Kasten-Young (1989) air mass, Bennett (1982) refraction, Rayleigh/Mie/Ozone
// optical depths (Bruneton & Neyret 2008) as EvaluateSkyLight.cpp.
float3 evaluateOrbitalGlobeLight(
    float3 radialNormal,
    float3 slopedNormal,
    float3 sunDirection,
    float openOcclusion,
    bool unlitMode,
    float atmosphericOpticalDepthScale,
    float solarIrradianceScale
) {
    if (unlitMode) {
        // Explicit cartographic NW topographic hillshade diagnostic visualization mode (not physical sunlight).
        const float3 poleY = float3(0.0, 1.0, 0.0);
        const float3 eastCandidate = cross(poleY, radialNormal);
        const float eastLength = length(eastCandidate);
        const float3 localEast = (eastLength > 1.0e-4) ? (eastCandidate / eastLength) : float3(1.0, 0.0, 0.0);
        const float3 localNorth = normalize(cross(radialNormal, localEast));
        const float3 northwestKeyLight = normalize(radialNormal * 0.72 + localNorth * 0.48 - localEast * 0.48);
        const float reliefHillshade = max(dot(slopedNormal, northwestKeyLight), 0.0);
        return float3(1.0, 1.0, 1.0) * (1.50 + 1.85 * reliefHillshade);
    }

    const float clampedSolarScale = max(solarIrradianceScale, 0.0);
    const float trueSunElevationSine = clamp(dot(radialNormal, sunDirection), -1.0, 1.0);
    // Solar angular radius at 1 AU = 0.00465047 rad (~0.2665 deg), matching EvaluateSkyLight.cpp and SkyDome.frag.slang.
    static const float kSolarAngularRadiusSine = 0.00465047;

    // Fast vacuum path: zero refraction, unit Beer-Lambert transmittance, zero atmospheric scattering or night fill
    // — skips all asin/sin/tan/exp/pow atmospheric transcendental calls on airless worlds.
    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        const float solarDiscVisibility =
            smoothstep(-kSolarAngularRadiusSine, kSolarAngularRadiusSine, trueSunElevationSine);
        const float slopeSunCosine = max(dot(slopedNormal, sunDirection), 0.0);
        return float3(1.0, 1.0, 1.0) *
               (kDirectSolarIrradianceExposureScale * clampedSolarScale * solarDiscVisibility * slopeSunCosine);
    }

    const float atmosphericPresence = saturate(atmosphericOpticalDepthScale);
    const float apparentSunElevationRadians =
        applyBennettHorizonRefractionRadians(asin(trueSunElevationSine), atmosphericOpticalDepthScale);
    const float apparentSunElevationSine = sin(apparentSunElevationRadians);
    const float slopeSunCosine = max(dot(slopedNormal, sunDirection), 0.0);

    const float horizonFadeLowerSine = lerp(-kSolarAngularRadiusSine, -0.016, atmosphericPresence);
    const float horizonFadeUpperSine = lerp(kSolarAngularRadiusSine, 0.008, atmosphericPresence);
    const float solarDiscVisibility = smoothstep(horizonFadeLowerSine, horizonFadeUpperSine, apparentSunElevationSine);

    const float apparentSunElevationDegrees = apparentSunElevationRadians * (180.0 * kInvPi);
    const float solarAirMass = evaluateKastenYoungOpticalAirMass(max(-0.012, apparentSunElevationRadians));
    const float3 rayleighOpticalDepth = kRayleighZenithOpticalDepth * atmosphericOpticalDepthScale;
    const float3 ozoneOpticalDepth = kOzoneChappuisOpticalDepth * atmosphericOpticalDepthScale;
    const float aerosolOpticalDepth = kBaselineAerosolOpticalDepth * atmosphericOpticalDepthScale;

    float3 directSolarRadiance = float3(0.0, 0.0, 0.0);
    if (solarDiscVisibility > 0.0 && clampedSolarScale > 0.0) {
        const float horizonReddeningFactor = 1.0 - smoothstep(-0.5, 3.5, apparentSunElevationDegrees);
        const float ozoneTangentMultiplier = 1.0 + horizonReddeningFactor * 1.45;
        static const float3 kHorizonAerosolSpectralShift = float3(-0.18, 0.12, 0.45);
        const float3 totalZenithOpticalDepth =
            rayleighOpticalDepth +
            aerosolOpticalDepth *
                kAerosolSpectralScaling *
                (float3(1.0, 1.0, 1.0) + kHorizonAerosolSpectralShift * horizonReddeningFactor) +
            ozoneOpticalDepth * ozoneTangentMultiplier;
        directSolarRadiance =
            exp(-totalZenithOpticalDepth * solarAirMass) *
            (kDirectSolarIrradianceExposureScale * clampedSolarScale * solarDiscVisibility);
    }

    const float3 rawHemisphereIrradiance = evaluateUnifiedOrbitalSkyHemisphereRadiance(
        apparentSunElevationSine,
        apparentSunElevationDegrees,
        solarAirMass,
        rayleighOpticalDepth,
        ozoneOpticalDepth,
        aerosolOpticalDepth,
        atmosphericPresence,
        clampedSolarScale
    );
    const float rawHemisphereLuminance = dot(rawHemisphereIrradiance, float3(0.2126, 0.7152, 0.0722));
    // Atmospheric night airglow requires both atmospheric presence and a non-zero solar energy source (#126 P2).
    const float nightFloorFadeWeight =
        exp(-rawHemisphereLuminance / 0.08) * (atmosphericPresence * saturate(clampedSolarScale));
    const float3 skyAmbientIrradiance =
        rawHemisphereIrradiance + kNightScotopicVisibilityFloor * nightFloorFadeWeight;

    return skyAmbientIrradiance * openOcclusion + directSolarRadiance * slopeSunCosine;
}
