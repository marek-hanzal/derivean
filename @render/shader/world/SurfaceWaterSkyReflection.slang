// Analytical environment-dome sky reflection for dielectric liquid water, matching the sunlit Rayleigh, Mie,
// Eddington overcast, cloud-deck, twilight afterglow, nocturnal moonlit Rayleigh/cloud sky, and magma-ocean thermal
// sky domes of AtmosphericShellRaymarch.slang.
// References: Bruneton & Neyret (2008); Eddington (1916); Meador & Weaver (1980); Mobley (1994) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/SurfaceAtmosphericLighting.slang"

float3 evaluateWaterReflectedSkyRadiance(
    float3 surfacePointMeters, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float solarIrradianceScale, float solarEclipseVisibility, float horizonFraction,
    float3 directSunTransmittance, float3 moonDirection, float lunarIrradianceScale, float3 directLunarLightTint,
    float planetRadiusMeters, float densityScaleHeightMeters, float atmospherePressureScale,
    float skyDomeOcclusionFactor, AtmosphericOpticalUniforms optics,
    float3 precomputedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0)
) {
    if (atmospherePressureScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float3 reflectedDirectionUnit = normalize(reflect(-viewDirectionUnit, surfaceNormalUnit));
    const float reflectedUpCosine = max(dot(reflectedDirectionUnit, radialUpUnit), 0.0);
    const float smoothReflectedUp = 0.5 * (reflectedUpCosine + sqrt(reflectedUpCosine * reflectedUpCosine + 0.02));
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float surfaceAltitudeMeters = max(0.0, length(surfacePointMeters) - planetRadiusMeters);
    const float surfaceRayleighDensity = exp(-surfaceAltitudeMeters / safeScaleHeightMeters);
    const float surfaceMieDensity =
        exp(-surfaceAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
    const float surfaceFogDensity = exp(-surfaceAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters);

    const float3 localRayleigh = unpackedOptics.physicalRayleigh * surfaceRayleighDensity;
    const float3 localMie = unpackedOptics.physicalMie * surfaceMieDensity;
    const float localFogOpticalDepth = unpackedOptics.groundFogVerticalOpticalDepth * surfaceFogDensity;
    const float3 totalExtinction =
        localRayleigh + unpackedOptics.physicalMieAndAbsorption * surfaceMieDensity + float3(localFogOpticalDepth);
    const float3 safeTotalExtinction = max(totalExtinction, float3(1.0e-6, 1.0e-6, 1.0e-6));
    const float3 singleScatterAlbedo =
        saturate((localRayleigh + localMie + unpackedOptics.groundFogAlbedo * localFogOpticalDepth) / safeTotalExtinction);
    const float3 skyColumnOpacity =
        float3(1.0, 1.0, 1.0) - exp(-totalExtinction * (1.0 / (reflectedUpCosine + 0.045)));
    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);

    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, solarZenithCosine) * solarEclipseVisibility;
    const float cosineReflectionToSun = clamp(dot(reflectedDirectionUnit, sunDirectionUnit), -1.0, 1.0);

    // Dense overcast Eddington & Chandrasekhar sky profile matching AtmosphericShellRaymarch.slang.
    const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothReflectedUp, unpackedOptics.multiScatterWeight);
    const float solarAureole = (0.32 + 0.28 * unpackedOptics.mieAsymmetry) *
        pow(max(1.0e-5, cosineReflectionToSun), lerp(4.0, 2.2, unpackedOptics.multiScatterWeight)) *
        smoothstep(-0.08, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float multiScatterScale = unpackedOptics.multiScatterWeight * 0.45 *
        (diffuseSolarVisibility * eddingtonGradient + solarAureole) * referenceSolarIrradianceOverPi;
    const float3 topDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
        unpackedOptics, surfaceRayleighDensity, surfaceMieDensity, surfaceFogDensity, max(solarZenithCosine, 0.0)
    );
    const float3 multiScatterSky = singleScatterAlbedo * unpackedOptics.multiScatterTint *
        evaluateDenseTwilightWarmth(solarZenithCosine, unpackedOptics.multiScatterWeight) * topDownPenetration *
        multiScatterScale;

    // Thin-atmosphere Rayleigh zenith-to-horizon limb brightening + golden-hour twilight afterglow.
    const float rayleighPhase = evaluateRayleighPhase(cosineReflectionToSun);
    const float cappedMiePhase = min(
        evaluateHenyeyGreensteinPhase(cosineReflectionToSun, unpackedOptics.mieAsymmetry), 1.5 * atmosphericInverseFourPi
    );
    const float3 singleScatterSky =
        ((localRayleigh * rayleighPhase + (localMie + unpackedOptics.groundFogAlbedo * localFogOpticalDepth) * cappedMiePhase) /
         safeTotalExtinction) *
        (directSunTransmittance * (horizonFraction * solarEclipseVisibility * referenceSolarIrradianceScale));

    const float twilightAfterglowWeight = (1.0 - unpackedOptics.multiScatterWeight) *
        smoothstep(-0.10, 0.06, solarZenithCosine) * (1.0 - smoothstep(0.04, 0.24, solarZenithCosine)) *
        solarEclipseVisibility;
    const float positiveSunAlignment = max(0.0, cosineReflectionToSun);
    const float3 twilightHorizonGlow = float3(1.0, 0.48, 0.16) *
        (0.18 * twilightAfterglowWeight * (0.25 + 0.75 * positiveSunAlignment * positiveSunAlignment) *
         (1.0 - 0.65 * reflectedUpCosine));
    const float3 cloudDeckDiffuseSky = cloudAlbedo *
        ((1.0 - unpackedOptics.multiScatterWeight) * cloudCoverage * 0.16 * diffuseSolarVisibility *
         referenceSolarIrradianceOverPi);

    float3 reflectedSky = ((singleScatterSky + multiScatterSky + twilightHorizonGlow) * skyColumnOpacity +
                           cloudDeckDiffuseSky) * solarIrradianceScale;

    // Nocturnal moonlit Rayleigh, Eddington overcast, and cloud-deck sky reflection so moonlit ocean waves subtly
    // catch blue-silver night skylight instead of collapsing to black.
    const float moonDirectionLength = length(moonDirection);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        const float3 moonDirectionUnit = moonDirection / moonDirectionLength;
        const float lunarZenithCosine = clamp(dot(radialUpUnit, moonDirectionUnit), -1.0, 1.0);
        const float diffuseLunarVisibility = smoothstep(-0.14, 0.24, lunarZenithCosine);
        if (diffuseLunarVisibility > 0.0) {
            const float lunarHorizonFraction = smoothstep(-0.02, 0.06, lunarZenithCosine);
            const float lunarOvercastWeight = smoothstep(0.35, 0.85, unpackedOptics.multiScatterWeight);
            const float lunarOvercastTransmission = 1.0 - lunarOvercastWeight;
            float3 lunarSingleScatterSky = float3(0.0, 0.0, 0.0);
            if (lunarHorizonFraction > 0.0 && lunarOvercastTransmission > 1.0e-5) {
                const float cosineReflectionToMoon = clamp(dot(reflectedDirectionUnit, moonDirectionUnit), -1.0, 1.0);
                const float lunarRayleighPhase = evaluateRayleighPhase(cosineReflectionToMoon);
                const float lunarCappedMiePhase = min(
                    evaluateHenyeyGreensteinPhase(cosineReflectionToMoon, unpackedOptics.mieAsymmetry),
                    1.5 * atmosphericInverseFourPi
                );
                const float3 directMoonTransmittance = precomputedDirectMoonTransmittance.x >= 0.0
                    ? precomputedDirectMoonTransmittance
                    : evaluateSurfaceAtmosphericDirectTransmittance(
                          surfacePointMeters, moonDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
                          atmospherePressureScale, 0.0085, optics
                      );
                lunarSingleScatterSky =
                    ((localRayleigh * lunarRayleighPhase +
                      (localMie + unpackedOptics.groundFogAlbedo * localFogOpticalDepth) * lunarCappedMiePhase) /
                     safeTotalExtinction) *
                    (directLunarLightTint * directMoonTransmittance *
                     (atmosphericPi * lunarIrradianceScale * lunarHorizonFraction * lunarOvercastTransmission));
            }
            const float3 lunarTopDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
                unpackedOptics, surfaceRayleighDensity, surfaceMieDensity, surfaceFogDensity, max(lunarZenithCosine, 0.0)
            );
            const float3 lunarMultiScatterSky = singleScatterAlbedo * unpackedOptics.multiScatterTint *
                directLunarLightTint *
                evaluateDenseTwilightWarmth(lunarZenithCosine, unpackedOptics.multiScatterWeight) *
                lunarTopDownPenetration *
                (unpackedOptics.multiScatterWeight * 0.45 * diffuseLunarVisibility * eddingtonGradient *
                 lunarIrradianceScale);
            const float3 lunarCloudDeckSky = cloudAlbedo * directLunarLightTint *
                ((1.0 - unpackedOptics.multiScatterWeight) * cloudCoverage * 0.16 * diffuseLunarVisibility *
                 lunarIrradianceScale);
            reflectedSky += (lunarSingleScatterSky + lunarMultiScatterSky) * skyColumnOpacity + lunarCloudDeckSky;
        }
    }

    if (max(unpackedOptics.lowerThermalRadiance.x,
            max(unpackedOptics.lowerThermalRadiance.y, unpackedOptics.lowerThermalRadiance.z)) > 1.0e-5) {
        const float thermalScale = 0.45 * lerp(1.0, 1.22 - 0.64 * smoothReflectedUp, unpackedOptics.multiScatterWeight);
        reflectedSky += singleScatterAlbedo * unpackedOptics.lowerThermalRadiance * (thermalScale * skyColumnOpacity);
    }
    return reflectedSky * saturate(skyDomeOcclusionFactor);
}
