// Finite-thickness thin-shell high-altitude freezing-tropopause ice-crystal cirrus sheet (249 lines):
// models wind-sheared jet-stream fibrous cirrus & cirrocumulus wavelets above the low cloud deck on temperate humid
// planets (strictly 0.0 in vacuum, dry CO2, hot Hadean steam > 345 K, or silicate vapor). Uses exact concentric
// thin-shell intersection ([R_c - 400 m, R_c + 400 m]) with shared total grazing cap (vanishing smoothly to 0 at
// the outer tangent and matching identically across the inner tangent without doubling) and returns separate near
// and far crossings so SkyAtmosphericShell composites nearCirrus -> lowCumulus -> farCirrus in true 3D distance
// order with intervening atmospheric extinction and inscatter.
// References: Henyey & Greenstein (1941); Bruneton & Neyret (2008); Hillaire (2020) (docs/credits.md).
#pragma once

#include "world/VolumetricCloudShell.slang"

struct HighCirrusDualCrossingSample {
    VolumetricCloudSample nearCrossing;
    VolumetricCloudSample farCrossing;
};

VolumetricCloudSample evaluateHighCirrusShellCrossing(
    float hitRayMeters, float pathFactor, float observerProjectionMeters, float3 closestPointMeters,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale, float planetRadiusMeters,
    float densityScaleHeightMeters, float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    float cirrusOpticalDepthPeak, float cirrusCoverage, float cirrusPhase, EclipseGeometry eclipseGeometry,
    bool enableLunarEclipse
) {
    VolumetricCloudSample sample;
    sample.radiance = float3(0.0, 0.0, 0.0);
    sample.transmittance = 1.0;
    sample.meanHitDistanceMeters = -1.0;
    sample.hitCloudDeck = false;

    const float hitDistanceFromObserver = hitRayMeters - observerProjectionMeters;
    if (pathFactor <= 1.0e-4 || hitDistanceFromObserver <= 1.0 || hitDistanceFromObserver >= 520000.0) {
        return sample;
    }
    const float nearCameraFade = smoothstep(25.0, 250.0, hitDistanceFromObserver);
    const float horizonFade = 1.0 - smoothstep(260000.0, 500000.0, hitDistanceFromObserver);
    const float distanceFade = nearCameraFade * horizonFade;
    if (distanceFade <= 1.0e-3) {
        return sample;
    }

    const float3 hitPosition = closestPointMeters + viewDirectionUnit * hitRayMeters;
    const float hitRadiusSquared = dot(hitPosition, hitPosition);
    const float hitRadiusMeters = sqrt(max(hitRadiusSquared, 1.0));
    const float3 hitUnitDirection = hitPosition / hitRadiusMeters;

    // Anisotropic jet-stream sheared fibrous cirrus streaks + Rossby wave meander + band-limited wavelets.
    const float3 sheared = applyCloudCoriolisShear(hitUnitDirection);
    const float rossbyWave = evaluateCloudValueNoise3D(sheared * 5.2 + float3(3.1, 1.7, 6.4));
    const float3 jetWarp = float3(rossbyWave - 0.5, 0.30 * (rossbyWave - 0.5), 0.5 - rossbyWave);
    const float3 warped = sheared + 0.055 * jetWarp;
    const float cirrusBand = evaluateCloudValueNoise3D(
        float3(warped.x * 16.0, warped.y * 52.0, warped.z * 16.0) + float3(2.3, 8.7, 4.1)
    );
    const float cirrusStreak = evaluateCloudValueNoise3D(
        float3(warped.x * 54.0, warped.y * 148.0, warped.z * 54.0) + float3(9.1, 3.4, 1.9)
    );
    const float pixelFootprintMeters = hitDistanceFromObserver * 0.0012;
    const float waveletWeight = 1.0 - smoothstep(1800.0, 6500.0, pixelFootprintMeters);
    float cirrusField = 0.56 * cirrusBand + 0.44 * cirrusStreak;
    if (waveletWeight > 0.01) {
        const float cirrocumulusRipple = evaluateCloudValueNoise3D(
            float3(warped.x * 240.0, warped.y * 420.0, warped.z * 240.0) + float3(5.6, 1.2, 7.8)
        );
        cirrusField = lerp(cirrusField, 0.80 * cirrusField + 0.20 * cirrocumulusRipple, waveletWeight);
    }

    const float threshold = lerp(0.85, 0.40, cirrusCoverage);
    const float rawDensity = saturate((cirrusField - threshold) / max(1.0 - threshold, 0.18));
    if (rawDensity <= 0.004) {
        return sample;
    }

    const float filamentDensity = pow(rawDensity, 1.32);
    const float slantOpticalDepth = filamentDensity * cirrusOpticalDepthPeak * pathFactor * distanceFade;
    const float transmittance = exp(-slantOpticalDepth);
    const float scatterOpacity = 1.0 - transmittance;
    if (scatterOpacity <= 1.0e-4) {
        return sample;
    }

    // Two-scale-height solar transmittance at ~8 km altitude: stays bathed in grazing crimson sunlight down to
    // -3.5 deg after sunset / before sunrise, illuminating ice wisps into vivid scarlet, coral, and rose-magenta.
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float inverseMieScaleHeight = inverseScaleHeight / mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float hitAltitudeMeters = max(0.0, hitRadiusMeters - planetRadiusMeters);
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption =
        max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0)) +
        max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));

    float lunarSolarVisibility = 1.0;
    if (enableLunarEclipse && solarLuminosityScale > 0.0) {
        const float3 hitPointInRadii = hitPosition / max(planetRadiusMeters, 1.0);
        lunarSolarVisibility = evaluateVisibleSolarDiscFraction(
            eclipseGeometry.sunCenterAndRadius.xyz - hitPointInRadii,
            eclipseGeometry.sunCenterAndRadius.w,
            eclipseGeometry.moonCenterAndRadius.xyz - hitPointInRadii,
            eclipseGeometry.moonCenterAndRadius.w
        );
    }
    const float3 cirrusSunlight = (solarLuminosityScale > 0.0 && lunarSolarVisibility > 0.0)
        ? (referenceSolarIrradianceScale * solarLuminosityScale * lunarSolarVisibility *
           atmosphericShellSunTransmittance(
               hitPosition, hitRadiusSquared, exp(-hitAltitudeMeters * inverseScaleHeight),
               exp(-hitAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
               planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
               physicalMieAndAbsorption, true, 0.0, 1200.0))
        : float3(0.0, 0.0, 0.0);

    const float cirrusSolarZenith = dot(hitUnitDirection, sunDirectionUnit);
    const float diffuseSolarVisibility = smoothstep(-0.16, 0.22, cirrusSolarZenith) * lunarSolarVisibility;
    const float3 skyAmbientTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 twilightCoolShift = lerp(
        float3(0.68, 0.84, 1.18), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.18, cirrusSolarZenith)
    );
    const float3 cirrusAlbedo = float3(0.97, 0.98, 1.00);
    const float3 scatteredRadiance = cirrusAlbedo * (
        cirrusSunlight * cirrusPhase +
        skyAmbientTint * twilightCoolShift *
            (0.16 * diffuseSolarVisibility * referenceSolarIrradianceOverPi * solarLuminosityScale)
    );

    sample.radiance = scatterOpacity * scatteredRadiance;
    sample.transmittance = transmittance;
    sample.meanHitDistanceMeters = hitDistanceFromObserver;
    sample.hitCloudDeck = true;
    return sample;
}

HighCirrusDualCrossingSample evaluateHighCirrusCloudSheet(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false
) {
    HighCirrusDualCrossingSample result;
    result.nearCrossing.radiance = float3(0.0, 0.0, 0.0);
    result.nearCrossing.transmittance = 1.0;
    result.nearCrossing.meanHitDistanceMeters = -1.0;
    result.nearCrossing.hitCloudDeck = false;
    result.farCrossing = result.nearCrossing;

    const float cirrusAltitudeMeters = optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
    const float cirrusCoverage = saturate(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z);
    const float cirrusCoverageFade = smoothstep(0.0, 0.05, cirrusCoverage);
    const float cirrusOpticalDepthPeak =
        max(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.y, 0.0) * cirrusCoverageFade;
    if (cirrusCoverage <= 1.0e-4 || cirrusAltitudeMeters <= 500.0 || cirrusOpticalDepthPeak <= 1.0e-5) {
        return result;
    }

    const float observerRadiusMeters = length(observerPositionMeters);
    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);

    // Thin finite spherical shell [R_c - 400 m, R_c + 400 m] makes the geometric chord vanish smoothly at the outer
    // tangent (eliminating any open-sky cirrus limb seam) while matching identically across the inner tangent.
    static const float cirrusShellThicknessMeters = 800.0;
    const float cirrusHalfThicknessMeters = 0.5 * cirrusShellThicknessMeters;
    const float innerRadiusMeters = planetRadiusMeters + max(100.0, cirrusAltitudeMeters - cirrusHalfThicknessMeters);
    const float outerRadiusMeters = planetRadiusMeters + cirrusAltitudeMeters + cirrusHalfThicknessMeters;

    float firstEntryMeters = 0.0;
    float firstExitMeters = 0.0;
    float secondEntryMeters = 0.0;
    float secondExitMeters = 0.0;
    if (!intersectConcentricSphereShell(
            observerProjectionMeters, impactDistanceSquared, innerRadiusMeters, outerRadiusMeters,
            firstEntryMeters, firstExitMeters, secondEntryMeters, secondExitMeters)) {
        return result;
    }

    const float effectiveOccluderRadiusMeters =
        min(planetRadiusMeters, max(observerRadiusMeters - 10000.0, 1.0));
    const float planetDiscriminant =
        effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - impactDistanceSquared;
    if (observerProjectionMeters < 0.0 && planetDiscriminant > 0.0) {
        const float occluderHitMeters = -sqrt(planetDiscriminant);
        firstExitMeters = min(firstExitMeters, occluderHitMeters);
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }

    const float maximumRayMeters = observerProjectionMeters + 520000.0;
    firstExitMeters = min(firstExitMeters, maximumRayMeters);
    float clampedSecondEntryMeters = max(secondEntryMeters, firstExitMeters);
    float clampedSecondExitMeters = min(secondExitMeters, maximumRayMeters);
    // Split a single span straddling closest approach at s = 0.0 so both sides of the inner tangent converge to the
    // exact same sample midpoints (-0.5 * outerHalfChord and +0.5 * outerHalfChord) with zero per-pixel jump.
    if (clampedSecondExitMeters <= clampedSecondEntryMeters && firstEntryMeters < 0.0 && firstExitMeters > 0.0) {
        clampedSecondEntryMeters = 0.0;
        clampedSecondExitMeters = firstExitMeters;
        firstExitMeters = 0.0;
    }
    const float firstSpanMeters = max(0.0, firstExitMeters - firstEntryMeters);
    const float secondSpanMeters = max(0.0, clampedSecondExitMeters - clampedSecondEntryMeters);
    const float totalSpanMeters = firstSpanMeters + secondSpanMeters;
    if (totalSpanMeters <= 1.0e-3) {
        return result;
    }

    // Shared total grazing cap preserves exact continuity across the inner tangent:
    // exp(-tau * pathFactor1) * exp(-tau * pathFactor2) == exp(-tau * cappedTotalRatio).
    const float totalPathRatio = totalSpanMeters / cirrusShellThicknessMeters;
    const float cappedTotalRatio = min(totalPathRatio, 5.5);
    const float sharedCapScale = cappedTotalRatio / totalPathRatio;
    const float firstPathFactor = (firstSpanMeters / cirrusShellThicknessMeters) * sharedCapScale;
    const float secondPathFactor = (secondSpanMeters / cirrusShellThicknessMeters) * sharedCapScale;

    // Properly 4*pi-normalized ice-crystal dual-lobe scattering phase (spherical integral <= 1.0, mean <= 1/(4*pi)):
    // blazing gold-crimson forward aureole toward the setting/rising Sun plus scarlet-rose overhead twilight wisps.
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.w, 0.50, 0.85);
    const float forwardSquared = forwardAsymmetry * forwardAsymmetry;
    const float forwardLobe = (1.0 - forwardSquared) * atmosphericInverseFourPi /
        pow(max(1.0 + forwardSquared - 2.0 * forwardAsymmetry * cosineScatteringAngle, 1.0e-3), 1.5);
    const float backAsymmetry = -0.18;
    const float backSquared = backAsymmetry * backAsymmetry;
    const float backLobe = (1.0 - backSquared) * atmosphericInverseFourPi /
        pow(max(1.0 + backSquared - 2.0 * backAsymmetry * cosineScatteringAngle, 1.0e-3), 1.5);
    const float directionalCirrusPhase = min(lerp(backLobe, forwardLobe, 0.68), 6.2 * atmosphericInverseFourPi);
    const float cirrusPhase = lerp(atmosphericInverseFourPi, directionalCirrusPhase, 0.60);

    if (firstSpanMeters > 1.0e-3) {
        result.nearCrossing = evaluateHighCirrusShellCrossing(
            0.5 * (firstEntryMeters + firstExitMeters), firstPathFactor, observerProjectionMeters, closestPointMeters,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters, densityScaleHeightMeters,
            solarAngularRadiusRadians, optics, cirrusOpticalDepthPeak, cirrusCoverage, cirrusPhase, eclipseGeometry,
            enableLunarEclipse
        );
    }
    if (secondSpanMeters > 1.0e-3) {
        result.farCrossing = evaluateHighCirrusShellCrossing(
            0.5 * (clampedSecondEntryMeters + clampedSecondExitMeters), secondPathFactor, observerProjectionMeters,
            closestPointMeters, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
            densityScaleHeightMeters, solarAngularRadiusRadians, optics, cirrusOpticalDepthPeak, cirrusCoverage,
            cirrusPhase, eclipseGeometry, enableLunarEclipse
        );
    }
    return result;
}
