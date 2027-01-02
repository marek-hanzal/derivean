// Finite-thickness thin-shell high-altitude freezing-tropopause ice-crystal cirrus sheet:
// models wind-sheared jet-stream fibrous cirrus & cirrocumulus wavelets above the low cloud deck on temperate humid
// planets (strictly 0.0 in vacuum, dry CO2, hot Hadean steam > 345 K, or silicate vapor). Uses exact concentric
// thin-shell intersection ([R_c - 400 m, R_c + 400 m]) with shared total grazing cap and returns separate near and
// far crossings so SkyAtmosphericShell composites nearCirrus -> lowCumulus -> farCirrus in true 3D distance order.
// References: Jendersie & d'Eon (2023); Draine (2003); Bruneton & Neyret (2008); Hillaire (2020) (docs/credits.md).
#pragma once

#include "world/MieScatteringPhase.slang"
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
    bool enableLunarEclipse, float windDriftAngleRadians = 0.0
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

    // Anisotropic jet-stream sheared fibrous cirrus streaks + Rossby wave meander + crisp band-limited mare's-tail
    // filaments at realistic 4-22 km visible sky scales (foreshortening-aware footprint band-limits grazing horizons).
    const float3 sheared = applyCloudCoriolisShear(hitUnitDirection, windDriftAngleRadians * 1.85);
    const float rossbyWave = evaluateCloudValueNoise3D(sheared * 5.2 + float3(3.1, 1.7, 6.4));
    const float3 jetWarp = float3(rossbyWave - 0.5, 0.30 * (rossbyWave - 0.5), 0.5 - rossbyWave);
    const float3 warped = sheared + 0.055 * jetWarp;
    const float cirrusBand = evaluateCloudValueNoise3D(
        float3(warped.x * 16.0, warped.y * 52.0, warped.z * 16.0) + float3(2.3, 8.7, 4.1)
    );
    const float cirrusStreak = evaluateCloudValueNoise3D(
        float3(warped.x * 54.0, warped.y * 148.0, warped.z * 54.0) + float3(9.1, 3.4, 1.9)
    );
    const float grazingSlopeCosine = max(abs(dot(hitUnitDirection, viewDirectionUnit)), 0.12);
    const float pixelFootprintMeters = hitDistanceFromObserver * 0.0012;
    const float foreshortenedFootprintMeters = pixelFootprintMeters / grazingSlopeCosine;
    const float waveletWeight = 1.0 - smoothstep(1400.0, 4800.0, foreshortenedFootprintMeters);
    const float fineFilamentWeight = (1.0 - smoothstep(15.0, 40.0, pixelFootprintMeters)) *
        (1.0 - smoothstep(10000.0, 20000.0, hitDistanceFromObserver));
    float cirrusField = 0.56 * cirrusBand + 0.44 * cirrusStreak;
    if (waveletWeight > 0.01) {
        const float cirrocumulusRipple = evaluateCloudValueNoise3D(
            float3(warped.x * 240.0, warped.y * 420.0, warped.z * 240.0) + float3(5.6, 1.2, 7.8)
        );
        cirrusField = lerp(cirrusField, 0.80 * cirrusField + 0.20 * cirrocumulusRipple, waveletWeight);
    }
    if (fineFilamentWeight > 0.01) {
        const float3 windSweptCoordinates = float3(warped.x * 540.0, warped.y * 1280.0, warped.z * 540.0);
        const float filamentWarp = evaluateCloudValueNoise3D(windSweptCoordinates * 0.35 + float3(1.4, 6.2, 3.7)) - 0.5;
        const float maresTailStreak = evaluateCloudValueNoise3D(
            windSweptCoordinates + float3(filamentWarp * 2.0, filamentWarp * 0.7, -filamentWarp * 2.0) + float3(11.3, 4.8, 2.7)
        );
        cirrusField = saturate(cirrusField + (maresTailStreak - 0.5) * (0.16 * fineFilamentWeight));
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
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float inverseMieScaleHeight = inverseScaleHeight / unpackedOptics.mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float hitAltitudeMeters = max(0.0, hitRadiusMeters - planetRadiusMeters);

    const float lunarSolarVisibility = solarLuminosityScale > 0.0
        ? evaluateLunarSolarVisibilityAtMeters(hitPosition, planetRadiusMeters, eclipseGeometry, enableLunarEclipse)
        : 1.0;
    const float3 cirrusSunlight = (solarLuminosityScale > 0.0 && lunarSolarVisibility > 0.0)
        ? (referenceSolarIrradianceScale * solarLuminosityScale * lunarSolarVisibility *
           atmosphericShellSunTransmittance(
               hitPosition, hitRadiusSquared, exp(-hitAltitudeMeters * inverseScaleHeight),
               exp(-hitAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
               planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
               unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true, 0.0, 1200.0,
               unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
               unpackedOptics.stratosphericOzoneHalfWidthMeters))
        : float3(0.0, 0.0, 0.0);

    const float cirrusSolarZenith = dot(hitUnitDirection, sunDirectionUnit);
    const float diffuseSolarVisibility = smoothstep(-0.16, 0.22, cirrusSolarZenith) * lunarSolarVisibility;
    const float3 twilightCoolShift = lerp(
        float3(0.68, 0.84, 1.18), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.18, cirrusSolarZenith)
    );
    const float3 cirrusAlbedo = float3(0.97, 0.98, 1.00);
    const float3 scatteredRadiance = cirrusAlbedo * (
        cirrusSunlight * cirrusPhase +
        unpackedOptics.multiScatterTint * twilightCoolShift *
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
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    float maximumSurfaceDistanceMeters = -1.0, float cloudWindDriftSeconds = 0.0
) {
    HighCirrusDualCrossingSample result;
    result.nearCrossing = makeEmptyVolumetricCloudSample();
    result.farCrossing = result.nearCrossing;

    const float cirrusAltitudeMeters = optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
    const float cirrusCoverage = saturate(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z);
    const float cirrusCoverageFade = smoothstep(0.0, 0.05, cirrusCoverage);
    const float cirrusOpticalDepthPeak =
        max(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.y, 0.0) * cirrusCoverageFade;
    if (cirrusCoverage <= 1.0e-4 || cirrusAltitudeMeters <= 500.0 || cirrusOpticalDepthPeak <= 1.0e-5) {
        return result;
    }

    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    // Thin finite spherical shell [R_c - 400 m, R_c + 400 m] makes the geometric chord vanish smoothly at the outer
    // tangent (eliminating any open-sky cirrus limb seam) while matching identically across the inner tangent.
    static const float cirrusShellThicknessMeters = 800.0;
    const float cirrusHalfThicknessMeters = 0.5 * cirrusShellThicknessMeters;
    const float innerRadiusMeters = planetRadiusMeters + max(100.0, cirrusAltitudeMeters - cirrusHalfThicknessMeters);
    const float outerRadiusMeters = planetRadiusMeters + cirrusAltitudeMeters + cirrusHalfThicknessMeters;
    // Compute sharedCapScale from the unclipped shell span first so terrain occluding the far crossing never
    // doubles foreground cirrus optical depth across high-altitude mountain or limb silhouettes.
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        rayFrame, planetRadiusMeters, innerRadiusMeters, outerRadiusMeters, 520000.0
    );
    if (!spans.valid || spans.totalSpanMeters <= 1.0e-3) {
        return result;
    }

    // Shared total grazing cap preserves exact continuity across the inner tangent:
    // exp(-tau * pathFactor1) * exp(-tau * pathFactor2) == exp(-tau * cappedTotalRatio).
    const float totalPathRatio = spans.totalSpanMeters / cirrusShellThicknessMeters;
    const float cappedTotalRatio = min(totalPathRatio, 5.5);
    const float sharedCapScale = cappedTotalRatio / totalPathRatio;

    float firstEntryMeters = spans.firstEntryMeters;
    float firstExitMeters = spans.firstExitMeters;
    float secondEntryMeters = spans.secondEntryMeters;
    float secondExitMeters = spans.secondExitMeters;
    if (maximumSurfaceDistanceMeters >= 0.0) {
        const float maximumRayMeters = rayFrame.observerProjectionMeters + maximumSurfaceDistanceMeters;
        firstExitMeters = min(firstExitMeters, maximumRayMeters);
        secondExitMeters = min(secondExitMeters, maximumRayMeters);
    }
    const float clippedFirstSpanMeters = max(0.0, firstExitMeters - firstEntryMeters);
    const float clippedSecondSpanMeters = max(0.0, secondExitMeters - secondEntryMeters);
    if (clippedFirstSpanMeters <= 1.0e-3 && clippedSecondSpanMeters <= 1.0e-3) {
        return result;
    }
    const float firstPathFactor = (clippedFirstSpanMeters / cirrusShellThicknessMeters) * sharedCapScale;
    const float secondPathFactor = (clippedSecondSpanMeters / cirrusShellThicknessMeters) * sharedCapScale;

    // Properly 4*pi-normalized ice-crystal HG + Draine Mie scattering phase (Jendersie & d'Eon, SIGGRAPH 2023):
    // blazing gold-crimson forward aureole toward the setting/rising Sun plus authentic backscatter & twilight wisps.
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.w, 0.50, 0.85);
    const float iceCrystalDiameterMicrometers = lerp(16.0, 32.0, saturate((forwardAsymmetry - 0.50) / 0.35));
    const float directionalCirrusPhase = evaluateBoundedJendersieDeonMiePhase(
        cosineScatteringAngle, iceCrystalDiameterMicrometers, 9.5 * atmosphericInverseFourPi, forwardAsymmetry
    );
    const float cirrusPhase = lerp(atmosphericInverseFourPi, directionalCirrusPhase, 0.62);

    const float windDriftAngleRadians =
        computeVolumetricCloudWindDriftAngleRadians(cloudWindDriftSeconds, planetRadiusMeters);
    if (clippedFirstSpanMeters > 1.0e-3) {
        const VolumetricCloudSample firstCirrusSample = evaluateHighCirrusShellCrossing(
            0.5 * (firstEntryMeters + firstExitMeters), firstPathFactor, rayFrame.observerProjectionMeters,
            rayFrame.closestPointMeters, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
            densityScaleHeightMeters, solarAngularRadiusRadians, optics, cirrusOpticalDepthPeak, cirrusCoverage,
            cirrusPhase, eclipseGeometry, enableLunarEclipse, windDriftAngleRadians
        );
        // Route crossings strictly by closest-approach half-chord (s <= 0 vs s > 0) matching VolumetricCloudMidLayerCore
        // so pitch=0 grazing rays below the shell route ascending-half crossings cleanly without flipping straddling
        // inner-tangent chords at high altitude.
        const bool firstOnAscendingHalf = (rayFrame.observerProjectionMeters < 0.0) && (firstEntryMeters >= 0.0);
        if (firstOnAscendingHalf) {
            result.farCrossing = firstCirrusSample;
        } else {
            result.nearCrossing = firstCirrusSample;
        }
    }
    if (clippedSecondSpanMeters > 1.0e-3) {
        const VolumetricCloudSample secondCirrusSample = evaluateHighCirrusShellCrossing(
            0.5 * (secondEntryMeters + secondExitMeters), secondPathFactor,
            rayFrame.observerProjectionMeters, rayFrame.closestPointMeters, viewDirectionUnit, sunDirectionUnit,
            solarLuminosityScale, planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians, optics,
            cirrusOpticalDepthPeak, cirrusCoverage, cirrusPhase, eclipseGeometry, enableLunarEclipse,
            windDriftAngleRadians
        );
        result.farCrossing = compositeTwoVolumetricCloudSamples(result.farCrossing, secondCirrusSample);
    }
    return result;
}
