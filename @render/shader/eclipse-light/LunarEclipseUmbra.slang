#pragma once

#include "eclipse-light/ClippedDiscOverlap.slang"
#include "space-sky/SpaceSkyLayout.slang"

struct LunarSurfaceEclipseIllumination {
    float directSunlightFraction;
    float3 umbralIrradiance;
};

// Single-pass evaluation of unclipped Earth-occulted solar disc visibility and refracted planetary-atmosphere
// umbral irradiance on a lunar surface point (Danjon 1921; Garcia Munoz & Palle 2011; docs/credits.md).
// Compares the planet's physical double-limb maximum refraction angle (radians) directly against the exact required
// bending angle into the umbra at the Moon's actual distance, keeping vacuum and inaccessible shadow cores strictly
// dark with zero degenerate smoothstep or pow(0, frac) paths.
LunarSurfaceEclipseIllumination evaluateLunarSurfaceEclipseIllumination(
    float3 lunarSurfacePointInPlanetRadii, SpaceSkyLayout layout
) {
    LunarSurfaceEclipseIllumination result;
    result.directSunlightFraction = 1.0;
    result.umbralIrradiance = float3(0.0, 0.0, 0.0);

    const EclipseGeometry geometry = layout.eclipseGeometry;
    const float3 vectorToSun = geometry.sunCenterAndRadius.xyz - lunarSurfacePointInPlanetRadii;
    const float3 vectorToPlanet = -lunarSurfacePointInPlanetRadii;
    const float sunDistance = length(vectorToSun);
    const float planetDistance = length(vectorToPlanet);
    const float solarRadius = geometry.sunCenterAndRadius.w;
    if (solarRadius <= 0.0 || sunDistance <= solarRadius || planetDistance <= 1.0 || planetDistance >= sunDistance ||
        dot(vectorToSun, vectorToPlanet) <= 0.0) {
        return result;
    }

    const float solarSineRadius = solarRadius / sunDistance;
    const float planetSineRadius = 1.0 / planetDistance;
    const float3 solarDirectionUnit = vectorToSun / sunDistance;
    const float3 planetDirectionUnit = vectorToPlanet / planetDistance;
    const float sineSeparation = length(cross(solarDirectionUnit, planetDirectionUnit));
    if (sineSeparation >= solarSineRadius + planetSineRadius) {
        return result;
    }

    const float solarAngularRadiusRadians = asin(clamp(solarSineRadius, 0.0, 1.0));
    const float planetAngularRadiusRadians = asin(clamp(planetSineRadius, 0.0, 1.0));
    const float centerSeparationRadians = asin(clamp(sineSeparation, 0.0, 1.0));
    if (solarAngularRadiusRadians <= 1.0e-7 ||
        centerSeparationRadians >= solarAngularRadiusRadians + planetAngularRadiusRadians) {
        return result;
    }

    if (planetAngularRadiusRadians >= centerSeparationRadians + solarAngularRadiusRadians) {
        result.directSunlightFraction = 0.0;
    } else if (solarAngularRadiusRadians >= centerSeparationRadians + planetAngularRadiusRadians) {
        const float scaledPlanetRadius = planetAngularRadiusRadians / solarAngularRadiusRadians;
        result.directSunlightFraction = saturate(1.0 - scaledPlanetRadius * scaledPlanetRadius);
    } else {
        const float scaledPlanetRadius = planetAngularRadiusRadians / solarAngularRadiusRadians;
        const float scaledSeparation = centerSeparationRadians / solarAngularRadiusRadians;
        if (scaledSeparation <= 1.0e-7) {
            const float concentricRadius = min(1.0, scaledPlanetRadius);
            result.directSunlightFraction = saturate(1.0 - concentricRadius * concentricRadius);
        } else {
            const float solarChord =
                0.5 * (scaledSeparation + (1.0 - scaledPlanetRadius * scaledPlanetRadius) / scaledSeparation);
            const float coveredArea = circularSegmentArea(1.0, solarChord) +
                circularSegmentArea(scaledPlanetRadius, scaledSeparation - solarChord);
            result.directSunlightFraction = saturate(1.0 - coveredArea / 3.14159265358979323846);
        }
    }

    const float3 outerUmbraIrradiance = layout.planetaryUmbralRefraction.outerIrradianceAndMaximumDeflectionRadians.rgb;
    const float maximumDeflectionRadians =
        max(0.0, layout.planetaryUmbralRefraction.outerIrradianceAndMaximumDeflectionRadians.w);
    const float maximumOuterIrradiance =
        max(outerUmbraIrradiance.x, max(outerUmbraIrradiance.y, outerUmbraIrradiance.z));
    if (result.directSunlightFraction >= 0.9999 || maximumOuterIrradiance <= 1.0e-7 ||
        maximumDeflectionRadians <= 1.0e-7) {
        return result;
    }

    const float umbralAngularRadiusRadians = max(planetAngularRadiusRadians - solarAngularRadiusRadians, 1.0e-5);
    const float normalizedUmbralRadius = centerSeparationRadians / umbralAngularRadiusRadians;

    // Exact minimum grazing bending angle required for sunlight from the nearest solar limb to reach this lunar point:
    // theta_required = max(0, (theta_planet - theta_sun) - theta_separation).
    // When maximumDeflectionRadians < requiredDeflectionRadians (thin atmospheres or close Hadean lunar orbits),
    // deep interior regions stay physically inaccessible and dark while the accessible outer annulus glows copper-red.
    const float requiredDeflectionRadians = max(0.0, umbralAngularRadiusRadians - centerSeparationRadians);
    const float deflectionTransitionRadians = max(0.16 * umbralAngularRadiusRadians, 1.0e-5);
    const float deflectionAccessibility =
        smoothstep(0.0, deflectionTransitionRadians, maximumDeflectionRadians - requiredDeflectionRadians);
    if (deflectionAccessibility <= 1.0e-5) {
        return result;
    }

    // Radial brightness and spectral progression across Earth's umbra: deepest brick-crimson core at r_u = 0
    // brightening toward luminous copper-orange at the outer umbral rim r_u -> 1 (zero pow(0, frac) path).
    const float3 coreUmbraIrradiance = layout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.rgb;
    const float clampedNormalizedUmbralRadius = saturate(normalizedUmbralRadius);
    const float radialUmbralProfile =
        clampedNormalizedUmbralRadius > 1.0e-6 ? pow(clampedNormalizedUmbralRadius, 1.45) : 0.0;
    float3 refractedUmbralIrradiance =
        lerp(coreUmbraIrradiance * 0.65, outerUmbraIrradiance * 1.32, radialUmbralProfile) * deflectionAccessibility;

    // Stratospheric Chappuis ozone absorption (550-650 nm) creates a subtle turquoise-slate band along the
    // umbral-penumbral boundary strictly on ozone-bearing atmospheres (zero on anoxic or airless worlds).
    const float ozoneFringeStrength = saturate(layout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.w);
    if (ozoneFringeStrength > 1.0e-4) {
        const float ozoneEdgeOffset = (normalizedUmbralRadius - 0.96) / 0.095;
        const float ozoneRimBand = exp(-ozoneEdgeOffset * ozoneEdgeOffset);
        refractedUmbralIrradiance +=
            float3(0.14, 0.56, 0.78) * (0.28 * ozoneFringeStrength * ozoneRimBand * deflectionAccessibility);
    }

    const float occultedSolarWeight = 1.0 - saturate(result.directSunlightFraction);
    const float penumbralEnvelope = 1.0 - smoothstep(0.90, 1.38, normalizedUmbralRadius);
    result.umbralIrradiance = refractedUmbralIrradiance * (occultedSolarWeight * penumbralEnvelope);
    return result;
}
