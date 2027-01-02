// Spherical two-scale-height solar Beer-Lambert transmittance, cancellation-free spherical-shell stratospheric
// Chappuis ozone slant integration, and analytic Chapman ground-fog optical depth across 8 CIE 1931 [380, 740] nm bands.
// References: Bruneton & Neyret (2008); Hillaire (2020); Chapman (1931); Burkholder & Talukdar (1994);
// ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/StratosphericOzoneTransmittance.slang"

struct AtmosphericSunColumns {
    float rayleighColumn;
    float mieColumn;
    float fogOpticalDepth;
    float stratosphericOzoneColumn;
    float visibleSolarFraction;
};

float evaluateFiniteTopChapmanSlantColumn(
    float sampleDensity, float topBoundaryDensity, float remainingScaleHeights, float inverseCosineZenith,
    float inverseRadiusInScaleHeights, float tangentSquared
) {
    const float epsilon = tangentSquared * inverseRadiusInScaleHeights;
    const float moment0 = max(0.0, sampleDensity - topBoundaryDensity);
    const float moment1 = max(0.0, sampleDensity - (1.0 + remainingScaleHeights) * topBoundaryDensity);
    const float moment2 = max(
        0.0, 2.0 * sampleDensity -
            (2.0 + 2.0 * remainingScaleHeights + remainingScaleHeights * remainingScaleHeights) * topBoundaryDensity
    );
    return max(
        0.0,
        inverseCosineZenith * (moment0 - epsilon * moment1 + 1.5 * epsilon * (epsilon + inverseRadiusInScaleHeights) * moment2)
    );
}

float2 integrateAtmosphericHalfColumn(
    float impactDistanceSquared, float startMeters, float endMeters, float planetRadiusMeters,
    float inverseRayleighScaleHeight, float inverseMieScaleHeight, bool includeMieColumn
) {
    static const int sampleCount = 6;
    const float intervalMeters = endMeters - startMeters;
    float rayleighColumn = 0.0;
    float mieColumn = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float fractionAtStart = float(sampleIndex) / float(sampleCount);
        const float fractionAtEnd = float(sampleIndex + 1) / float(sampleCount);
        const float leftMeters = startMeters + intervalMeters * fractionAtStart * fractionAtStart;
        const float rightMeters = startMeters + intervalMeters * fractionAtEnd * fractionAtEnd;
        const float sampleDistanceMeters = (leftMeters + rightMeters) * 0.5;
        const float stepWidthMeters = rightMeters - leftMeters;
        const float altitudeMeters = max(
            0.0, sqrt(impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters) - planetRadiusMeters
        );
        rayleighColumn += stepWidthMeters * exp(-altitudeMeters * inverseRayleighScaleHeight);
        if (includeMieColumn) {
            mieColumn += stepWidthMeters * exp(-altitudeMeters * inverseMieScaleHeight);
        }
    }
    return float2(rayleighColumn * inverseRayleighScaleHeight, mieColumn * inverseMieScaleHeight);
}

float evaluateAnalyticFogSunOpticalDepth(
    float sampleAltitudeMeters, float solarZenithCosine, float impactDistanceSquared, float solarProjectionMeters,
    float planetRadiusMeters, float fogVerticalOpticalDepth, float safeFogScaleHeightMeters
) {
    if (fogVerticalOpticalDepth <= 1.0e-7) {
        return 0.0;
    }
    const float inverseFogScaleHeight = 1.0 / safeFogScaleHeightMeters;
    const float chapmanHorizonFactor = sqrt(0.5 * atmosphericPi * planetRadiusMeters * inverseFogScaleHeight);
    const float fogDensity = exp(-sampleAltitudeMeters * inverseFogScaleHeight);
    const float slantFactor =
        chapmanHorizonFactor / (1.0 + chapmanHorizonFactor * abs(solarZenithCosine));
    const float outwardOpticalDepth = fogVerticalOpticalDepth * fogDensity * slantFactor;
    if (solarProjectionMeters >= 0.0) {
        return outwardOpticalDepth;
    }
    const float lowestAltitudeMeters = max(0.0, sqrt(impactDistanceSquared) - planetRadiusMeters);
    const float lowestFogDensity = exp(-lowestAltitudeMeters * inverseFogScaleHeight);
    return max(outwardOpticalDepth,
               2.0 * fogVerticalOpticalDepth * lowestFogDensity * chapmanHorizonFactor - outwardOpticalDepth);
}

// Integrates dimensionless solar slant columns (Rayleigh, Mie, fog, stratospheric Chappuis ozone, solar visibility).
AtmosphericSunColumns integrateAtmosphericSunColumns(
    float3 samplePositionMeters, float sampleRadiusSquared, float rayleighDensity, float mieDensity,
    float3 sunDirectionUnit, float solarAngularRadiusRadians, float planetRadiusMeters, float atmosphereRadiusMeters,
    float densityScaleHeightMeters, float mieScaleHeightRatio, bool includeMieColumn, bool applyHorizonDiscMask,
    float groundFogExtinctionPerMeter, float groundFogScaleHeightMeters, float stratosphericOzoneColumnScale = 0.0,
    float stratosphericOzoneCenterAltitudeMeters = 0.0, float stratosphericOzoneHalfWidthMeters = 0.0
) {
    AtmosphericSunColumns result;
    result.rayleighColumn = 0.0;
    result.mieColumn = 0.0;
    result.fogOpticalDepth = 0.0;
    result.stratosphericOzoneColumn = 0.0;
    result.visibleSolarFraction = 0.0;

    const float safeSampleRadiusSquared = max(sampleRadiusSquared, 1.0);
    const float sampleRadiusMeters = sqrt(safeSampleRadiusSquared);
    const float solarZenithCosine = clamp(dot(samplePositionMeters, sunDirectionUnit) / sampleRadiusMeters, -1.0, 1.0);
    const float radiusRatio = planetRadiusMeters / sampleRadiusMeters;
    const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    const float transitionHalfWidth = radiusRatio * max(0.0, solarAngularRadiusRadians);
    float visibleSolarFraction = 1.0;
    if (applyHorizonDiscMask) {
        visibleSolarFraction = transitionHalfWidth > 1.0e-7
            ? smoothstep(horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth,
                         solarZenithCosine)
            : (solarZenithCosine >= horizonZenithCosine ? 1.0 : 0.0);
        if (visibleSolarFraction <= 0.0) {
            return result;
        }
    }

    const float safeFogScaleHeightMeters = max(groundFogScaleHeightMeters, 250.0);
    const float fogVerticalOpticalDepth = max(groundFogExtinctionPerMeter, 0.0) * safeFogScaleHeightMeters;
    const float safeMieRatio = clamp(mieScaleHeightRatio, 0.05, 0.55);
    const float effectiveSolarZenithCosine = max(solarZenithCosine, horizonZenithCosine);
    const float solarProjectionMeters = effectiveSolarZenithCosine * sampleRadiusMeters;
    const float solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const float impactDistanceSquared = max(0.0, safeSampleRadiusSquared - solarProjectionSquared);
    const float exitDiscriminant = (atmosphereRadiusMeters * atmosphereRadiusMeters - safeSampleRadiusSquared) +
        solarProjectionSquared;
    const float exitMeters = sqrt(max(0.0, exitDiscriminant));

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseRayleighScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseRayleighScaleHeight / safeMieRatio;
    const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
    result.fogOpticalDepth = evaluateAnalyticFogSunOpticalDepth(
        sampleAltitudeMeters, effectiveSolarZenithCosine, impactDistanceSquared, solarProjectionMeters,
        planetRadiusMeters, fogVerticalOpticalDepth, safeFogScaleHeightMeters
    );
    if (stratosphericOzoneColumnScale > 1.0e-7 && stratosphericOzoneHalfWidthMeters > 1.0) {
        result.stratosphericOzoneColumn = stratosphericOzoneColumnScale * evaluateStratosphericOzoneSlantColumn(
            sampleAltitudeMeters, effectiveSolarZenithCosine, planetRadiusMeters,
            atmosphereTopInScaleHeights * safeScaleHeightMeters, stratosphericOzoneCenterAltitudeMeters,
            stratosphericOzoneHalfWidthMeters
        );
    }
    result.visibleSolarFraction = visibleSolarFraction;

    float steepRayWeight = 0.0;
    float2 steepColumns = float2(0.0, 0.0);
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const float cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const float cosineSquared = max(cosineAtStart * cosineAtStart, 1.0e-6);
        const float tangentSquared = max(0.0, 1.0 - cosineSquared) / cosineSquared;
        const float inverseRadiusInRayleighScaleHeights = safeScaleHeightMeters / sampleRadiusMeters;
        const float chapmanEpsilon = tangentSquared * inverseRadiusInRayleighScaleHeights;
        steepRayWeight = 1.0 - smoothstep(0.020, 0.035, chapmanEpsilon);
        if (steepRayWeight > 0.0) {
            static const float rayleighTopBoundaryDensity = 6.14421235e-6; // exp(-12.0)
            const float inverseCosine = 1.0 / cosineAtStart;
            const float rayleighTopRemaining =
                max(0.0, atmosphereTopInScaleHeights - sampleAltitudeMeters * inverseRayleighScaleHeight);
            const float rayleighColumn = evaluateFiniteTopChapmanSlantColumn(
                rayleighDensity, rayleighTopBoundaryDensity, rayleighTopRemaining, inverseCosine,
                inverseRadiusInRayleighScaleHeights, tangentSquared
            );
            float mieColumn = 0.0;
            if (includeMieColumn) {
                const float inverseRadiusInMieScaleHeights = inverseRadiusInRayleighScaleHeights * safeMieRatio;
                const float mieEpsilon = tangentSquared * inverseRadiusInMieScaleHeights;
                mieColumn = max(
                    0.0,
                    mieDensity * inverseCosine *
                        (1.0 - mieEpsilon + 3.0 * mieEpsilon * (mieEpsilon + inverseRadiusInMieScaleHeights))
                );
            }
            steepColumns = float2(rayleighColumn, mieColumn);
            if (steepRayWeight >= 1.0) {
                result.rayleighColumn = steepColumns.x;
                result.mieColumn = steepColumns.y;
                return result;
            }
        }
    }

    float2 normalizedColumns = integrateAtmosphericHalfColumn(
        impactDistanceSquared, max(0.0, solarProjectionMeters), max(solarProjectionMeters, exitMeters),
        planetRadiusMeters, inverseRayleighScaleHeight, inverseMieScaleHeight, includeMieColumn
    );
    if (solarProjectionMeters < 0.0) {
        normalizedColumns += integrateAtmosphericHalfColumn(
            impactDistanceSquared, 0.0, -solarProjectionMeters,
            planetRadiusMeters, inverseRayleighScaleHeight, inverseMieScaleHeight, includeMieColumn
        );
    }
    const float2 finalColumns = lerp(normalizedColumns, steepColumns, steepRayWeight);
    result.rayleighColumn = finalColumns.x;
    result.mieColumn = finalColumns.y;
    return result;
}

float3 atmosphericShellSunTransmittance(
    float3 samplePositionMeters, float sampleRadiusSquared, float rayleighDensity, float mieDensity,
    float3 sunDirectionUnit, float solarAngularRadiusRadians, float planetRadiusMeters, float atmosphereRadiusMeters,
    float densityScaleHeightMeters, float mieScaleHeightRatio, float3 physicalRayleigh, float3 physicalMieAndAbsorption,
    bool applyHorizonDiscMask = true, float groundFogExtinctionPerMeter = 0.0, float groundFogScaleHeightMeters = 1200.0,
    float stratosphericOzoneColumnScale = 0.0, float stratosphericOzoneCenterAltitudeMeters = 0.0,
    float stratosphericOzoneHalfWidthMeters = 0.0
) {
    const bool includeMieColumn =
        max(physicalMieAndAbsorption.x, max(physicalMieAndAbsorption.y, physicalMieAndAbsorption.z)) > 1.0e-7;
    const AtmosphericSunColumns sunColumns = integrateAtmosphericSunColumns(
        samplePositionMeters, sampleRadiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
        solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, densityScaleHeightMeters,
        mieScaleHeightRatio, includeMieColumn, applyHorizonDiscMask, groundFogExtinctionPerMeter,
        groundFogScaleHeightMeters, stratosphericOzoneColumnScale, stratosphericOzoneCenterAltitudeMeters,
        stratosphericOzoneHalfWidthMeters
    );
    if (sunColumns.visibleSolarFraction <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    return sunColumns.visibleSolarFraction * evaluateSpectralSolarTransmittanceRgb(
        sunColumns.rayleighColumn, sunColumns.mieColumn, sunColumns.fogOpticalDepth, physicalRayleigh.y,
        physicalMieAndAbsorption, sunColumns.stratosphericOzoneColumn
    );
}
