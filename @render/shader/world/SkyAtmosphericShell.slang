#pragma once

// Exponential spherical atmosphere and single scattering along view and solar rays.
// See Bruneton & Neyret (2008) and the atmospheric rendering entry in docs/credits.md.
static const float3 referenceRayleighOpticalDepth = float3(0.04872, 0.11340, 0.27804);
static const float3 referenceMieOpticalDepth = float3(0.01968, 0.02400, 0.02976);
static const float3 referenceOzoneOpticalDepth = float3(0.02200, 0.03600, 0.00200);
static const float referenceMieAsymmetry = 0.74;
static const float atmosphereTopInScaleHeights = 12.0;

float atmosphericDensityAt(
    float distanceFromCenterSquared, float planetRadiusMeters, float densityScaleHeightMeters
) {
    const float altitudeMeters = max(0.0, sqrt(distanceFromCenterSquared) - planetRadiusMeters);
    return exp(-altitudeMeters / densityScaleHeightMeters);
}

// Integrate on one side of closest approach. Quadratic spacing puts more samples where the air is densest.
float integrateAtmosphericHalfColumn(
    float impactDistanceSquared, float startMeters, float endMeters,
    float planetRadiusMeters, float densityScaleHeightMeters
) {
    static const int sampleCount = 6;
    const float intervalMeters = endMeters - startMeters;
    float normalizedColumn = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float fractionAtStart = float(sampleIndex) / float(sampleCount);
        const float fractionAtEnd = float(sampleIndex + 1) / float(sampleCount);
        const float leftMeters = startMeters + intervalMeters * fractionAtStart * fractionAtStart;
        const float rightMeters = startMeters + intervalMeters * fractionAtEnd * fractionAtEnd;
        const float sampleDistanceMeters = (leftMeters + rightMeters) * 0.5;
        normalizedColumn += (rightMeters - leftMeters) * atmosphericDensityAt(
            impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters,
            planetRadiusMeters, densityScaleHeightMeters
        );
    }
    return normalizedColumn / densityScaleHeightMeters;
}

float3 atmosphericShellSunTransmittance(
    float3 samplePositionMeters, float sampleRadiusSquared, float sampleDensity, float3 sunDirectionUnit,
    float solarAngularRadiusRadians, float planetRadiusMeters, float atmosphereRadiusMeters,
    float densityScaleHeightMeters, float3 surfaceExtinctionOpticalDepth
) {
    const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
    const float solarZenithCosine = clamp(dot(samplePositionMeters, sunDirectionUnit) / sampleRadiusMeters, -1.0, 1.0);
    const float radiusRatio = planetRadiusMeters / sampleRadiusMeters;
    const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    // Bruneton (2017): approximate the visible area of the finite solar disc at the local horizon.
    const float transitionHalfWidth = radiusRatio * solarAngularRadiusRadians;
    const float visibleSolarFraction = smoothstep(
        horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth, solarZenithCosine
    );
    if (visibleSolarFraction <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }

    // When the center of the Sun is behind the planet, use the tangent optical path for its visible upper limb.
    const float solarProjectionMeters = max(solarZenithCosine, horizonZenithCosine) * sampleRadiusMeters;
    const float solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const float impactDistanceSquared = max(0.0, sampleRadiusSquared - solarProjectionSquared);
    // Retain the small positive projection term at the upper tangency before taking the square root.
    const float exitDiscriminant = (atmosphereRadiusMeters * atmosphereRadiusMeters - sampleRadiusSquared) +
        solarProjectionSquared;
    const float exitMeters = sqrt(max(0.0, exitDiscriminant));

    float steepRayWeight = 0.0;
    float steepRayColumn = 0.0;
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const float cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const float cosineAtExit = exitMeters / atmosphereRadiusMeters;
        const float relativeCosineChange = 1.0 - cosineAtStart / max(cosineAtExit, cosineAtStart);
        // Outbound secant decreases monotonically. The two endpoint secants bound the slant column.
        // Their midpoint has at most about 1% relative error over this blend range.
        steepRayWeight = 1.0 - smoothstep(0.01, 0.02, relativeCosineChange);
        if (steepRayWeight > 0.0) {
            const float verticalColumn = max(0.0, sampleDensity - exp(-atmosphereTopInScaleHeights));
            steepRayColumn = verticalColumn * 0.5 * (1.0 / cosineAtStart + 1.0 / cosineAtExit);
            if (steepRayWeight >= 1.0) {
                return visibleSolarFraction * exp(-surfaceExtinctionOpticalDepth * steepRayColumn);
            }
        }
    }

    float normalizedColumn = integrateAtmosphericHalfColumn(
        impactDistanceSquared, max(0.0, solarProjectionMeters), max(solarProjectionMeters, exitMeters),
        planetRadiusMeters, densityScaleHeightMeters
    );
    if (solarProjectionMeters < 0.0) {
        normalizedColumn += integrateAtmosphericHalfColumn(
            impactDistanceSquared, 0.0, -solarProjectionMeters,
            planetRadiusMeters, densityScaleHeightMeters
        );
    }
    return visibleSolarFraction * exp(
        -surfaceExtinctionOpticalDepth * lerp(normalizedColumn, steepRayColumn, steepRayWeight)
    );
}

float3 evaluateAtmosphericShellRadiance(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float surfacePressureScale, float solarAngularRadiusRadians, out float3 viewTransmittance,
    float visibleSurfaceDistanceMeters = -1.0
) {
    viewTransmittance = float3(1.0, 1.0, 1.0);
    // At twelve scale heights < 0.0007% of the vertical exponential column is above the shell.
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * densityScaleHeightMeters;
    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
    const float atmosphereDiscriminant = atmosphereRadiusMeters * atmosphereRadiusMeters - impactDistanceSquared;
    if (atmosphereDiscriminant <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
    const float startMeters = max(observerProjectionMeters, -atmosphereHalfChordMeters);
    float endMeters = atmosphereHalfChordMeters;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        // The rasterized geometry terminates the view ray at its real depth in the rendered scene.
        endMeters = min(endMeters, observerProjectionMeters + visibleSurfaceDistanceMeters);
    } else {
        const float surfaceDiscriminant = planetRadiusMeters * planetRadiusMeters - impactDistanceSquared;
        if (observerProjectionMeters < 0.0 && surfaceDiscriminant > 0.0) {
            endMeters = -sqrt(surfaceDiscriminant);
        }
    }
    if (endMeters <= startMeters) {
        return float3(0.0, 0.0, 0.0);
    }

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float rayleighPhase = 0.75 * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
    const float mieAsymmetrySquared = referenceMieAsymmetry * referenceMieAsymmetry;
    const float miePhase = (1.0 - mieAsymmetrySquared) /
        pow(1.0 + mieAsymmetrySquared - 2.0 * referenceMieAsymmetry * cosineScatteringAngle, 1.5);
    const float3 referenceExtinction = referenceRayleighOpticalDepth + referenceMieOpticalDepth +
        referenceOzoneOpticalDepth;
    const float3 scatteringFraction =
        (referenceRayleighOpticalDepth * rayleighPhase + referenceMieOpticalDepth * miePhase) / referenceExtinction;
    const float3 surfaceExtinctionOpticalDepth = referenceExtinction * surfacePressureScale;

    // Integrate the Beer-Lambert loss analytically within each constant-density midpoint segment.
    // The sample count resolves the denser tangent path without a precomputed texture or a second draw.
    static const int sampleCount = 12;
    const float stepMeters = (endMeters - startMeters) / float(sampleCount);
    float3 radiance = float3(0.0, 0.0, 0.0);
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float sampleDistanceMeters = startMeters + (float(sampleIndex) + 0.5) * stepMeters;
        const float sampleRadiusSquared = impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters;
        const float sampleDensity = atmosphericDensityAt(sampleRadiusSquared, planetRadiusMeters, densityScaleHeightMeters);
        const float3 segmentTransmittance = exp(
            -surfaceExtinctionOpticalDepth * (sampleDensity * stepMeters / densityScaleHeightMeters)
        );
        if (solarLuminosityScale > 0.0) {
            const float3 sunlight = atmosphericShellSunTransmittance(
                closestPointMeters + viewDirectionUnit * sampleDistanceMeters, sampleRadiusSquared, sampleDensity,
                sunDirectionUnit, solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters,
                densityScaleHeightMeters, surfaceExtinctionOpticalDepth
            );
            radiance += viewTransmittance * (1.0 - segmentTransmittance) * scatteringFraction * sunlight;
        }
        viewTransmittance *= segmentTransmittance;
    }
    return radiance * solarLuminosityScale;
}
