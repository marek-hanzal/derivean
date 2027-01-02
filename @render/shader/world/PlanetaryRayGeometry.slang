// Shared planetary ray-sphere geometry, concentric shell intersection with closest-approach U-span splitting,
// effective solid-planet occlusion, and lunar eclipse disc visibility helpers for sky, clouds, cirrus, and globe.
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"

struct PlanetaryRayFrame {
    float observerRadiusMeters;
    float observerProjectionMeters;
    float3 closestPointMeters;
    float impactDistanceSquared;
};

struct ConcentricShellRaySpans {
    float firstEntryMeters;
    float firstExitMeters;
    float secondEntryMeters;
    float secondExitMeters;
    float firstSpanMeters;
    float secondSpanMeters;
    float totalSpanMeters;
    bool hasSecondSpan;
    bool valid;
};

PlanetaryRayFrame buildPlanetaryRayFrame(float3 observerPositionMeters, float3 viewDirectionUnit) {
    PlanetaryRayFrame rayFrame;
    rayFrame.observerRadiusMeters = length(observerPositionMeters);
    rayFrame.observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    rayFrame.closestPointMeters = observerPositionMeters - rayFrame.observerProjectionMeters * viewDirectionUnit;
    rayFrame.impactDistanceSquared = dot(rayFrame.closestPointMeters, rayFrame.closestPointMeters);
    return rayFrame;
}

// Keep a minimal clearance below an observer standing inside a sub-datum basin or trench so the solid-planet
// occluder never clips behind the eye while preventing ground-level downward rays from tunneling through the solid
// planet to far-side clouds and keeping GPU occlusion aligned with the CPU horizon scissor.
float evaluateEffectiveSolidOccluderRadius(float requestedOccluderRadiusMeters, float observerRadiusMeters) {
    return min(requestedOccluderRadiusMeters, max(observerRadiusMeters - 10.0, 1.0));
}

bool intersectConcentricSphereShell(
    float observerProjectionMeters, float impactDistanceSquared, float innerRadiusMeters, float outerRadiusMeters,
    out float firstEntryMeters, out float firstExitMeters, out float secondEntryMeters, out float secondExitMeters
) {
    firstEntryMeters = 0.0;
    firstExitMeters = 0.0;
    secondEntryMeters = 0.0;
    secondExitMeters = 0.0;
    const float outerDiscriminant = outerRadiusMeters * outerRadiusMeters - impactDistanceSquared;
    if (outerDiscriminant <= 0.0) {
        return false;
    }
    const float outerHalfChord = sqrt(outerDiscriminant);
    const float innerDiscriminant = innerRadiusMeters * innerRadiusMeters - impactDistanceSquared;
    const float observerRadiusSquared = impactDistanceSquared + observerProjectionMeters * observerProjectionMeters;
    const float innerRadiusSquared = innerRadiusMeters * innerRadiusMeters;
    const float outerRadiusSquared = outerRadiusMeters * outerRadiusMeters;

    if (observerRadiusSquared < innerRadiusSquared) {
        if (innerDiscriminant <= 0.0) {
            return false;
        }
        firstEntryMeters = max(observerProjectionMeters, sqrt(innerDiscriminant));
        firstExitMeters = outerHalfChord;
    } else if (observerRadiusSquared <= outerRadiusSquared) {
        firstEntryMeters = observerProjectionMeters;
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    } else {
        firstEntryMeters = max(observerProjectionMeters, -outerHalfChord);
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    }
    if (firstExitMeters <= firstEntryMeters && secondExitMeters > secondEntryMeters) {
        firstEntryMeters = secondEntryMeters;
        firstExitMeters = secondExitMeters;
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }
    return firstExitMeters > firstEntryMeters;
}

// Intersects a concentric spherical shell [innerRadiusMeters, outerRadiusMeters], clips against solid-planet
// occlusion and maximum observer reach, and splits any single U-shaped span straddling closest approach (s = 0)
// into contiguous descending and ascending spans for exact C0 continuity across inner shell tangents.
ConcentricShellRaySpans intersectBoundedConcentricSphereShell(
    PlanetaryRayFrame rayFrame, float planetRadiusMeters, float innerRadiusMeters, float outerRadiusMeters,
    float maximumDistanceFromObserverMeters
) {
    ConcentricShellRaySpans spans;
    spans.firstEntryMeters = 0.0;
    spans.firstExitMeters = 0.0;
    spans.secondEntryMeters = 0.0;
    spans.secondExitMeters = 0.0;
    spans.firstSpanMeters = 0.0;
    spans.secondSpanMeters = 0.0;
    spans.totalSpanMeters = 0.0;
    spans.hasSecondSpan = false;
    spans.valid = false;

    float entryMeters = 0.0;
    float exitMeters = 0.0;
    float secondEntryMeters = 0.0;
    float secondExitMeters = 0.0;
    if (!intersectConcentricSphereShell(
            rayFrame.observerProjectionMeters, rayFrame.impactDistanceSquared, innerRadiusMeters, outerRadiusMeters,
            entryMeters, exitMeters, secondEntryMeters, secondExitMeters)) {
        return spans;
    }

    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(planetRadiusMeters, rayFrame.observerRadiusMeters);
    const float planetDiscriminant =
        effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - rayFrame.impactDistanceSquared;
    if (rayFrame.observerProjectionMeters < 0.0 && planetDiscriminant > 0.0) {
        exitMeters = min(exitMeters, -sqrt(planetDiscriminant));
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }

    const float maximumRayMeters = rayFrame.observerProjectionMeters + maximumDistanceFromObserverMeters;
    float clampedExitMeters = min(exitMeters, maximumRayMeters);
    if (clampedExitMeters <= entryMeters) {
        return spans;
    }
    float clampedSecondEntryMeters = max(secondEntryMeters, clampedExitMeters);
    float clampedSecondExitMeters = min(secondExitMeters, maximumRayMeters);
    if (clampedSecondExitMeters <= clampedSecondEntryMeters && entryMeters < 0.0 && clampedExitMeters > 0.0) {
        clampedSecondEntryMeters = 0.0;
        clampedSecondExitMeters = clampedExitMeters;
        clampedExitMeters = 0.0;
    }

    spans.firstEntryMeters = entryMeters;
    spans.firstExitMeters = clampedExitMeters;
    spans.secondEntryMeters = clampedSecondEntryMeters;
    spans.secondExitMeters = clampedSecondExitMeters;
    spans.firstSpanMeters = max(0.0, clampedExitMeters - entryMeters);
    spans.secondSpanMeters = max(0.0, clampedSecondExitMeters - clampedSecondEntryMeters);
    spans.totalSpanMeters = spans.firstSpanMeters + spans.secondSpanMeters;
    spans.hasSecondSpan = spans.secondSpanMeters > 0.0;
    spans.valid = spans.totalSpanMeters > 0.0;
    return spans;
}

void evaluateConcentricShellSpanMidpoint(
    PlanetaryRayFrame rayFrame, ConcentricShellRaySpans spans, float3 viewDirectionUnit,
    out float3 midpointPositionOut, out float midpointRadiusMetersOut, out float midpointDistanceFromObserverOut
) {
    const float firstSpanMidpointRayMeters = 0.5 * (spans.firstEntryMeters + spans.firstExitMeters);
    const float3 firstSpanMidpointPosition =
        rayFrame.closestPointMeters + viewDirectionUnit * firstSpanMidpointRayMeters;
    midpointRadiusMetersOut = length(firstSpanMidpointPosition);
    midpointPositionOut = firstSpanMidpointPosition;
    midpointDistanceFromObserverOut = max(0.0, firstSpanMidpointRayMeters - rayFrame.observerProjectionMeters);
    if (spans.hasSecondSpan) {
        const float secondSpanWeight = spans.secondSpanMeters / max(spans.totalSpanMeters, 1.0e-3);
        const float secondSpanMidpointRayMeters = 0.5 * (spans.secondEntryMeters + spans.secondExitMeters);
        const float3 secondSpanMidpointPosition =
            rayFrame.closestPointMeters + viewDirectionUnit * secondSpanMidpointRayMeters;
        const float secondSpanMidpointRadiusMeters = length(secondSpanMidpointPosition);
        const float3 firstMidpointUnit = firstSpanMidpointPosition / max(midpointRadiusMetersOut, 1.0);
        const float3 secondMidpointUnit = secondSpanMidpointPosition / max(secondSpanMidpointRadiusMeters, 1.0);
        midpointRadiusMetersOut = lerp(midpointRadiusMetersOut, secondSpanMidpointRadiusMeters, secondSpanWeight);
        const float3 blendedMidpointDirection = lerp(firstMidpointUnit, secondMidpointUnit, secondSpanWeight);
        const float blendedLengthSquared = dot(blendedMidpointDirection, blendedMidpointDirection);
        midpointPositionOut =
            (blendedLengthSquared > 1.0e-12 ? (blendedMidpointDirection * rsqrt(blendedLengthSquared)) : firstMidpointUnit) *
            midpointRadiusMetersOut;
        midpointDistanceFromObserverOut = max(
            0.0,
            lerp(firstSpanMidpointRayMeters, secondSpanMidpointRayMeters, secondSpanWeight) -
                rayFrame.observerProjectionMeters
        );
    }
}

float evaluateLunarSolarVisibilityAtRadii(float3 samplePointInRadii, EclipseGeometry eclipseGeometry) {
    return evaluateVisibleSolarDiscFraction(
        eclipseGeometry.sunCenterAndRadius.xyz - samplePointInRadii,
        eclipseGeometry.sunCenterAndRadius.w,
        eclipseGeometry.moonCenterAndRadius.xyz - samplePointInRadii,
        eclipseGeometry.moonCenterAndRadius.w
    );
}

float evaluateLunarSolarVisibilityAtMeters(
    float3 samplePositionMeters, float planetRadiusMeters, EclipseGeometry eclipseGeometry, bool enableLunarEclipse
) {
    if (!enableLunarEclipse) {
        return 1.0;
    }
    return evaluateLunarSolarVisibilityAtRadii(samplePositionMeters / max(planetRadiusMeters, 1.0), eclipseGeometry);
}

// Pure value-returning step clipper (zero out/inout thread pointers -> zero Metal stack allocas).
// Returns (effectiveStepMeters, sampleRayMeters); effectiveStepMeters <= 0.0 signals ray termination at terrain.
float2 evaluateConcentricShellSurfaceClippedStep(
    float stepStartRayMeters, float observerProjectionMeters, float localStepMeters, float localDitherFraction,
    float maximumSurfaceDistanceMeters
) {
    const float stepStartDistanceFromObserver = max(0.0, stepStartRayMeters - observerProjectionMeters);
    if (stepStartDistanceFromObserver >= maximumSurfaceDistanceMeters) {
        return float2(0.0, stepStartRayMeters);
    }
    const float effectiveStepMeters = min(localStepMeters, maximumSurfaceDistanceMeters - stepStartDistanceFromObserver);
    if (effectiveStepMeters <= 1.0e-3) {
        return float2(0.0, stepStartRayMeters);
    }
    return float2(effectiveStepMeters, stepStartRayMeters + localDitherFraction * effectiveStepMeters);
}
