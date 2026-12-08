#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/ColumnRadiativeBalance.slang"

// Piecewise Voller-Prakash phase-boundary enthalpy knots and slopes matching PhaseEquilibrium.slang.
struct SurfacePhaseSegmentsGpu {
    bool hasPhaseTransition;
    bool hasIsothermalPlateau;
    float solidHeatCapacityRatio;
    float solidusTemperatureKelvin;
    float liquidusTemperatureKelvin;
    float solidusSpecificEnthalpy;
    float liquidusSpecificEnthalpy;
    float liquidEnthalpyOffset;
    float mushTemperatureSlope;
};

SurfacePhaseSegmentsGpu computeSurfacePhaseSegmentsGpu(GpuMaterialParameters thermodynamicMaterial) {
    SurfacePhaseSegmentsGpu segments;
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    segments.hasPhaseTransition = (latentTemperatureEquivalent > 0.0);
    if (!segments.hasPhaseTransition) {
        segments.hasIsothermalPlateau = false;
        segments.solidHeatCapacityRatio = 1.0;
        segments.solidusTemperatureKelvin = 0.0;
        segments.liquidusTemperatureKelvin = 0.0;
        segments.solidusSpecificEnthalpy = 0.0;
        segments.liquidusSpecificEnthalpy = 0.0;
        segments.liquidEnthalpyOffset = 0.0;
        segments.mushTemperatureSlope = 1.0;
        return segments;
    }

    segments.solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
    segments.solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
    segments.liquidusTemperatureKelvin = max(thermodynamicMaterial.densityAndThermodynamics.w, segments.solidusTemperatureKelvin);
    segments.solidusSpecificEnthalpy = segments.solidHeatCapacityRatio * segments.solidusTemperatureKelvin;
    segments.liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - segments.solidHeatCapacityRatio) * (segments.solidusTemperatureKelvin + segments.liquidusTemperatureKelvin);
    segments.liquidusSpecificEnthalpy = segments.liquidusTemperatureKelvin + segments.liquidEnthalpyOffset;

    const float meltingIntervalKelvin = segments.liquidusTemperatureKelvin - segments.solidusTemperatureKelvin;
    segments.hasIsothermalPlateau = (meltingIntervalKelvin <= 1.0e-4);
    segments.mushTemperatureSlope = segments.hasIsothermalPlateau
        ? 0.0
        : (meltingIntervalKelvin / max(segments.liquidusSpecificEnthalpy - segments.solidusSpecificEnthalpy, 1.0e-6));
    return segments;
}

// Piecewise Voller-Prakash surface temperature T(theta) and slope dT/dtheta matching PhaseEquilibrium.slang.
void evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
    float specificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    out float surfaceTemperatureKelvinOut,
    out float temperatureSlopeOut
) {
    const SurfacePhaseSegmentsGpu segments = computeSurfacePhaseSegmentsGpu(thermodynamicMaterial);
    if (!segments.hasPhaseTransition) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin, 0.0);
        temperatureSlopeOut = 1.0;
        return;
    }
    if (specificEnthalpyEquivalentKelvin <= segments.solidusSpecificEnthalpy) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin / segments.solidHeatCapacityRatio, 0.0);
        temperatureSlopeOut = 1.0 / segments.solidHeatCapacityRatio;
        return;
    }
    if (specificEnthalpyEquivalentKelvin >= segments.liquidusSpecificEnthalpy) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin - segments.liquidEnthalpyOffset, 0.0);
        temperatureSlopeOut = 1.0;
        return;
    }
    if (segments.hasIsothermalPlateau) {
        surfaceTemperatureKelvinOut = segments.solidusTemperatureKelvin;
        temperatureSlopeOut = 0.0;
        return;
    }
    const float denominator = max(segments.liquidusSpecificEnthalpy - segments.solidusSpecificEnthalpy, 1.0e-6);
    const float meltFraction = clamp((specificEnthalpyEquivalentKelvin - segments.solidusSpecificEnthalpy) / denominator, 0.0, 1.0);
    surfaceTemperatureKelvinOut =
        segments.solidusTemperatureKelvin + meltFraction * (segments.liquidusTemperatureKelvin - segments.solidusTemperatureKelvin);
    temperatureSlopeOut = segments.mushTemperatureSlope;
}

// Evaluates candidate surface temperature, delta temperature, and dT/dE without FP32 cancellation
// on small single-phase steps while switching to exact Voller-Prakash evaluation across phase knots.
void evaluateSurfaceTemperatureIncrementFromDeltaEnthalpyGpu(
    SurfacePhaseSegmentsGpu phaseSegments,
    GpuMaterialParameters thermodynamicMaterial,
    float startSurfaceSpecificEnthalpy,
    float startSurfaceTemperatureKelvin,
    float startSurfaceTemperatureSlope,
    float surfaceMinimumSpecificEnthalpy,
    float surfaceMaximumSpecificEnthalpy,
    float inverseSurfaceColumnHeatCapacity,
    float deltaSurfaceEnergyJoules,
    out float candidateSurfaceSpecificEnthalpyOut,
    out float candidateSurfaceTemperatureKelvinOut,
    out float deltaSurfaceTemperatureKelvinOut,
    out float surfaceTemperatureSlopeWithRespectToEnergyOut
) {
    const float deltaSurfaceSpecificEnthalpy = deltaSurfaceEnergyJoules * inverseSurfaceColumnHeatCapacity;
    const float rawCandidateSpecificEnthalpy = startSurfaceSpecificEnthalpy + deltaSurfaceSpecificEnthalpy;
    candidateSurfaceSpecificEnthalpyOut = clamp(
        rawCandidateSpecificEnthalpy, surfaceMinimumSpecificEnthalpy, surfaceMaximumSpecificEnthalpy
    );
    const bool staysWithinStartPhaseSegment = !phaseSegments.hasPhaseTransition ||
        (startSurfaceSpecificEnthalpy <= phaseSegments.solidusSpecificEnthalpy &&
         rawCandidateSpecificEnthalpy <= phaseSegments.solidusSpecificEnthalpy) ||
        (startSurfaceSpecificEnthalpy >= phaseSegments.liquidusSpecificEnthalpy &&
         rawCandidateSpecificEnthalpy >= phaseSegments.liquidusSpecificEnthalpy) ||
        (startSurfaceSpecificEnthalpy > phaseSegments.solidusSpecificEnthalpy &&
         startSurfaceSpecificEnthalpy < phaseSegments.liquidusSpecificEnthalpy &&
         rawCandidateSpecificEnthalpy > phaseSegments.solidusSpecificEnthalpy &&
         rawCandidateSpecificEnthalpy < phaseSegments.liquidusSpecificEnthalpy);
    if (staysWithinStartPhaseSegment &&
        candidateSurfaceSpecificEnthalpyOut == rawCandidateSpecificEnthalpy &&
        abs(deltaSurfaceSpecificEnthalpy) < 1.0e-4 * max(startSurfaceSpecificEnthalpy, 1.0)) {
        deltaSurfaceTemperatureKelvinOut = deltaSurfaceSpecificEnthalpy * startSurfaceTemperatureSlope;
        candidateSurfaceTemperatureKelvinOut = max(startSurfaceTemperatureKelvin + deltaSurfaceTemperatureKelvinOut, 0.0);
        surfaceTemperatureSlopeWithRespectToEnergyOut = startSurfaceTemperatureSlope * inverseSurfaceColumnHeatCapacity;
        return;
    }
    float candidateSlope = 0.0;
    evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
        candidateSurfaceSpecificEnthalpyOut,
        thermodynamicMaterial,
        candidateSurfaceTemperatureKelvinOut,
        candidateSlope
    );
    deltaSurfaceTemperatureKelvinOut = candidateSurfaceTemperatureKelvinOut - startSurfaceTemperatureKelvin;
    surfaceTemperatureSlopeWithRespectToEnergyOut = candidateSlope * inverseSurfaceColumnHeatCapacity;
}

// Resolves slope and directional exit knot for one segment (0=solid, 1=mush, 2=liquid) of piecewise sensible exchange.
void resolveSurfaceSensiblePhaseSegmentGpu(
    SurfacePhaseSegmentsGpu phaseSegments,
    int segmentIndex,
    bool coolingSurface,
    float solidusDepthEnthalpy,
    float liquidusDepthEnthalpy,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    out float segmentSlopeOut,
    out float segmentBoundaryDepthEnthalpyOut,
    out bool hasNextPhaseSegmentOut
) {
    segmentSlopeOut = 1.0;
    segmentBoundaryDepthEnthalpyOut = coolingSurface ? minimumSurfaceEnthalpy : maximumSurfaceEnthalpy;
    hasNextPhaseSegmentOut = false;
    if (!phaseSegments.hasPhaseTransition) {
        return;
    }
    if (segmentIndex == 2) {
        segmentSlopeOut = 1.0;
        if (coolingSurface) {
            segmentBoundaryDepthEnthalpyOut = max(liquidusDepthEnthalpy, minimumSurfaceEnthalpy);
            hasNextPhaseSegmentOut = (liquidusDepthEnthalpy > minimumSurfaceEnthalpy);
        }
    } else if (segmentIndex == 1) {
        segmentSlopeOut = phaseSegments.mushTemperatureSlope;
        if (coolingSurface) {
            segmentBoundaryDepthEnthalpyOut = max(solidusDepthEnthalpy, minimumSurfaceEnthalpy);
            hasNextPhaseSegmentOut = (solidusDepthEnthalpy > minimumSurfaceEnthalpy);
        } else {
            segmentBoundaryDepthEnthalpyOut = min(liquidusDepthEnthalpy, maximumSurfaceEnthalpy);
            hasNextPhaseSegmentOut = (liquidusDepthEnthalpy < maximumSurfaceEnthalpy);
        }
    } else {
        segmentSlopeOut = 1.0 / phaseSegments.solidHeatCapacityRatio;
        if (!coolingSurface) {
            segmentBoundaryDepthEnthalpyOut = min(solidusDepthEnthalpy, maximumSurfaceEnthalpy);
            hasNextPhaseSegmentOut = (solidusDepthEnthalpy < maximumSurfaceEnthalpy);
        }
    }
}

// Resolves phase-coupled surface albedo and thermal emissivity matching PhaseCoupledRadiativeBalance.slang.
void resolveAtmosphereSurfaceOpticalPropertiesGpu(
    float surfaceSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    GpuMaterialParameters opticalMaterialWithoutPhaseTransition,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    bool hasFluidColumn,
    out float surfaceAlbedoOut,
    out float surfaceThermalEmissivityOut
) {
    if (!hasFluidColumn) {
        surfaceAlbedoOut = 1.0;
        surfaceThermalEmissivityOut = 0.0;
        return;
    }
    const SurfacePhaseSegmentsGpu segments = computeSurfacePhaseSegmentsGpu(thermodynamicMaterial);
    if (!segments.hasPhaseTransition) {
        surfaceAlbedoOut = computeSurfaceSolarAlbedoGpu(opticalMaterialWithoutPhaseTransition);
        surfaceThermalEmissivityOut = clamp(opticalMaterialWithoutPhaseTransition.opticalSurfaceAndEmission.w, 0.0, 1.0);
        return;
    }

    const float lockupMeltFraction = 1.0 - kRheologicalLockupSolidFraction;
    const float enthalpyLockup =
        segments.solidusSpecificEnthalpy +
        lockupMeltFraction * (segments.liquidusSpecificEnthalpy - segments.solidusSpecificEnthalpy);
    const bool isLocked = surfaceSpecificEnthalpyEquivalentKelvin <= enthalpyLockup;

    surfaceAlbedoOut = isLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo;
    surfaceThermalEmissivityOut = clamp(isLocked ? solidThermalEmissivity : liquidThermalEmissivity, 0.0, 1.0);
}
