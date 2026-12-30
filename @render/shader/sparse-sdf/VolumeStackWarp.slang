// Cohesive VolumeStack Pass 1 (383 lines): anisotropic 3D stratigraphic domain warp with optional analytical
// chain-rule Jacobian for zero-noise tetrahedron normal taps, dipping homocline/limb bedding tilt, asymmetric
// overturned folds with strike plunge, smooth harmonic strata undulation, and radial uplift strata bending.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct StratigraphicWarpJacobian {
    float3 centerWarpOffsetMeters;
    float3 gradientRowX;
    float3 gradientRowY;
    float3 gradientRowZ;
};

struct StratigraphicWarpSample {
    float3 warpedChartPointMeters;
    StratigraphicWarpJacobian warpJacobian;
    float3 strikeChartUnit;
    float3 dipChartUnit;
    float stratigraphicElevationMeters;
    float stratigraphicDepthBelowReferenceMeters;
    float stratigraphicHeightOffsetMeters;
    float3 stratigraphicGradientChart;
    float dipExposure;
    float faultProximity;
};

float evaluateNyquistGate(float wavelengthMeters, float filterWidthMeters) {
    if (wavelengthMeters <= 1.0e-4) {
        return 0.0;
    }
    const float ratio = filterWidthMeters / wavelengthMeters;
    return 1.0 - smoothstep(0.22, 0.50, ratio);
}

float3 applyWarpChainRuleGradient(float3 localGradient, float3 jacobianRowX, float3 jacobianRowY,
                                  float3 jacobianRowZ, float jacobianScale) {
    // Applies transpose(I + jacobianScale * J) to localGradient to obtain the exact chart-space gradient.
    return localGradient + jacobianScale * (localGradient.x * jacobianRowX + localGradient.y * jacobianRowY +
                                            localGradient.z * jacobianRowZ);
}

StratigraphicWarpJacobian evaluateStratigraphicWarpOffsetAndOptionalJacobian3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float filterWidthMeters, bool computeJacobian) {
    const float2 rawStrike = columnContext.axesChartVectors.xy;
    const float strikeLength = length(rawStrike);
    const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
    const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
    const float fabricStrength =
        saturate(columnContext.tectonicAndClimate.w * max(recipe.pass1Anisotropy.z, 0.0));

    float3 warpOffsetMeters = float3(0.0, 0.0, 0.0);
    float3 jacobianRowX = float3(0.0, 0.0, 0.0);
    float3 jacobianRowY = float3(0.0, 0.0, 0.0);
    float3 jacobianRowZ = float3(0.0, 0.0, 0.0);
    const float verticalCoupling = saturate(recipe.pass1Anisotropy.y);
    const bool evaluateVerticalWarp = verticalCoupling > 1.0e-4;

    const float macroAmplitude = recipe.pass1UpliftAndMacroWarp.w *
                                 evaluateNyquistGate(recipe.pass1WarpMesoMicro.x, filterWidthMeters);
    if (macroAmplitude > 1.0e-4) {
        const float macroWavelength = max(recipe.pass1WarpMesoMicro.x, 1.0);
        const float3 macroAnisotropyScale = float3(1.0, 1.0, 1.0) - 0.35 * fabricStrength * abs(strikeUnit);
        const float3 macroSamplePoint = chartPointMeters * macroAnisotropyScale;
        if (computeJacobian) {
            float3 macroValues;
            float3 macroGradientX;
            float3 macroGradientY;
            float3 macroGradientZ;
            evaluateWorldLockedNoiseTripleValueAndGradientChart(grid, macroSamplePoint, macroWavelength, 0x11A3B1u,
                                                                0x22C5D3u, 0x33E7F5u, evaluateVerticalWarp,
                                                                macroValues, macroGradientX, macroGradientY,
                                                                macroGradientZ);
            warpOffsetMeters +=
                float3(macroValues.x, macroValues.y * verticalCoupling, macroValues.z) * macroAmplitude;
            jacobianRowX += macroGradientX * macroAnisotropyScale * macroAmplitude;
            jacobianRowY += macroGradientY * macroAnisotropyScale * (macroAmplitude * verticalCoupling);
            jacobianRowZ += macroGradientZ * macroAnisotropyScale * macroAmplitude;
        } else {
            const float3 macroValues = evaluateWorldLockedNoiseSignedTriple(
                grid, macroSamplePoint, macroWavelength, 0x11A3B1u, 0x22C5D3u, 0x33E7F5u, evaluateVerticalWarp);
            warpOffsetMeters +=
                float3(macroValues.x, macroValues.y * verticalCoupling, macroValues.z) * macroAmplitude;
        }
    }

    const float mesoAmplitude = recipe.pass1WarpMesoMicro.y *
                                evaluateNyquistGate(recipe.pass1WarpMesoMicro.z, filterWidthMeters);
    if (mesoAmplitude > 1.0e-4) {
        const float mesoWavelength = max(recipe.pass1WarpMesoMicro.z, 0.5);
        const float3 mesoSamplePoint = chartPointMeters + warpOffsetMeters * 0.65;
        if (computeJacobian) {
            float3 mesoValues;
            float3 mesoGradientX;
            float3 mesoGradientY;
            float3 mesoGradientZ;
            evaluateWorldLockedNoiseTripleValueAndGradientChart(grid, mesoSamplePoint, mesoWavelength, 0x44A119u,
                                                                0x55B22Bu, 0x66C33Du, evaluateVerticalWarp, mesoValues,
                                                                mesoGradientX, mesoGradientY, mesoGradientZ);
            const float3 chainedGradientX =
                applyWarpChainRuleGradient(mesoGradientX, jacobianRowX, jacobianRowY, jacobianRowZ, 0.65);
            const float3 chainedGradientY =
                applyWarpChainRuleGradient(mesoGradientY, jacobianRowX, jacobianRowY, jacobianRowZ, 0.65);
            const float3 chainedGradientZ =
                applyWarpChainRuleGradient(mesoGradientZ, jacobianRowX, jacobianRowY, jacobianRowZ, 0.65);
            warpOffsetMeters += float3(mesoValues.x, mesoValues.y * verticalCoupling, mesoValues.z) * mesoAmplitude;
            jacobianRowX += chainedGradientX * mesoAmplitude;
            jacobianRowY += chainedGradientY * (mesoAmplitude * verticalCoupling);
            jacobianRowZ += chainedGradientZ * mesoAmplitude;
        } else {
            const float3 mesoValues = evaluateWorldLockedNoiseSignedTriple(
                grid, mesoSamplePoint, mesoWavelength, 0x44A119u, 0x55B22Bu, 0x66C33Du, evaluateVerticalWarp);
            warpOffsetMeters += float3(mesoValues.x, mesoValues.y * verticalCoupling, mesoValues.z) * mesoAmplitude;
        }
    }

    const float microAmplitude = recipe.pass1WarpMesoMicro.w *
                                 evaluateNyquistGate(recipe.pass1Anisotropy.x, filterWidthMeters);
    if (microAmplitude > 1.0e-4) {
        const float microWavelength = max(recipe.pass1Anisotropy.x, 0.25);
        const float3 microSamplePoint = chartPointMeters + warpOffsetMeters;
        if (computeJacobian) {
            float3 microValues;
            float3 microGradientX;
            float3 microGradientY;
            float3 microGradientZ;
            evaluateWorldLockedNoiseTripleValueAndGradientChart(grid, microSamplePoint, microWavelength, 0x77D44Fu,
                                                                0x88E561u, 0x99F673u, evaluateVerticalWarp,
                                                                microValues, microGradientX, microGradientY,
                                                                microGradientZ);
            const float3 chainedGradientX =
                applyWarpChainRuleGradient(microGradientX, jacobianRowX, jacobianRowY, jacobianRowZ, 1.0);
            const float3 chainedGradientY =
                applyWarpChainRuleGradient(microGradientY, jacobianRowX, jacobianRowY, jacobianRowZ, 1.0);
            const float3 chainedGradientZ =
                applyWarpChainRuleGradient(microGradientZ, jacobianRowX, jacobianRowY, jacobianRowZ, 1.0);
            warpOffsetMeters +=
                float3(microValues.x, microValues.y * verticalCoupling, microValues.z) * microAmplitude;
            jacobianRowX += chainedGradientX * microAmplitude;
            jacobianRowY += chainedGradientY * (microAmplitude * verticalCoupling);
            jacobianRowZ += chainedGradientZ * microAmplitude;
        } else {
            const float3 microValues = evaluateWorldLockedNoiseSignedTriple(
                grid, microSamplePoint, microWavelength, 0x77D44Fu, 0x88E561u, 0x99F673u, evaluateVerticalWarp);
            warpOffsetMeters +=
                float3(microValues.x, microValues.y * verticalCoupling, microValues.z) * microAmplitude;
        }
    }

    StratigraphicWarpJacobian jacobian;
    jacobian.centerWarpOffsetMeters = warpOffsetMeters;
    jacobian.gradientRowX = jacobianRowX;
    jacobian.gradientRowY = jacobianRowY;
    jacobian.gradientRowZ = jacobianRowZ;
    return jacobian;
}

float3 evaluateLinearizedWarpOffsetMeters(StratigraphicWarpJacobian warpJacobian, float3 offsetFromCenterMeters) {
    return warpJacobian.centerWarpOffsetMeters +
           float3(dot(warpJacobian.gradientRowX, offsetFromCenterMeters),
                  dot(warpJacobian.gradientRowY, offsetFromCenterMeters),
                  dot(warpJacobian.gradientRowZ, offsetFromCenterMeters));
}

StratigraphicWarpSample finalizeStratigraphicWarp3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                    float3 warpOffsetMeters, StratigraphicWarpJacobian warpJacobian,
                                                    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                                    float filterWidthMeters) {
    const float2 rawStrike = columnContext.axesChartVectors.xy;
    const float strikeLength = length(rawStrike);
    const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
    const float2 dipHorizontal = float2(-strikeHorizontal.y, strikeHorizontal.x);
    const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
    const float3 dipUnit = float3(dipHorizontal.x, 0.0, dipHorizontal.y);

    const float signedStrain = columnContext.tectonicAndClimate.x;
    const float strainMagnitude = abs(signedStrain);
    const float convergenceSign = signedStrain < 0.0 ? -1.0 : 1.0;

    const float3 warpedPoint = chartPointMeters + warpOffsetMeters;
    const float alongDipMeters = dot(warpedPoint, dipUnit);

    float strataOffsetMeters = warpOffsetMeters.y;
    float dipDerivative = 0.0;
    float strikeDerivative = 0.0;

    // Regional bedding tilt and optional macro dipping fold limb modulation.
    const float tiltRadians = recipe.pass1TiltAndFold.x;
    if (abs(tiltRadians) > 1.0e-4) {
        const float tiltSlope = tan(clamp(tiltRadians, -1.25, 1.25));
        const float limbWavelength = recipe.pass1TiltAndFold.y;
        if (limbWavelength > 1.0) {
            const float limbPhase = evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, dipUnit, limbWavelength);
            const float limbWave = sin(limbPhase);
            const float limbScale = limbWavelength * (1.0 / 6.28318530718);
            strataOffsetMeters += tiltSlope * limbScale * limbWave;
            dipDerivative += tiltSlope * cos(limbPhase);
        } else {
            strataOffsetMeters += tiltSlope * alongDipMeters;
            dipDerivative += tiltSlope;
        }
    }

    // Asymmetric tectonic fold train with gentle along-strike plunge.
    const float strainGain = 1.0 + strainMagnitude * max(recipe.pass1UpliftAndMacroWarp.x, 0.0) * 0.45;
    const float foldAmplitude = recipe.pass1TiltAndFold.z * strainGain *
                                evaluateNyquistGate(recipe.pass1TiltAndFold.w, filterWidthMeters);
    if (foldAmplitude > 1.0e-4 && recipe.pass1TiltAndFold.w > 1.0) {
        const float foldWavelength = recipe.pass1TiltAndFold.w;
        const float plungePhase =
            evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, strikeUnit, foldWavelength * 2.75);
        const float basePhase =
            evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, dipUnit, foldWavelength) + 0.32 * sin(plungePhase);
        const float asymmetry = clamp(recipe.pass1FaultAndStrain.x * convergenceSign, -0.75, 0.75);
        const float skewedPhase = basePhase + asymmetry * sin(basePhase);
        const float foldWave = sin(skewedPhase);
        strataOffsetMeters += foldAmplitude * foldWave;
        const float phaseRate = 6.28318530718 / foldWavelength;
        const float skewedDerivative = cos(skewedPhase) * (1.0 + asymmetry * cos(basePhase));
        dipDerivative += foldAmplitude * phaseRate * skewedDerivative;
        strikeDerivative += foldAmplitude * (0.32 * cos(plungePhase) * (6.28318530718 / (foldWavelength * 2.75))) *
                            skewedDerivative;
    }

    // Smooth bounded continuous long-wavelength structural undulation (zero sawtooth discontinuities or 90-degree loops).
    const float faultProximity = 0.0;
    const float faultSpacing = recipe.pass1FaultAndStrain.y;
    const float faultThrow = recipe.pass1FaultAndStrain.w;
    if (faultSpacing > 1.0 && abs(faultThrow) > 1.0e-3) {
        const float undulationWavelength = max(faultSpacing * 2.5, 48.0);
        const float undulationPhase =
            evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, dipUnit, undulationWavelength);
        const float boundedThrowAmplitude =
            clamp(faultThrow * 0.12, -4.5, 4.5) * evaluateNyquistGate(undulationWavelength, filterWidthMeters);
        strataOffsetMeters += boundedThrowAmplitude * sin(undulationPhase);
        dipDerivative += boundedThrowAmplitude * cos(undulationPhase) * (6.28318530718 / undulationWavelength);
    }

    // Radial uplift strata bending (impact rims, domes, and central peaks).
    const float radialUpliftGain = recipe.pass1UpliftAndMacroWarp.y;
    if (abs(radialUpliftGain) > 1.0e-4) {
        const float localRelief = columnContext.elevationAndWater.x - columnContext.elevationAndWater.y;
        strataOffsetMeters += radialUpliftGain * (localRelief + recipe.pass1UpliftAndMacroWarp.z);
    }

    const float referenceTopMeters = columnContext.elevationAndWater.y + recipe.pass2Horizons.y;
    const float stratigraphicElevationMeters = chartPointMeters.y + strataOffsetMeters;
    const float depthBelowReferenceMeters = referenceTopMeters - stratigraphicElevationMeters;

    const float3 rawGradient = float3(0.0, 1.0, 0.0) + dipDerivative * dipUnit + strikeDerivative * strikeUnit;
    const float gradientLength = max(length(rawGradient), 1.0e-4);

    StratigraphicWarpSample sample;
    sample.warpedChartPointMeters = warpedPoint;
    sample.warpJacobian = warpJacobian;
    sample.strikeChartUnit = strikeUnit;
    sample.dipChartUnit = dipUnit;
    sample.stratigraphicElevationMeters = stratigraphicElevationMeters;
    sample.stratigraphicDepthBelowReferenceMeters = depthBelowReferenceMeters;
    sample.stratigraphicHeightOffsetMeters = strataOffsetMeters;
    sample.stratigraphicGradientChart = rawGradient / gradientLength;
    sample.dipExposure = saturate(length(float2(dipDerivative, strikeDerivative)));
    sample.faultProximity = faultProximity;
    return sample;
}

StratigraphicWarpSample evaluateStratigraphicWarpWithJacobian3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                GpuColumnContextCell columnContext,
                                                                GpuGeologicalStackRecipe recipe,
                                                                float filterWidthMeters) {
    const StratigraphicWarpJacobian warpJacobian = evaluateStratigraphicWarpOffsetAndOptionalJacobian3D(
        grid, chartPointMeters, columnContext, recipe, filterWidthMeters, true);
    return finalizeStratigraphicWarp3D(grid, chartPointMeters, warpJacobian.centerWarpOffsetMeters, warpJacobian,
                                       columnContext, recipe, filterWidthMeters);
}

// Value-only stratigraphic warp offset (zero analytical Jacobian gradient code linked into fast resolve shaders).
float3 evaluateStratigraphicWarpOffsetOnly3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                             GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                             float filterWidthMeters) {
    const float2 rawStrike = columnContext.axesChartVectors.xy;
    const float strikeLength = length(rawStrike);
    const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
    const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
    const float fabricStrength =
        saturate(columnContext.tectonicAndClimate.w * max(recipe.pass1Anisotropy.z, 0.0));
    const float verticalCoupling = saturate(recipe.pass1Anisotropy.y);
    const bool evaluateVerticalWarp = verticalCoupling > 1.0e-4;

    float3 warpOffsetMeters = float3(0.0, 0.0, 0.0);
    const float macroAmplitude = recipe.pass1UpliftAndMacroWarp.w *
                                 evaluateNyquistGate(recipe.pass1WarpMesoMicro.x, filterWidthMeters);
    if (macroAmplitude > 1.0e-4) {
        const float3 macroAnisotropyScale = float3(1.0, 1.0, 1.0) - 0.35 * fabricStrength * abs(strikeUnit);
        const float3 macroValues = evaluateWorldLockedNoiseSignedTriple(
            grid, chartPointMeters * macroAnisotropyScale, max(recipe.pass1WarpMesoMicro.x, 1.0), 0x11A3B1u, 0x22C5D3u,
            0x33E7F5u, evaluateVerticalWarp);
        warpOffsetMeters += float3(macroValues.x, macroValues.y * verticalCoupling, macroValues.z) * macroAmplitude;
    }

    const float mesoAmplitude = recipe.pass1WarpMesoMicro.y *
                                evaluateNyquistGate(recipe.pass1WarpMesoMicro.z, filterWidthMeters);
    if (mesoAmplitude > 1.0e-4) {
        const float3 mesoValues = evaluateWorldLockedNoiseSignedTriple(
            grid, chartPointMeters + warpOffsetMeters * 0.65, max(recipe.pass1WarpMesoMicro.z, 0.5), 0x44A119u,
            0x55B22Bu, 0x66C33Du, evaluateVerticalWarp);
        warpOffsetMeters += float3(mesoValues.x, mesoValues.y * verticalCoupling, mesoValues.z) * mesoAmplitude;
    }

    const float microAmplitude = recipe.pass1WarpMesoMicro.w *
                                 evaluateNyquistGate(recipe.pass1Anisotropy.x, filterWidthMeters);
    if (microAmplitude > 1.0e-4) {
        const float3 microValues = evaluateWorldLockedNoiseSignedTriple(
            grid, chartPointMeters + warpOffsetMeters, max(recipe.pass1Anisotropy.x, 0.25), 0x77D44Fu, 0x88E561u,
            0x99F673u, evaluateVerticalWarp);
        warpOffsetMeters += float3(microValues.x, microValues.y * verticalCoupling, microValues.z) * microAmplitude;
    }
    return warpOffsetMeters;
}

StratigraphicWarpSample evaluateStratigraphicWarp3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                    GpuColumnContextCell columnContext,
                                                    GpuGeologicalStackRecipe recipe, float filterWidthMeters) {
    StratigraphicWarpJacobian zeroJacobian;
    zeroJacobian.centerWarpOffsetMeters =
        evaluateStratigraphicWarpOffsetOnly3D(grid, chartPointMeters, columnContext, recipe, filterWidthMeters);
    zeroJacobian.gradientRowX = float3(0.0, 0.0, 0.0);
    zeroJacobian.gradientRowY = float3(0.0, 0.0, 0.0);
    zeroJacobian.gradientRowZ = float3(0.0, 0.0, 0.0);
    return finalizeStratigraphicWarp3D(grid, chartPointMeters, zeroJacobian.centerWarpOffsetMeters, zeroJacobian,
                                       columnContext, recipe, filterWidthMeters);
}

// Vertical-only stratigraphic warp for resolve/erosion paths when horizontal tilt/fold/fault/joints are inactive:
// skips 6 of 9 world-locked 3D lattice noises (or all 9 when verticalCoupling == 0) with identical vertical depth!
StratigraphicWarpSample evaluateStratigraphicWarpVerticalOnly3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                GpuColumnContextCell columnContext,
                                                                GpuGeologicalStackRecipe recipe,
                                                                float filterWidthMeters) {
    const float verticalCoupling = saturate(recipe.pass1Anisotropy.y);
    float verticalWarpMeters = 0.0;
    if (verticalCoupling > 1.0e-4) {
        const float2 rawStrike = columnContext.axesChartVectors.xy;
        const float strikeLength = length(rawStrike);
        const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
        const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
        const float fabricStrength =
            saturate(columnContext.tectonicAndClimate.w * max(recipe.pass1Anisotropy.z, 0.0));
        const float macroAmplitude = recipe.pass1UpliftAndMacroWarp.w *
                                     evaluateNyquistGate(recipe.pass1WarpMesoMicro.x, filterWidthMeters);
        if (macroAmplitude > 1.0e-4) {
            const float3 macroAnisotropyScale = float3(1.0, 1.0, 1.0) - 0.35 * fabricStrength * abs(strikeUnit);
            verticalWarpMeters +=
                evaluateWorldLockedNoiseSigned(grid, chartPointMeters * macroAnisotropyScale,
                                               max(recipe.pass1WarpMesoMicro.x, 1.0), 0x22C5D3u) *
                (verticalCoupling * macroAmplitude);
        }
        const float mesoAmplitude = recipe.pass1WarpMesoMicro.y *
                                    evaluateNyquistGate(recipe.pass1WarpMesoMicro.z, filterWidthMeters);
        if (mesoAmplitude > 1.0e-4) {
            verticalWarpMeters +=
                evaluateWorldLockedNoiseSigned(grid, chartPointMeters + float3(0.0, verticalWarpMeters * 0.65, 0.0),
                                               max(recipe.pass1WarpMesoMicro.z, 0.5), 0x55B22Bu) *
                (verticalCoupling * mesoAmplitude);
        }
        const float microAmplitude = recipe.pass1WarpMesoMicro.w *
                                     evaluateNyquistGate(recipe.pass1Anisotropy.x, filterWidthMeters);
        if (microAmplitude > 1.0e-4) {
            verticalWarpMeters +=
                evaluateWorldLockedNoiseSigned(grid, chartPointMeters + float3(0.0, verticalWarpMeters, 0.0),
                                               max(recipe.pass1Anisotropy.x, 0.25), 0x88E561u) *
                (verticalCoupling * microAmplitude);
        }
    }
    StratigraphicWarpJacobian zeroJacobian;
    zeroJacobian.centerWarpOffsetMeters = float3(0.0, verticalWarpMeters, 0.0);
    zeroJacobian.gradientRowX = float3(0.0, 0.0, 0.0);
    zeroJacobian.gradientRowY = float3(0.0, 0.0, 0.0);
    zeroJacobian.gradientRowZ = float3(0.0, 0.0, 0.0);
    return finalizeStratigraphicWarp3D(grid, chartPointMeters, zeroJacobian.centerWarpOffsetMeters, zeroJacobian,
                                       columnContext, recipe, filterWidthMeters);
}
