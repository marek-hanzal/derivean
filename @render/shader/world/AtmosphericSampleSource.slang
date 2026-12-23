// Pure value-returning 3-band spectral inscatter evaluator (zero out/inout thread pointers -> zero Metal stack
// allocas) invoked sequentially for short (444.5..536.2 nm) and long (578.4..651.8 nm) CIE 1931 halves.
// References: Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960); Eddington (1916);
// Meador & Weaver (1980); van de Hulst (1980); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"

float3 evaluateThreeBandSampleSource(
    float3 rayleighCrossSection, float rayleighOpticalDepth550, float3 physicalMieBands, float3 physicalAbsorptionBands,
    float3 physicalMieAndAbsorptionBands, float3 tintWarmthBands, float3 groundFogAlbedoBands,
    float3 lowerThermalBands, float3 rayleighExtinction, float3 mieExtinction, float3 totalExtinction,
    float groundFogVerticalOpticalDepth, float mieAsymmetry, float multiScatterWeight, float rayleighDensity,
    float mieDensity, float fogDensity, float fogExtinctionSample, bool hasLocalGroundFog, bool hasSolarContribution,
    float4 solarColumnsAndVisibility, float solarLuminosityScale, float sampleSolarZenith, float rayleighPhase,
    float miePhase, float fogForwardPhase, float multiScatterScale, float thinFogFillScale, bool hasThermalUnderglow,
    float thermalScale
) {
    const float3 inverseTotal = float3(1.0, 1.0, 1.0) /
        max(totalExtinction, float3(1.0e-12, 1.0e-12, 1.0e-12));
    const float3 airSingleScatter = (rayleighExtinction + mieExtinction) * inverseTotal;
    const float3 fogShare = hasLocalGroundFog ? (fogExtinctionSample * inverseTotal) : float3(0.0);

    float3 source = float3(0.0, 0.0, 0.0);
    if (hasSolarContribution) {
        const float3 sunlight = solarColumnsAndVisibility.w > 0.0
            ? (solarColumnsAndVisibility.w * evaluateThreeBandBeerLambertTransmittance(
                  solarColumnsAndVisibility.x, solarColumnsAndVisibility.y, solarColumnsAndVisibility.z,
                  rayleighOpticalDepth550, rayleighCrossSection, physicalMieAndAbsorptionBands
              ))
            : float3(0.0, 0.0, 0.0);
        const float3 singleScatter =
            ((rayleighExtinction * rayleighPhase + mieExtinction * miePhase) * inverseTotal) *
            (sunlight * referenceSolarIrradianceScale);
        float3 multiScatter = float3(0.0, 0.0, 0.0);
        if (multiScatterScale > 1.0e-7) {
            const float isotropicWeight = 1.0 - mieAsymmetry;
            const float fogTransportAbove = groundFogVerticalOpticalDepth * (isotropicWeight * fogDensity);
            const float3 transportAbove =
                rayleighCrossSection * (rayleighOpticalDepth550 * rayleighDensity) +
                physicalMieBands * (isotropicWeight * mieDensity) +
                float3(fogTransportAbove, fogTransportAbove, fogTransportAbove);
            const float3 topDownPenetration =
                evaluateThreeBandTopDownPenetration(transportAbove, multiScatterWeight, max(sampleSolarZenith, 0.0));
            multiScatter = tintWarmthBands * topDownPenetration * multiScatterScale;
        }
        float3 solarTerm = singleScatter + airSingleScatter * multiScatter;
        if (hasLocalGroundFog) {
            const float3 fogSolar = groundFogAlbedoBands * (
                sunlight * (fogForwardPhase * referenceSolarIrradianceScale) + multiScatter +
                tintWarmthBands * thinFogFillScale
            );
            solarTerm += fogShare * fogSolar;
        }
        source += solarTerm * solarLuminosityScale;
    }

    if (hasThermalUnderglow) {
        const float belowRayleighFraction = saturate(1.0 - rayleighDensity);
        const float belowMieFraction = saturate(1.0 - mieDensity);
        const float belowFogFraction = saturate(1.0 - fogDensity);
        const float isotropicWeight = 1.0 - mieAsymmetry;
        const float fogTransportBelow = groundFogVerticalOpticalDepth * (isotropicWeight * belowFogFraction);
        const float3 transportBelow =
            rayleighCrossSection * (rayleighOpticalDepth550 * belowRayleighFraction) +
            physicalMieBands * (isotropicWeight * belowMieFraction) +
            float3(fogTransportBelow, fogTransportBelow, fogTransportBelow);
        const float3 thermalBase = lowerThermalBands * (
            thermalScale * exp(-1.66 * physicalAbsorptionBands * belowMieFraction) /
            (float3(1.0, 1.0, 1.0) + 0.75 * transportBelow)
        );
        source += airSingleScatter * thermalBase;
        if (hasLocalGroundFog) {
            source += fogShare * (thermalBase * groundFogAlbedoBands);
        }
    }

    return source;
}
