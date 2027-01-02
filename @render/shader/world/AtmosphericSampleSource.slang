// Pure value-returning 4-band spectral inscatter evaluator (zero out/inout thread pointers -> zero Metal stack
// allocas) invoked sequentially for short (420.9..524.6 nm) and long (558.2..663.4 nm) CIE 1931 [380, 740] nm halves.
// References: Bruneton & Neyret (2008); Hillaire (2020); Burkholder & Talukdar (1994); Chandrasekhar (1960);
// Eddington (1916); Meador & Weaver (1980); van de Hulst (1980); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"

float4 evaluateFourBandSampleSource(
    float4 rayleighCrossSection, float4 chappuisOzoneCrossSection, float rayleighOpticalDepth550,
    float4 physicalMieBands, float4 physicalAbsorptionBands, float4 physicalMieAndAbsorptionBands,
    float4 tintWarmthBands, float4 groundFogAlbedoBands, float4 lowerThermalBands, float4 rayleighExtinction,
    float4 mieExtinction, float4 totalExtinction, float groundFogVerticalOpticalDepth, float mieAsymmetry,
    float multiScatterWeight, float rayleighDensity, float mieDensity, float fogDensity, float fogExtinctionSample,
    bool hasLocalGroundFog, bool hasSolarContribution, AtmosphericSunColumns solarColumns, float solarLuminosityScale,
    float sampleSolarZenith, float rayleighPhase, float miePhase, float fogForwardPhase, float multiScatterScale,
    float thinFogFillScale, bool hasThermalUnderglow, float thermalScale, float twilightOzoneSlantColumn = 0.0
) {
    const float4 inverseTotal = float4(1.0, 1.0, 1.0, 1.0) /
        max(totalExtinction, float4(1.0e-12, 1.0e-12, 1.0e-12, 1.0e-12));
    const float4 airSingleScatter = (rayleighExtinction + mieExtinction) * inverseTotal;
    const float4 fogShare = hasLocalGroundFog ? (fogExtinctionSample * inverseTotal) : float4(0.0, 0.0, 0.0, 0.0);

    float4 source = float4(0.0, 0.0, 0.0, 0.0);
    if (hasSolarContribution) {
        const float4 sunlight = solarColumns.visibleSolarFraction > 0.0
            ? (solarColumns.visibleSolarFraction * evaluateFourBandBeerLambertTransmittance(
                  solarColumns.rayleighColumn, solarColumns.mieColumn, solarColumns.fogOpticalDepth,
                  solarColumns.stratosphericOzoneColumn, rayleighOpticalDepth550, rayleighCrossSection,
                  physicalMieAndAbsorptionBands, chappuisOzoneCrossSection
              ))
            : float4(0.0, 0.0, 0.0, 0.0);
        const float4 singleScatter =
            ((rayleighExtinction * rayleighPhase + mieExtinction * miePhase) * inverseTotal) *
            (sunlight * referenceSolarIrradianceScale);
        float4 multiScatter = float4(0.0, 0.0, 0.0, 0.0);
        if (multiScatterScale > 1.0e-7) {
            const float isotropicWeight = 1.0 - mieAsymmetry;
            const float fogTransportAbove = groundFogVerticalOpticalDepth * (isotropicWeight * fogDensity);
            const float4 transportAbove =
                rayleighCrossSection * (rayleighOpticalDepth550 * rayleighDensity) +
                physicalMieBands * (isotropicWeight * mieDensity) +
                float4(fogTransportAbove, fogTransportAbove, fogTransportAbove, fogTransportAbove);
            const float4 topDownPenetration =
                evaluateFourBandTopDownPenetration(transportAbove, multiScatterWeight, max(sampleSolarZenith, 0.0));
            const float4 twilightOzoneTransmittance = twilightOzoneSlantColumn > 1.0e-5
                ? exp(-chappuisOzoneCrossSection * twilightOzoneSlantColumn)
                : float4(1.0, 1.0, 1.0, 1.0);
            multiScatter = tintWarmthBands * twilightOzoneTransmittance * topDownPenetration * multiScatterScale;
        }
        float4 solarTerm = singleScatter + airSingleScatter * multiScatter;
        if (hasLocalGroundFog) {
            const float4 fogSolar = groundFogAlbedoBands * (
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
        const float4 transportBelow =
            rayleighCrossSection * (rayleighOpticalDepth550 * belowRayleighFraction) +
            physicalMieBands * (isotropicWeight * belowMieFraction) +
            float4(fogTransportBelow, fogTransportBelow, fogTransportBelow, fogTransportBelow);
        const float4 thermalBase = lowerThermalBands * (
            thermalScale * exp(-1.66 * physicalAbsorptionBands * belowMieFraction) /
            (float4(1.0, 1.0, 1.0, 1.0) + 0.75 * transportBelow)
        );
        source += airSingleScatter * thermalBase;
        if (hasLocalGroundFog) {
            source += fogShare * (thermalBase * groundFogAlbedoBands);
        }
    }

    return source;
}
