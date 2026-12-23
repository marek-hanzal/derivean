// Distance-ordered three-layer in-place cloud compositing helpers for register-minimal 3+3 spectral raymarching.
#pragma once

#include "world/AtmosphericSpectralRayleigh.slang"

struct AtmosphericOrderedCloudLayer {
    bool active;
    float splitRayMeters;
    float3 radiance;
    float transmittance;
};

AtmosphericOrderedCloudLayer buildAtmosphericOrderedCloudLayer(
    float3 radiance, float transmittance, float splitRayMeters, float minimumRayMeters
) {
    AtmosphericOrderedCloudLayer layer;
    layer.active = splitRayMeters >= minimumRayMeters &&
        (transmittance < 0.999999 || max(radiance.x, max(radiance.y, radiance.z)) > 0.0);
    layer.splitRayMeters = splitRayMeters;
    layer.radiance = radiance;
    layer.transmittance = transmittance;
    return layer;
}

AtmosphericOrderedCloudLayer buildFallbackAtmosphericOrderedCloudLayer(
    float3 radiance, float transmittance, float hitDistanceMeters
) {
    AtmosphericOrderedCloudLayer layer;
    layer.active = hitDistanceMeters >= 0.0;
    layer.splitRayMeters = hitDistanceMeters;
    layer.radiance = radiance;
    layer.transmittance = transmittance;
    return layer;
}

void swapOrderedCloudLayersIfOutOfOrder(
    inout AtmosphericOrderedCloudLayer firstLayer, inout AtmosphericOrderedCloudLayer secondLayer
) {
    const bool shouldSwap =
        (!firstLayer.active && secondLayer.active) ||
        (firstLayer.active && secondLayer.active && secondLayer.splitRayMeters < firstLayer.splitRayMeters);
    if (shouldSwap) {
        const AtmosphericOrderedCloudLayer temporaryLayer = firstLayer;
        firstLayer = secondLayer;
        secondLayer = temporaryLayer;
    }
}

void sortThreeOrderedCloudLayers(
    inout AtmosphericOrderedCloudLayer layer0, inout AtmosphericOrderedCloudLayer layer1,
    inout AtmosphericOrderedCloudLayer layer2
) {
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
    swapOrderedCloudLayersIfOutOfOrder(layer1, layer2);
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
}

float3 compositeThreeOrderedCloudLayersOnly(
    AtmosphericOrderedCloudLayer layer0, AtmosphericOrderedCloudLayer layer1, AtmosphericOrderedCloudLayer layer2,
    out float3 combinedTransmittanceOut
) {
    sortThreeOrderedCloudLayers(layer0, layer1, layer2);
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float accumulatedTransmittance = 1.0;
    if (layer0.active) {
        accumulatedRadiance += accumulatedTransmittance * layer0.radiance;
        accumulatedTransmittance *= layer0.transmittance;
    }
    if (layer1.active) {
        accumulatedRadiance += accumulatedTransmittance * layer1.radiance;
        accumulatedTransmittance *= layer1.transmittance;
    }
    if (layer2.active) {
        accumulatedRadiance += accumulatedTransmittance * layer2.radiance;
        accumulatedTransmittance *= layer2.transmittance;
    }
    combinedTransmittanceOut = float3(accumulatedTransmittance, accumulatedTransmittance, accumulatedTransmittance);
    return accumulatedRadiance;
}

void accumulateThreeBandStep(
    float3 extinctionPerMeter, float3 sourceRadiance, float stepMeters,
    inout float3 accumulatedRadiance, inout float3 transmittance
) {
    const float3 stepTransmittance = exp(-extinctionPerMeter * stepMeters);
    accumulatedRadiance += transmittance * (float3(1.0) - stepTransmittance) * sourceRadiance;
    transmittance *= stepTransmittance;
}

void advanceSpectralAtmosphericStepAcrossCloudLayer(
    AtmosphericOrderedCloudLayer layer, float rightMeters, float3 shortExtinction, float3 longExtinction,
    float3 shortSource, float3 longSource, inout float cursorMeters, inout float3 accumulatedShort,
    inout float3 accumulatedLong, inout float3 accumulatedCloudRgb, inout float3 transmittanceShort,
    inout float3 transmittanceLong
) {
    const float splitMeters = clamp(layer.splitRayMeters, cursorMeters, rightMeters);
    const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
    accumulateThreeBandStep(shortExtinction, shortSource, segmentStepMeters, accumulatedShort, transmittanceShort);
    accumulateThreeBandStep(longExtinction, longSource, segmentStepMeters, accumulatedLong, transmittanceLong);

    accumulatedCloudRgb += projectSpectralBandSixTransmittanceToRgb(transmittanceShort, transmittanceLong) * layer.radiance;
    transmittanceShort *= layer.transmittance;
    transmittanceLong *= layer.transmittance;
    cursorMeters = splitMeters;
}
