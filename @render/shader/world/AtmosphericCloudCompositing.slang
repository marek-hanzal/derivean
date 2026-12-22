// Distance-ordered three-layer in-place cloud compositing helpers for atmospheric shell integration.
#pragma once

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

void advanceAtmosphericStepAcrossCloudLayer(
    AtmosphericOrderedCloudLayer layer, float rightMeters, float3 totalExtinctionPerMeter,
    float3 combinedSourceRadiance, inout float cursorMeters, inout float3 accumulatedRadiance,
    inout float3 segmentTotalTransmittance
) {
    const float splitMeters = clamp(layer.splitRayMeters, cursorMeters, rightMeters);
    const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
    const float3 segmentPartTransmittance = exp(-totalExtinctionPerMeter * segmentStepMeters);
    accumulatedRadiance +=
        segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentPartTransmittance) * combinedSourceRadiance;
    segmentTotalTransmittance *= segmentPartTransmittance;

    accumulatedRadiance += segmentTotalTransmittance * layer.radiance;
    segmentTotalTransmittance *= layer.transmittance;
    cursorMeters = splitMeters;
}
