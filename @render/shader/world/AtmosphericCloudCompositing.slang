// Distance-ordered two-layer half-chord cloud compositing helpers for register-minimal 3+3 spectral raymarching.
// Because concentric dual-span crossings split strictly at closest approach (s <= 0 vs s > 0), each half-chord
// contains at most one cumulus crossing and one cirrus crossing simultaneously.
#pragma once

#include "world/AtmosphericSpectralRayleigh.slang"

struct AtmosphericOrderedCloudLayer {
    bool active;
    float splitRayMeters;
    float3 radiance;
    float transmittance;
};

struct AtmosphericDualCrossingCloudInputs {
    AtmosphericOrderedCloudLayer nearCumulus;
    AtmosphericOrderedCloudLayer farCumulus;
    AtmosphericOrderedCloudLayer nearCirrus;
    AtmosphericOrderedCloudLayer farCirrus;
};

AtmosphericOrderedCloudLayer makeInactiveOrderedCloudLayer() {
    AtmosphericOrderedCloudLayer layer;
    layer.active = false;
    layer.splitRayMeters = -1.0e30;
    layer.radiance = float3(0.0, 0.0, 0.0);
    layer.transmittance = 1.0;
    return layer;
}

AtmosphericDualCrossingCloudInputs makeEmptyDualCrossingCloudInputs() {
    AtmosphericDualCrossingCloudInputs inputs;
    inputs.nearCumulus = makeInactiveOrderedCloudLayer();
    inputs.farCumulus = makeInactiveOrderedCloudLayer();
    inputs.nearCirrus = makeInactiveOrderedCloudLayer();
    inputs.farCirrus = makeInactiveOrderedCloudLayer();
    return inputs;
}

AtmosphericOrderedCloudLayer buildAtmosphericCloudInputLayer(
    bool hitCloudDeck, float3 radiance, float transmittance, float hitDistanceMeters
) {
    AtmosphericOrderedCloudLayer layer;
    layer.active = hitCloudDeck && hitDistanceMeters >= 0.0 &&
        (transmittance < 0.999999 || max(radiance.x, max(radiance.y, radiance.z)) > 0.0);
    layer.splitRayMeters = layer.active ? hitDistanceMeters : -1.0;
    layer.radiance = layer.active ? radiance : float3(0.0, 0.0, 0.0);
    layer.transmittance = layer.active ? transmittance : 1.0;
    return layer;
}

AtmosphericOrderedCloudLayer selectHalfChordCloudCrossing(
    AtmosphericOrderedCloudLayer nearCrossing, AtmosphericOrderedCloudLayer farCrossing,
    float observerProjectionMeters, float startMeters, float endMeters, bool splitAtClosestApproach, int halfIndex
) {
    const bool nearValid = nearCrossing.active && nearCrossing.splitRayMeters >= 0.0;
    const bool farValid = farCrossing.active && farCrossing.splitRayMeters >= 0.0;
    if (nearValid && farValid) {
        if (splitAtClosestApproach) {
            AtmosphericOrderedCloudLayer selected = (halfIndex == 0) ? nearCrossing : farCrossing;
            selected.splitRayMeters = (halfIndex == 0)
                ? clamp(observerProjectionMeters + nearCrossing.splitRayMeters, startMeters, min(endMeters, 0.0))
                : clamp(observerProjectionMeters + farCrossing.splitRayMeters, max(startMeters, 0.0), endMeters);
            return selected;
        }
        AtmosphericOrderedCloudLayer combined = nearCrossing;
        combined.radiance = nearCrossing.radiance + nearCrossing.transmittance * farCrossing.radiance;
        combined.transmittance = nearCrossing.transmittance * farCrossing.transmittance;
        combined.splitRayMeters = clamp(observerProjectionMeters + nearCrossing.splitRayMeters, startMeters, endMeters);
        return combined;
    }
    if (nearValid) {
        const float nearRayMeters =
            clamp(observerProjectionMeters + nearCrossing.splitRayMeters, startMeters, endMeters);
        const bool nearInHalf =
            !splitAtClosestApproach || (halfIndex == 0 ? (nearRayMeters <= 0.0) : (nearRayMeters > 0.0));
        if (nearInHalf) {
            AtmosphericOrderedCloudLayer selected = nearCrossing;
            selected.splitRayMeters = nearRayMeters;
            return selected;
        }
    }
    if (farValid) {
        const float farRayMeters =
            clamp(observerProjectionMeters + farCrossing.splitRayMeters, startMeters, endMeters);
        const bool farInHalf =
            !splitAtClosestApproach || (halfIndex == 0 ? (farRayMeters <= 0.0) : (farRayMeters > 0.0));
        if (farInHalf) {
            AtmosphericOrderedCloudLayer selected = farCrossing;
            selected.splitRayMeters = farRayMeters;
            return selected;
        }
    }
    return makeInactiveOrderedCloudLayer();
}

AtmosphericOrderedCloudLayer buildAtmosphericSegmentCloudLayer(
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

float3 compositeTwoOrderedCloudLayersOnly(
    AtmosphericOrderedCloudLayer layer0, AtmosphericOrderedCloudLayer layer1, out float3 combinedTransmittanceOut
) {
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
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
    combinedTransmittanceOut = float3(accumulatedTransmittance, accumulatedTransmittance, accumulatedTransmittance);
    return accumulatedRadiance;
}

float3 compositeDualCrossingCloudInputsOnly(
    AtmosphericDualCrossingCloudInputs inputs, out float3 combinedTransmittanceOut
) {
    AtmosphericOrderedCloudLayer layer0 = inputs.nearCumulus;
    AtmosphericOrderedCloudLayer layer1 = inputs.farCumulus;
    AtmosphericOrderedCloudLayer layer2 = inputs.nearCirrus;
    AtmosphericOrderedCloudLayer layer3 = inputs.farCirrus;
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
    swapOrderedCloudLayersIfOutOfOrder(layer2, layer3);
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer2);
    swapOrderedCloudLayersIfOutOfOrder(layer1, layer3);
    swapOrderedCloudLayersIfOutOfOrder(layer1, layer2);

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
    if (layer3.active) {
        accumulatedRadiance += accumulatedTransmittance * layer3.radiance;
        accumulatedTransmittance *= layer3.transmittance;
    }
    combinedTransmittanceOut = float3(accumulatedTransmittance, accumulatedTransmittance, accumulatedTransmittance);
    return accumulatedRadiance;
}

void accumulateFourBandStep(
    float4 extinctionPerMeter, float4 sourceRadiance, float stepMeters,
    inout float4 accumulatedRadiance, inout float4 transmittance
) {
    const float4 stepTransmittance = exp(-extinctionPerMeter * stepMeters);
    accumulatedRadiance += transmittance * (float4(1.0, 1.0, 1.0, 1.0) - stepTransmittance) * sourceRadiance;
    transmittance *= stepTransmittance;
}

void advanceSpectralAtmosphericStepAcrossCloudLayer(
    AtmosphericOrderedCloudLayer layer, float rightMeters, float4 shortExtinction, float4 longExtinction,
    float4 shortSource, float4 longSource, inout float cursorMeters, inout float4 accumulatedShort,
    inout float4 accumulatedLong, inout float3 accumulatedCloudRgb, inout float4 transmittanceShort,
    inout float4 transmittanceLong
) {
    const float splitMeters = clamp(layer.splitRayMeters, cursorMeters, rightMeters);
    const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
    accumulateFourBandStep(shortExtinction, shortSource, segmentStepMeters, accumulatedShort, transmittanceShort);
    accumulateFourBandStep(longExtinction, longSource, segmentStepMeters, accumulatedLong, transmittanceLong);

    accumulatedCloudRgb += projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong) * layer.radiance;
    transmittanceShort *= layer.transmittance;
    transmittanceLong *= layer.transmittance;
    cursorMeters = splitMeters;
}
