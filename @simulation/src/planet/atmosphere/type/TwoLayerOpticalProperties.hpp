#pragma once

namespace derivean::simulation::planet {

// Two-stream broadband optical depths, transmittances, and emissivities/absorptivities
// for the lower and upper planetary atmosphere layers (Pierrehumbert 2010 Ch. 3-4).
struct TwoLayerOpticalProperties {
    double lowerLayerLongwaveOpticalDepth = 0.0;
    double upperLayerLongwaveOpticalDepth = 0.0;
    double lowerLayerLongwaveTransmittance = 1.0;
    double upperLayerLongwaveTransmittance = 1.0;
    double lowerLayerLongwaveEmissivity = 0.0;
    double upperLayerLongwaveEmissivity = 0.0;

    double lowerLayerShortwaveOpticalDepth = 0.0;
    double upperLayerShortwaveOpticalDepth = 0.0;
    double lowerLayerShortwaveTransmittance = 1.0;
    double upperLayerShortwaveTransmittance = 1.0;
    double lowerLayerShortwaveAbsorptivity = 0.0;
    double upperLayerShortwaveAbsorptivity = 0.0;
};

} // namespace derivean::simulation::planet
