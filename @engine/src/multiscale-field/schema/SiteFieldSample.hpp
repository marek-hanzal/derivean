#pragma once

namespace derivean::engine::multiscaleField {

// Site-scale (~0.2-2 km) local geometric exposure, rim, footslope apron, terrace bench, and shoreline promontory
// sample.
struct SiteFieldSample {
    double outcropExposureWeight = 0.0;
    double escarpmentRimWeight = 0.0;
    double footslopeApronWeight = 0.0;
    double channelBenchWeight = 0.0;
    double coastalPromontoryWeight = 0.0;

    bool operator==(const SiteFieldSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
