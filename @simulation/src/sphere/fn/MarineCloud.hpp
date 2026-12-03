#pragma once

#include "sphere/fn/CloudColumn.hpp"

namespace derivean::sim {

struct MarineCloud {
    CloudColumn column;
    double cover{}; // fraction of open sea in this band, before overlap with deep clouds
};

MarineCloud marineCloud(DryGasColumn dry, double availableWaterKgM2, double seaKelvin,
                        double sourceSstKelvin, double skinKelvin, double wetSurfaceShare = 0.0);

} // namespace derivean::sim
