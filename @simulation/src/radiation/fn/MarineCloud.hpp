#pragma once

#include "radiation/fn/CloudColumn.hpp"

namespace derivean::radiation {

struct MarineCloud {
    CloudColumn column;
    double cover{}; // fraction of open sea in this band, before overlap with deep clouds
};

MarineCloud marineCloud(DryGasColumn dry, double availableWaterKgM2, double seaKelvin,
                        double sourceSstKelvin, double skinKelvin, double marineBoundaryRh = 0.0);

} // namespace derivean::radiation
