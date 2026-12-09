#pragma once

#include "cooling-channel/schema/CoolingChannelMaterial.hpp"

namespace derivean::simulation::conductiveLayerColumn {

struct ConductiveColumnProperties {
    coolingChannel::CoolingChannelMaterial material;
    double conductivityWattsPerMeterKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double areaSquareMeters = 0.0;
};

} // namespace derivean::simulation::conductiveLayerColumn
