#pragma once

namespace derivean::simulation::planet {

struct FieldDistributionSummary {
    double minimumValue = 0.0;
    double percentile10Value = 0.0;
    double percentile50Value = 0.0;
    double meanValue = 0.0;
    double percentile90Value = 0.0;
    double maximumValue = 0.0;
};

} // namespace derivean::simulation::planet
