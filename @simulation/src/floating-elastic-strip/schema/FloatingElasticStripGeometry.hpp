#pragma once

namespace derivean::simulation::floatingElasticStrip {

struct FloatingElasticStripGeometry {
    double cellLengthMeters = 0.0;
    double widthMeters = 0.0;
    double youngModulusPascals = 0.0;
    double poissonRatio = 0.0;
    double hydrostaticStiffnessPascalsPerMeter = 0.0;
};

} // namespace derivean::simulation::floatingElasticStrip
