#pragma once

namespace derivean::simulation::columnTectonics {

// Intact-plate weighted 2D local tangent velocity gradient tensor in each Voronoi cell's (East, North) tangent frame.
struct CellVelocityGradient2D {
    double rateEastEastPerSecond = 0.0;
    double rateEastNorthPerSecond = 0.0;
    double rateNorthEastPerSecond = 0.0;
    double rateNorthNorthPerSecond = 0.0;
};

} // namespace derivean::simulation::columnTectonics
