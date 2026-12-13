#pragma once

namespace derivean::simulation::planet {

// Upper triangle of the positive semidefinite resistance in Pa s m³.
// The components are east normal, north normal and tensor shear in that order.
struct PlateResistance {
    double eastEast{};
    double eastNorth{};
    double eastShear{};
    double northNorth{};
    double northShear{};
    double shearShear{};
};

} // namespace derivean::simulation::planet
