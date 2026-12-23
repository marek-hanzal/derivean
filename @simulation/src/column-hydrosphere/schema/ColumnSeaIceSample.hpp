#pragma once

namespace derivean::simulation::columnHydrosphere {

// Per-column equilibrium sea-ice mass and areal cover evaluated at a local surface temperature.
struct ColumnSeaIceSample {
    double iceMassKilograms = 0.0;
    double iceFraction = 0.0;
};

} // namespace derivean::simulation::columnHydrosphere
