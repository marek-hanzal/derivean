#pragma once

namespace derivean::simulation::planet {

// Contiguous failing thickness from the surface and its horizontal resistance per unit width.
struct CompressiveYield {
    double depthMeters{};
    double resistanceNewtonsPerMeter{};
};

} // namespace derivean::simulation::planet
