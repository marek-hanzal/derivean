#pragma once

#include <vector>

namespace derivean::simulation::sphere {
struct VoronoiSphereGrid;
}

namespace derivean::simulation::planet {

void resolveInitialMantleTemperatureField(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<double>& seedFieldKelvin,
    double screeningLengthMeters,
    std::vector<double>& equilibriumFieldKelvin
);

} // namespace derivean::simulation::planet
