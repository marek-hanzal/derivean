#pragma once

namespace derivean::simulation::planet {
struct PointMotion {
    double pressurePascals{};
    double pressureAnomalyPascals{};
    double speedMetersPerSecond{};
    double densityKilogramsPerCubicMeter{};
};
} // namespace derivean::simulation::planet
