#pragma once

namespace derivean::simulation::planet {

// The buoyancy density enters the force balance only. Stocks retain their own mass.
struct MantleResponse {
    double densityKilogramsPerCubicMeter{};
    double buoyancyMetersPerSecondSquared{};
    double dynamicViscosityPascalSeconds{};
    double expansivityPerKelvin{};
    bool operator==(const MantleResponse&) const = default;
};

} // namespace derivean::simulation::planet
