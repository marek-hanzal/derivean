#pragma once

namespace derivean::simulation::planet {

// Potential losses for separated thermal fronts before limiting to the local supply.
struct LavaCooling {
    double emittedJoulesPerSquareMeter{};
    double conductedJoulesPerSquareMeter{};
    double roofMeters{};
    double floorMeters{};
    double skinTemperatureKelvin{};
    double contactTemperatureKelvin{};
    bool operator==(const LavaCooling&) const = default;
};

} // namespace derivean::simulation::planet
