#pragma once

namespace derivean::engine::initialPlanet {
// Totals for the retained three-dimensional sample. The radial estimates are separate.
struct Balance {
    double ironMassKilograms;
    double silicateMassKilograms;
    double internalEnergyJoules;
    double gravitationalEnergyJoules;

    bool operator==(const Balance&) const = default;
};
} // namespace derivean::engine::initialPlanet
