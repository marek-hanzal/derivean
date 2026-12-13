#pragma once

namespace derivean::simulation::planet {

struct MagmaCoolingInput {
    double widthMeters{};
    double diffusivitySquareMetersPerSecond{};
    double durationSeconds{};
    double initialJoulesPerKilogram{};
    double hostJoulesPerKilogram{};
    double initialPressurePascals{};
};

} // namespace derivean::simulation::planet
