#pragma once

namespace derivean::simulation::planet {

// Derived response of one silicate sample at its current pressure and temperature.
struct SilicateStrength {
    double dynamicViscosityPascalSeconds{};
    double shearModulusPascals{};
    double tensileStrengthPascals{};
    double shearStrengthPascals{};
    double retainedShearModulusPascals{};
    double retainedShearStrengthPascals{};

    bool operator==(const SilicateStrength&) const = default;
};

} // namespace derivean::simulation::planet
