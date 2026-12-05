#pragma once

namespace derivean::tectonics {

struct MagmaticStock {
    double volume{};    // m³ of the stock's source rock equivalent still cooling
    double enthalpy{};  // J of sensible and latent heat not yet released
    double water{};     // m³ liquid equivalent carried by the melt
    double carbonMol{}; // mol dissolved CO₂ retained in the melt (Dixon et al. 1995; Dasgupta & Hirschmann 2010)
    bool operator==(const MagmaticStock&) const = default;
};

struct MagmaticCrust {
    MagmaticStock intrusion;
    MagmaticStock lava;
    MagmaticStock felsic;
    bool operator==(const MagmaticCrust&) const = default;
};

} // namespace derivean::tectonics
