#pragma once

#include "planet/type/Planet.hpp"

#include <cstddef>

namespace derivean::magmatism {

struct CrustMeltTransfer {
    tectonics::MagmaticStock felsic;
    double conductedHeat{};
    double releasedWater{};
};

struct BasaltContact {
    double topM{};
    double depthM{};
    double gapM{};
    double overburdenKgM2{};
    double surfacePressurePa{};
};

// Decompose the part of the hydrated basal layer heated into the felsic-melt
// field. The caller transfers the product's heat out of the cooling intrusion.
CrustMeltTransfer meltHydratedCrust(planet::Planet& planet, std::size_t cell, const tectonics::MagmaticStock& cooling,
                                    BasaltContact contact, double diffusionM, double surfaceK, double mantleK);

} // namespace derivean::magmatism
