#pragma once

#include "sphere/type/SpherePlanet.hpp"

#include <cstddef>

namespace derivean::sim {

struct CrustMeltTransfer {
    MagmaticStock felsic;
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
CrustMeltTransfer meltHydratedCrust(SpherePlanet& planet, size_t cell, const MagmaticStock& cooling,
                                    BasaltContact contact, double diffusionM, double surfaceK, double mantleK);

} // namespace derivean::sim
