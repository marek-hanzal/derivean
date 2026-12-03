#pragma once

#include "tectonics/type/TectonicsState.hpp"

namespace derivean::magmatism {

struct ArcMelt {
    double volume{};
    double potentialK{};
};

ArcMelt arcMelt(tectonics::ArcSupply arc, double potentialKelvin, double surfaceKelvin, double lidM,
                double crustM, double crustLoadKgM2, double surfaceOverburdenPa,
                double basaltFraction, double& wedgeVolumeOut);

} // namespace derivean::magmatism
