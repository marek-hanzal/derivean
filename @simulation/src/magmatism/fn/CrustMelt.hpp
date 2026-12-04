#pragma once

#include "tectonics/type/MagmaticCrust.hpp"

#include <cstddef>
#include <span>

namespace derivean::rheology { struct LidState; }
namespace derivean::tectonics { struct CrustState; }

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
CrustMeltTransfer meltHydratedCrust(tectonics::CrustState& crust, std::span<const double> cellArea,
                                    const rheology::LidState& lid, double lithosphereM, std::size_t cell,
                                    const tectonics::MagmaticStock& cooling, BasaltContact contact,
                                    double diffusionM, double surfaceK, double mantleK);

} // namespace derivean::magmatism
