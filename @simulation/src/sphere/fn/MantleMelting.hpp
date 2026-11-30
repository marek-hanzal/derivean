#pragma once

namespace derivean::sim {

struct DecompressionMelting {
    double sourceDepthM{};    // available source thickness below the lid
    double meltColumnM{};     // integral of melt fraction through that thickness
    double meltPotentialK{};  // effective extraction temperature at surface pressure
    double waterEquivalentColumnM{}; // integral of the extracted fraction of source water
    double carbonEquivalentColumnM{}; // integral of the extracted fraction of source carbon
    double sourceFluxDepthM{}; // effective incoming width for radial speed per unit divergence
};

// The buoyant share has zero relative divergence at the lid. It increases
// linearly with depth through the asthenospheric shear layer.
DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare = 0.0);

} // namespace derivean::sim
