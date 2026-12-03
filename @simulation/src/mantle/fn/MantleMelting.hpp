#pragma once

#include "petrology/constant/Crust.hpp"

namespace derivean::mantle {

struct DecompressionMelting {
    double sourceDepthM{};             // available source thickness below the lid
    double meltColumnM{};              // integral of melt fraction through that thickness
    double meltPotentialK{};           // effective extraction temperature at surface pressure
    double waterEquivalentColumnM{};   // integral of the extracted fraction of source water
    double carbonEquivalentColumnM{};  // integral of the extracted fraction of source carbon
    double sourceFluxDepthM{};         // effective incoming width for radial speed per unit divergence
};

// Precomputed mantle water-slice interpolation coordinates (hoisted outside per-cell loops).
struct MantleWaterSliceLookup {
    double waterMassFraction{};
    int lowSlice{};
    int highSlice{};
    double waterFrac{};
    bool useDry{true};
    bool tabulated{true};
};

MantleWaterSliceLookup prepareMantleWaterLookup(double waterMassFraction);

// The buoyant share has zero relative divergence at the lid. It increases
// linearly with depth through the asthenospheric shear layer.
DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare,
                                          const MantleWaterSliceLookup& water,
                                          double basaltFraction = petrology::PrimordialBasaltFraction);
DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare = 0.0,
                                          double waterMassFraction = 0.0,
                                          double basaltFraction = petrology::PrimordialBasaltFraction);

// Fast self-consistent axial roof solver: solves z = max(baseRoofM, overburdenM + meltColumnM(Tp, z, 0, water))
// reusing precomputed column pointers across all fixed-point iterations.
double solveSelfConsistentMeltRoofM(double potentialK, double baseRoofM, double lidM,
                                    double overburdenM, const MantleWaterSliceLookup& water,
                                    double basaltFraction = petrology::PrimordialBasaltFraction);

} // namespace derivean::mantle
