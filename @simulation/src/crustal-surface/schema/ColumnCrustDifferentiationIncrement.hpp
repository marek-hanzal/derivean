#pragma once

#include <cstdint>

namespace derivean::simulation::crustalSurface {

// Strictly conservative per-column petrologic crust differentiation volume increment
// (at product reference density) emitted by 3D mantle/crust reactions for conservative
// remapping onto L_surface child cells without coarse-area distortion or species overwrite.
struct ColumnCrustDifferentiationIncrement {
    std::uint32_t mantleColumnIndex = 0U;
    std::uint32_t targetLayerIndex = 0U;
    std::uint8_t productSpeciesKey = 0U;
    double productVolumeCubicMeters = 0.0;
    double productReferenceDensityKilogramsPerCubicMeter = 0.0;
    // True strictly when melt was extracted by partial melting of mantle peridotite (producing complementary depleted
    // harzburgite mantle keel residue); false for intracrustal anatexis so remelting basalt never conjures mantle keel.
    bool fromMantlePeridotiteMelting = false;

    bool operator==(const ColumnCrustDifferentiationIncrement&) const = default;
};

} // namespace derivean::simulation::crustalSurface
