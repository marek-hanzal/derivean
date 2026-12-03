#pragma once

#include <cstdint>

namespace derivean::weather {

// Three tropospheric cloud bands: low boundary layer, mid-level altoclouds, high ice cirrus.
inline constexpr int AirBands = 3;
enum Band { Low, Middle, High };

// The ten cloud genera of the WMO International Cloud Atlas.
enum class Genus : uint8_t {
    Cumulus, Cumulonimbus, Stratus, Stratocumulus, Nimbostratus,
    Altocumulus, Altostratus, Cirrus, Cirrocumulus, Cirrostratus
};
inline constexpr int Genera = 10;

// Entries per cell of CloudField::hazeColour.
inline constexpr int HazeColours = 5;

} // namespace derivean::weather
