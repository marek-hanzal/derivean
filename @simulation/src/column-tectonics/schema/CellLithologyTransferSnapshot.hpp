#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

inline constexpr std::uint8_t lithologySoilBit = 1U << 0U;
inline constexpr std::uint8_t lithologyVegetationBit = 1U << 1U;
inline constexpr std::uint8_t lithologyBiogenicCarbonateBit = 1U << 2U;
inline constexpr std::uint8_t lithologyEdificeBit = 1U << 3U;
inline constexpr std::uint8_t lithologyGlacialBit = 1U << 4U;
inline constexpr std::uint8_t allActiveOverlayLithologyBits = lithologySoilBit | lithologyVegetationBit |
                                                              lithologyBiogenicCarbonateBit | lithologyEdificeBit |
                                                              lithologyGlacialBit;

// Cold per-column non-stratigraphic overlay transfer ratios split out of CellTransferSnapshot so hot neighbor gathers
// stay compact when soils, flora, biogenic reefs, volcanic edifices, or glacial erosion depths are absent.
struct CellLithologyTransferSnapshot {
    double soilPerSilicateMass = 0.0;
    double vegetationCarbonPerSilicateMass = 0.0;
    double biogenicCarbonatePerSilicateMass = 0.0;
    double maficEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double glacialErosionVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
};

} // namespace derivean::simulation::columnTectonics
