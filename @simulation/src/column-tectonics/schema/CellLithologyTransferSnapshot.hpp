#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

inline constexpr std::uint8_t lithologyCoarseFineBit = 1U << 0U;
inline constexpr std::uint8_t lithologySoilBit = 1U << 1U;
inline constexpr std::uint8_t lithologyVegetationBit = 1U << 2U;
inline constexpr std::uint8_t lithologyCarbonateBit = 1U << 3U;
inline constexpr std::uint8_t lithologyBiogenicCarbonateBit = 1U << 4U;
inline constexpr std::uint8_t lithologyEvaporiteBit = 1U << 5U;
inline constexpr std::uint8_t lithologyEdificeBit = 1U << 6U;
inline constexpr std::uint8_t lithologyGlacialBit = 1U << 7U;

// Cold per-column trace lithology transfer ratios split out of CellTransferSnapshot so hot neighbor gathers stay
// compact when trace sediments, soils, flora, reefs, evaporites, or glacial fields are absent.
struct CellLithologyTransferSnapshot {
    double coarsePerSilicateMass = 0.0;
    double finePerSilicateMass = 0.0;
    double soilPerSilicateMass = 0.0;
    double vegetationCarbonPerSilicateMass = 0.0;
    double carbonatePerSilicateMass = 0.0;
    double biogenicCarbonatePerSilicateMass = 0.0;
    double sedimentLithificationFraction = 0.0;
    double evaporiteVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double maficEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double glacialErosionVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
};

} // namespace derivean::simulation::columnTectonics
