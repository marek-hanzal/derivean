#pragma once

#include "radiation/fn/ShortwaveAtmosphere.hpp"

#include <array>
#include <cstddef>

namespace derivean::radiation {

// Insolation-weighted ground albedo classes:
//   [0] open ocean   0.10      (Gilbert-Janizek et al. 2026, §3.7)
//   [1] sea ice      0.60      (Gilbert-Janizek et al. 2026, §3.7)
//   [2] land snow    0.72      (Perovich et al. 2002; Budyko 1969; Sellers 1969)
//   [3] basalt       0.159319  (Baldridge et al. 2009 Ward34 × Coddington et al. 2023 TSIS-1)
//   [4] felsic       0.225208  (Baldridge et al. 2009 H1 tonalite × Coddington et al. 2023 TSIS-1)
//   [5] magma        0.10      (Nicholls et al. 2024, §2.3.2; Essack et al. 2020)
using ShortwaveCover = std::array<double, 6>;
inline constexpr ShortwaveCover ShortwaveGroundAlbedo{0.10, 0.60, 0.72, 0.159319, 0.225208, 0.10};
inline constexpr std::size_t ShortwaveOceanIndex = 0;
inline constexpr std::size_t ShortwaveSeaIceIndex = 1;
inline constexpr std::size_t ShortwaveSnowIndex = 2;
inline constexpr std::size_t ShortwaveBasaltIndex = 3;
inline constexpr std::size_t ShortwaveFelsicIndex = 4;
inline constexpr std::size_t ShortwaveMagmaIndex = 5;

inline constexpr std::size_t CloudSolarBands = 37;

struct CloudScatteringLayer {
    double reflection{};
    double transmission{1.0};
    double absorption{};
};

// Precomputed shortwave scattering layers (37 Dayspring/48 solar bands,
// Pluriel et al. 2019 Table 4, Heng et al. 2014 two-stream) and Stephens (1978)
// broadband IR emissivity for one cloud column. Evaluated once outside the
// surface-temperature root solve so inner iterations are branch-light arithmetic.
struct PreparedCloudOptics {
    bool active{};
    ShortwaveOptics aboveShortwave{};
    std::array<CloudScatteringLayer, CloudSolarBands> solarLayers{};
    double irEmissivity{};
    double topKelvin{};
};

struct CloudRadiationInputs {
    ShortwaveGasColumn above{}; // gas above the cloud's emitting level, kg/m²
    ShortwaveGasColumn total{}; // full gas column, kg/m², includes above
    ShortwaveOptics clearShortwave{};
    double clearLongwaveWm2{};
    double cloudKelvin{};
    double skinKelvin{};
    double liquidKgM2{};
    double iceKgM2{};
    double liquidRadiusM{};
    double iceRadiusM{};
};

struct CloudRadiationDelta {
    ShortwaveCover reflected{}; // change in reflected fraction for each ground albedo
    double longwaveWm2{}; // change in emitted thermal flux at the top of atmosphere (<= 0)
};

PreparedCloudOptics prepareCloudOptics(ShortwaveGasColumn aboveGas, double cloudTopKelvin,
                                       double liquidKgM2, double iceKgM2,
                                       double liquidRadiusM, double iceRadiusM);
double cloudReflectedDeltaAt(const PreparedCloudOptics& prepared, const ShortwaveOptics& clearShortwave,
                             std::size_t surfaceIndex);
ShortwaveCover cloudReflectedDelta(const PreparedCloudOptics& prepared, const ShortwaveOptics& clearShortwave);
double cloudAboveVaporPa(const ShortwaveGasColumn& above);
double cloudLongwaveDeltaWm2(const PreparedCloudOptics& prepared, double clearLongwaveWm2,
                             double skinKelvin, double aboveVaporPa = 0.0);

// One covered column, before any area or insolation weighting by the caller.
CloudRadiationDelta cloudRadiation(const CloudRadiationInputs& inputs);

} // namespace derivean::radiation
