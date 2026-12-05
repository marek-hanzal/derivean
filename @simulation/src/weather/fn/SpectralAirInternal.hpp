#pragma once

#include "geometry/type/Vec3.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "weather/type/SpectralAir.hpp"
#include "weather/type/WeatherContext.hpp"

#include <cstdint>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::weather {

// Per-step cached storm geometry & latitude cap bounds for fast precipitation sampling in moisture step.
struct PreparedStormPrecip {
    StormKind kind{};
    geometry::Vec3 center{};
    geometry::Vec3 east{};
    geometry::Vec3 north{};
    double cosMaxAng{};
    double minSinL{};
    double maxSinL{};
    double radiusMax{};
    double radiusOuter{};
    double intensity{};
    double spinPhase{};
    double hemi{};
    double rotS{};
    double rotC{};
    int arms{};
    uint64_t seed{};
};

struct AirStepWorkspace {
    spectral::SpectralWorkspace ws;
    std::vector<double> psiRe, psiIm;
    std::vector<double> seaTemp, zonalSeaTemp, zonalStream, zonalVort, zonalDTdLat;
    std::vector<double> nextVort, nextTemp, nextMoist, nextCloud, nextDust;
    std::vector<double> advMoist, vertMotionGrid;
    std::vector<PreparedStormPrecip> preparedStorms;
    std::vector<double> invDLatBand, fallbackCosLon, fallbackSinLon;
    int cachedBasisNLat{-1};
    int cachedBasisNLon{-1};

    // Cached spectral hyperdamping and Rossby-Haurwitz phase rotation per (truncation, modes, dt, rotation).
    int cachedTruncation{-1};
    int cachedModes{-1};
    double cachedDt{-1.0};
    double cachedRotation{-1.0};
    std::vector<double> modeDamp, modeCos, modeSin;
};

inline const double* activeGridPtr(const std::vector<double>& values, size_t total, double thresh) {
    if (values.size() != total) return nullptr;
    for (double v : values) if (v > thresh) return values.data();
    return nullptr;
}

void ensureBasisCaches(const spectral::SpectralBasis& b, AirStepWorkspace& aws);
void prepareStormPrecip(const SpectralAir& air, std::vector<PreparedStormPrecip>& out);
double evalStormPrecipMmH(const PreparedStormPrecip& s, geometry::Vec3 u, double cDot);

void advectSpectralAirRows(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws,
                           geometry::Vec3 sunDir, double toaFlux, double dt, core::Workers* workers);
void stepSpectralAirMoisture(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws,
                             double dt, core::Workers* workers = nullptr);

} // namespace derivean::weather
