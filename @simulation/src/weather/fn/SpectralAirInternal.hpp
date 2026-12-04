#pragma once

#include "geometry/type/Vec3.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "weather/type/SpectralAir.hpp"
#include "weather/type/WeatherContext.hpp"

#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::weather {

struct AirStepWorkspace {
    spectral::SpectralWorkspace ws;
    std::vector<double> psiRe, psiIm;
    std::vector<double> seaTemp, zonalSeaTemp, zonalStream, zonalVort, zonalDTdLat;
    std::vector<double> nextVort, nextTemp, nextMoist, nextCloud, nextDust;
    std::vector<double> advMoist, vertMotionGrid;

    // Cached spectral hyperdamping and Rossby-Haurwitz phase rotation per (truncation, modes, dt, rotation).
    int cachedTruncation{-1};
    int cachedModes{-1};
    double cachedDt{-1.0};
    double cachedRotation{-1.0};
    std::vector<double> modeDamp, modeCos, modeSin;
};

void advectSpectralAirRows(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws,
                           geometry::Vec3 sunDir, double toaFlux, double dt, core::Workers* workers);
void stepSpectralAirMoisture(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws, double dt);

} // namespace derivean::weather
