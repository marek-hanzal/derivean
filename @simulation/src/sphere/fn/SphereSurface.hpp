#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "planet/type/Planet.hpp"
#include "hydrology/type/RiverExchange.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
// If provided, exchanges accumulate into one entry per cell across positive steps.
void erodeSphereSurface(planet::Planet& planet, double dtYears, std::span<hydrology::RiverExchange> exchange = {},
                        SphereRiverFunding* riverFunding = nullptr);
void updateSphereAtmosphericDatum(planet::Planet& planet, core::Workers* workers = nullptr);
// Geological runoff forcing from the long-term wind, terrain and marine fetch.
void updateMeanSphereRain(planet::Planet& planet, core::Workers* workers = nullptr);
void finalizeSphereClimate(planet::Planet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);

struct SphereSedimentPassage {
    double incoming{}; // fraction of incoming sediment carried through the reach
    double local{};    // fraction of sediment released along the reach that exits
};
SphereSedimentPassage sphereSedimentPassage(double dischargeM3Yr, double bedAreaM2);

} // namespace derivean::sim
