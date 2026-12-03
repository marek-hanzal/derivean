#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "planet/type/Planet.hpp"
#include "hydrology/type/RiverExchange.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

void updateSphereElevation(planet::Planet& planet, core::Workers* workers = nullptr);
// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum (m).
double sphereReferenceDatumM();
// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001) and flexural rigidity D(Te).
double effectiveElasticThicknessM(const planet::Planet& planet, size_t cell, bool includeDamage = true);
double lithosphericFlexuralRigidity(double elasticThicknessM);
// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
// If provided, exchanges accumulate into one entry per cell across positive steps.
void erodeSphereSurface(planet::Planet& planet, double dtYears, std::span<hydrology::RiverExchange> exchange = {},
                        SphereRiverFunding* riverFunding = nullptr);
void updateSphereAtmosphericDatum(planet::Planet& planet, core::Workers* workers = nullptr);
// Geological runoff forcing from the long-term wind, terrain and marine fetch.
void updateMeanSphereRain(planet::Planet& planet, core::Workers* workers = nullptr);
void finalizeSphereClimate(planet::Planet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);
struct SurfaceCut {
    double felsic{}; // m³ of source rock, used for transported sediment
    double basalt{};
    double water{}; // m³ of liquid equivalent released from the removed rock
    double volume{}; // actual geometric m³ removed from the column
};
// The caller deposits the sediment and reconciles the water ledger after all cuts.
SurfaceCut cutSphereSurface(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutSphereCover(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutSphereBedrock(planet::Planet& planet, size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const planet::Planet& planet, size_t cell);
double residueVolume(double basaltEquivalentM3);

struct SphereSedimentPassage {
    double incoming{}; // fraction of incoming sediment carried through the reach
    double local{};    // fraction of sediment released along the reach that exits
};
SphereSedimentPassage sphereSedimentPassage(double dischargeM3Yr, double bedAreaM2);

} // namespace derivean::sim
