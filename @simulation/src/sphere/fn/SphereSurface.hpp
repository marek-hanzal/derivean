#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"
#include "sphere/type/SphereRiverExchange.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

void updateSphereElevation(SpherePlanet& planet, core::Workers* workers = nullptr);
// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum (m).
double sphereReferenceDatumM();
// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001) and flexural rigidity D(Te).
double effectiveElasticThicknessM(const SpherePlanet& planet, size_t cell, bool includeDamage = true);
double lithosphericFlexuralRigidity(double elasticThicknessM);
// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
// If provided, exchanges accumulate into one entry per cell across positive steps.
void erodeSphereSurface(SpherePlanet& planet, double dtYears, std::span<SphereRiverExchange> exchange = {},
                        SphereRiverFunding* riverFunding = nullptr);
void updateSphereAtmosphericDatum(SpherePlanet& planet, core::Workers* workers = nullptr);
// Geological runoff forcing from the long-term wind, terrain and marine fetch.
void updateMeanSphereRain(SpherePlanet& planet, core::Workers* workers = nullptr);
void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);
struct SurfaceCut {
    double felsic{}; // m³ of source rock, used for transported sediment
    double basalt{};
    double water{}; // m³ of liquid equivalent released from the removed rock
    double volume{}; // actual geometric m³ removed from the column
};
// The caller deposits the sediment and reconciles the water ledger after all cuts.
SurfaceCut cutSphereSurface(SpherePlanet& planet, size_t cell, double volume);
SurfaceCut cutSphereCover(SpherePlanet& planet, size_t cell, double volume);
SurfaceCut cutSphereBedrock(SpherePlanet& planet, size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const SpherePlanet& planet, size_t cell);
double residueVolume(double basaltEquivalentM3);

struct SphereSedimentPassage {
    double incoming{}; // fraction of incoming sediment carried through the reach
    double local{};    // fraction of sediment released along the reach that exits
};
SphereSedimentPassage sphereSedimentPassage(double dischargeM3Yr, double bedAreaM2);

} // namespace derivean::sim
