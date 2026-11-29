#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

void updateSphereElevation(SpherePlanet& planet);
// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
void erodeSphereSurface(SpherePlanet& planet, double dtYears);
void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air = nullptr);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const SpherePlanet& planet, size_t cell);
double sedimentPassage(double slope, double distance);

} // namespace derivean::sim
