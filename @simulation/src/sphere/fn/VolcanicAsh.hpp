#pragma once

#include "sphere/type/GeoEvents.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <span>

namespace derivean::sim {

// Weather step owner. Emits exactly the portion of each eruption overlapping the interval.
void advanceVolcanicForcing(SpectralAir& air, const SpherePlanet& planet, std::span<const GeoSite> sites,
                           double startSeconds, double dt);

// Directions are unit ECEF; altitudes are relative to PlanetRadius.
VolcanicAirSample sampleVolcanicAir(const SpectralAir& air, geometry::Vec3 unitDir, double altitude);
VolcanicCloud volcanicAshCloudAt(const SpectralAir& air, geometry::Vec3 observerUnit);
double volcanicAshFallAt(const SpectralAir& air, geometry::Vec3 unitDir);
double volcanicSunTransmissionAt(const SpectralAir& air, std::span<const GeoEvent> sources,
                                 geometry::Vec3 unitDir, double altitude, geometry::Vec3 towardSun, double calendarSeconds);

inline constexpr double AshKernelExtent = 4.0;
inline constexpr double AshKernelNormalization = 6.28107753283; // 2π · (1 − exp(−4²/2))

void recordVolcanicFall(VolcanicAir& volcanic, geometry::Vec3 unitDir, double sigmaM, double massKg);

} // namespace derivean::sim
