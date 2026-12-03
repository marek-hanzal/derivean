#pragma once

#include "planet/type/Planet.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "volcanism/type/VolcanicAir.hpp"
#include "weather/type/SpectralAir.hpp"

#include <span>

namespace derivean::volcanism {

// Weather step owner. Emits exactly the portion of each eruption overlapping the interval.
void advanceVolcanicForcing(weather::SpectralAir& air, const planet::Planet& planet, std::span<const seismology::GeoSite> sites,
                            double startSeconds, double dt);

// Directions are unit ECEF; altitudes are relative to PlanetRadius.
VolcanicAirSample sampleVolcanicAir(const weather::SpectralAir& air, geometry::Vec3 unitDir, double altitude);
VolcanicCloud volcanicAshCloudAt(const weather::SpectralAir& air, geometry::Vec3 observerUnit);
double volcanicAshFallAt(const weather::SpectralAir& air, geometry::Vec3 unitDir);
double volcanicSunTransmissionAt(const weather::SpectralAir& air, std::span<const seismology::GeoEvent> sources,
                                 geometry::Vec3 unitDir, double altitude, geometry::Vec3 towardSun, double calendarSeconds);

inline constexpr double AshKernelExtent = 4.0;
inline constexpr double AshKernelNormalization = 6.28107753283; // 2π · (1 − exp(−4²/2))

void recordVolcanicFall(VolcanicAir& volcanic, geometry::Vec3 unitDir, double sigmaM, double massKg);

} // namespace derivean::volcanism
