#pragma once

#include "astronomy/type/Instant.hpp"
#include "planet/type/Planet.hpp"
#include "weather/type/SpectralAir.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::weather {

// Live global weather atlas (width = 256 lon, height = 256 = 128 top [cloud, precip, pressure, rh]
// + 128 bottom [windEast, windNorth, temp, cyclonicVorticity]) for crisp hurricane eyes, comma fronts & supercells.
constexpr int GlobalWeatherWidth = 256;
constexpr int GlobalWeatherLatRows = 128;
constexpr int GlobalWeatherHeight = GlobalWeatherLatRows * 2;

std::vector<uint8_t> packGlobalWeatherMap(const SpectralAir& air, double temperatureScale,
                                          core::Workers* workers = nullptr);

// Initialises the spectral atmosphere from the evolved sphere planet (orography, land mask,
// baseline zonal jets and climatological temperature/moisture).
SpectralAir makeSpectralAir(const planet::Planet& planet, int truncation = 42);

// Refreshes atmosphere orography, land mask and planetary rotation Ω(t) after a live geological step.
void syncSpectralAirSurface(SpectralAir& air, const planet::Planet& planet);

// Advances the global spectral atmosphere by `dtSeconds` at astronomical `instant`:
//   1. Exact spectral Poisson inversion: ψ_lm = -R² / (l(l+1)) · ζ_lm (0 CG iterations!)
//   2. Exact spectral curl wind (u, v) = k × ∇ψ
//   3. Semi-Lagrangian dynamics and locally conservative vapour transport on S²
//   4. Real S2 solar insolation, thermal wind, surface friction, evaporation, rain/snow & dust
//   5. Exact analytic spectral hyperdamping exp(-ν (l(l+1)/R²)² dt)
void stepSpectralAir(SpectralAir& air, const planet::Planet& planet, const astronomy::Instant& instant, double dtSeconds,
                     core::Workers* workers = nullptr);

// Smooth seam-free evaluation of wind (ECEF ℝ³ tangent), temperature, barometric pressure,
// humidity, precipitation, clouds and dust at any 3D point on/above the sphere.
geometry::Vec3 sampleSpectralAirWind(const SpectralAir& air, geometry::Vec3 unitDir, double altitude);
AirSample sampleSpectralAir(const SpectralAir& air, geometry::Vec3 unitDir, double altitude);
AirSample sampleAmbientSpectralAir(const SpectralAir& air, geometry::Vec3 unitDir, double altitude);
AirSample sampleSpectralAirAt(const SpectralAir& air, geometry::Vec3 unitDir, double altitude,
                              std::span<const seismology::GeoEvent> sources, double calendarSeconds);

} // namespace derivean::weather
