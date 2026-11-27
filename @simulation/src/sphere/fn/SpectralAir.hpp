#pragma once

#include "astronomy/type/Instant.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

// Initialises the spectral atmosphere from the evolved sphere planet (orography, land mask,
// baseline zonal jets and climatological temperature/moisture).
SpectralAir makeSpectralAir(const SpherePlanet& planet, int truncation = 42);

// Refreshes atmosphere orography, land mask and planetary rotation Ω(t) after a live geological step.
void syncSpectralAirSurface(SpectralAir& air, const SpherePlanet& planet);

// Advances the global spectral atmosphere by `dtSeconds` at astronomical `instant`:
//   1. Exact spectral Poisson inversion: ψ_lm = -R² / (l(l+1)) · ζ_lm (0 CG iterations!)
//   2. Exact spectral curl wind (u, v) = k × ∇ψ
//   3. Semi-Lagrangian advection of vorticity, temperature, moisture and dust on S²
//   4. Real S2 solar insolation, thermal wind, surface friction, evaporation, rain/snow & dust
//   5. Exact analytic spectral hyperdamping exp(-ν (l(l+1)/R²)² dt)
void stepSpectralAir(SpectralAir& air, const SpherePlanet& planet, const Instant& instant, double dtSeconds);

// Smooth seam-free evaluation of wind (ECEF ℝ³ tangent), temperature, barometric pressure,
// humidity, precipitation, clouds and dust at any 3D point on/above the sphere.
AirSample sampleSpectralAir(const SpectralAir& air, Vec3 unitDir, double altitude);

} // namespace derivean::sim
