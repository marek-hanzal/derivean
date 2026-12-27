#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"

namespace derivean::engine::surfaceExplorer {

// Default basaltic silicate solidus/liquidus window [K] matching authoritative PlanetColumnConstants EOS.
// Silicate solidus floor (800 K) strictly excludes volatile liquids (e.g., 290 K liquid water oceans, T_melt = 273 K)
// from ever activating incandescent basaltic magma-ocean crust rafts.
inline constexpr double minimumSilicateMagmaSolidusKelvin = 800.0;
inline constexpr double exposedMagmaSkinRampStartKelvin = minimumSilicateMagmaSolidusKelvin;
inline constexpr double exposedMagmaSkinRampFullKelvin = 1'050.0;
inline constexpr double defaultMagmaCrustSolidusKelvin = simulation::planetColumns::basaltSolidusTemperatureKelvin;
inline constexpr double defaultMagmaCrustLiquidusKelvin = simulation::planetColumns::basaltLiquidusTemperatureKelvin;
inline constexpr double magmaCrustTemperatureGateSpanKelvin = 80.0;
inline constexpr double magmaCrustQuenchedCollarSpanKelvin = 320.0;
inline constexpr double magmaCrustMinimumDepthMeters = 0.02;
inline constexpr double magmaCrustFullDepthMeters = 0.20;
inline constexpr double exposedMagmaPercolationRampWidth = 0.10;
// Superheated silicate magma-ocean crust meltout window [K]: chilled solid plates persist across 1,500..2,600 K and
// smoothly melt completely into bare incandescent magma by 3,200 K, matching radiative silicate-vapor optics.
inline constexpr double magmaCrustSuperheatedMeltoutStartKelvin = 2'600.0;
inline constexpr double magmaCrustSuperheatedMeltoutCompleteKelvin = 3'200.0;
// Calibrated 555 nm Wien reciprocal-temperature mean radiative cooling shift [K^-1] of active sub-rift viscoelastic
// skin clots + unchilled T_bulk tearing seams (Flynn & Mouginis-Mark 1992; Flynn et al. 1993), smoothly decaying to
// zero during supercritical meltout so near and far 555 nm linear radiance averages agree while keeping T <= T_bulk.
inline constexpr double magmaCrustRiftMeanCoolingInverseKelvin = 2.05e-5;

// Quantized thermal refresh period [s] for static molten chunks outside the dynamic wave patch.
inline constexpr double nearStaticMagmaCrustRefreshSeconds = 2.0;
inline constexpr double farStaticMagmaCrustRefreshSeconds = 8.0;

} // namespace derivean::engine::surfaceExplorer
