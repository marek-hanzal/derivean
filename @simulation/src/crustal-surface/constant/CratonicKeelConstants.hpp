#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {

// Conserved depleted harzburgite cratonic mantle keel physical parameters
// (Jordan 1978; Pollack 1986; Walter 1998; Lenardic et al. 2003; Schutt & Lesher 2006;
// Rolf et al. 2012; Capitanio et al. 2020; Pearson et al. 2021).
// For ~22% melt extraction fraction F = 0.22, the complementary depleted harzburgite residue
// thickness per unit extracted buoyant differentiated crust is (1 - F) / F ~= 3.5.
inline constexpr double depletedKeelMeltExtractionResidueRatio = 3.5;
inline constexpr double matureDepletedKeelThicknessMeters = 60000.0;
inline constexpr double maximumDepletedMantleKeelThicknessMeters = 120000.0;
inline constexpr double keelThermalReferenceDepthMeters = 100000.0;
// Depleted harzburgite chemical density deficit relative to fertile pyrolite (~1.8% of 3,300 kg/m^3;
// Jordan 1978; Schutt & Lesher 2006; Pearson et al. 2021).
inline constexpr double depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter = 60.0;
// Dehydrated cratonic keel yield strength boost (up to 2.5x) and creep viscosity boost (up to 25x,
// strictly bounded by maximumLithosphereToAsthenosphereViscosityRatio; Pollack 1986; Lenardic et al. 2003;
// Rolf et al. 2012).
inline constexpr double cratonicYieldStrengthBoostFactor = 1.5;
inline constexpr double cratonicCreepViscosityLogarithmBoost = 3.2188758248682006; // ln(25)
// Thermal erosion timescale of depleted harzburgite keel exposed to super-solidus sub-lithospheric mantle
// at 100 km reference depth (Capitanio et al. 2020; Pearson et al. 2021).
inline constexpr double depletedKeelThermalErosionTimescaleSeconds = 20.0e6 * chronology::secondsPerJulianYear;
// Fraction of Rayleigh-Taylor delaminated dense lower-crustal root thickness entrained from the underlying
// depleted harzburgite keel (Houseman & Molnar 1997; Capitanio et al. 2020).
inline constexpr double delaminationKeelEntrainmentFraction = 0.25;

// Accumulates conserved depleted harzburgite mantle keel residue strictly from real extracted buoyant
// differentiated crust thickness, capped physically at maximumDepletedMantleKeelThicknessMeters so excess
// residue mixes into the deep convecting mantle.
inline void accumulateDepletedMantleKeelFromExtractedBuoyantThickness(float& depletedKeelThicknessMetersInOut,
                                                                      double extractedBuoyantThicknessMeters) noexcept {
    if (!(extractedBuoyantThicknessMeters > 0.0) || !std::isfinite(extractedBuoyantThicknessMeters)) {
        return;
    }
    const double currentMeters = std::max(static_cast<double>(depletedKeelThicknessMetersInOut), 0.0);
    const double updatedMeters =
        std::min(currentMeters + (depletedKeelMeltExtractionResidueRatio * extractedBuoyantThicknessMeters),
                 maximumDepletedMantleKeelThicknessMeters);
    depletedKeelThicknessMetersInOut = static_cast<float>(updatedMeters);
}

} // namespace derivean::simulation::crustalSurface
