#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {

// Conserved depleted harzburgite cratonic mantle keel physical parameters
// (Jordan 1978; Pollack 1986; Walter 1998; Lenardic et al. 2003; Schutt & Lesher 2006;
// Rolf et al. 2012; Capitanio et al. 2020; Pearson et al. 2021).
// Reference mantle peridotite partial-melt extraction mass fraction F = 0.22 (Walter 1998; Pearson et al. 2021).
inline constexpr double depletedKeelReferenceMeltExtractionFraction = 0.22;
inline constexpr double matureDepletedKeelThicknessMeters = 60000.0;
inline constexpr double maximumDepletedMantleKeelThicknessMeters = 120000.0;
inline constexpr double keelThermalReferenceDepthMeters = 100000.0;
// Depleted harzburgite chemical density deficit relative to fertile pyrolite for F ~= 0.20-0.22
// (Schutt & Lesher 2006, JGR 111 B05401: 14-38 kg/m^3; nominal 30 kg/m^3).
inline constexpr double depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter = 30.0;
// Dehydrated cratonic keel creep viscosity stiffening (up to 25x, strictly bounded by
// maximumLithosphereToAsthenosphereViscosityRatio; Pollack 1986; Lenardic et al. 2003; Rolf et al. 2012).
// Integrated keel yield strength derives strictly from integrating the brittle-ductile envelope over [0, H_lith]
// (which includes H_keel) without multiplying intact yield stress by an ad-hoc factor.
inline constexpr double cratonicCreepViscosityLogarithmBoost = 3.2188758248682006; // ln(25)
// Thermal erosion timescale of depleted harzburgite keel exposed to super-solidus sub-lithospheric mantle
// at 100 km reference depth (Capitanio et al. 2020; Pearson et al. 2021).
inline constexpr double depletedKeelThermalErosionTimescaleSeconds = 20.0e6 * chronology::secondsPerJulianYear;
// Fraction of Rayleigh-Taylor delaminated dense lower-crustal root thickness entrained from the underlying
// depleted harzburgite keel (Houseman & Molnar 1997; Capitanio et al. 2020).
inline constexpr double delaminationKeelEntrainmentFraction = 0.25;

// Computes exact mass-conserving complementary depleted harzburgite residue thickness per unit extracted mantle-melt
// product thickness: H_residue / H_product = ((1 - F) / F) * (rho_product / rho_residue).
[[nodiscard]] constexpr double computeDepletedKeelResidueThicknessRatio(
    double productDensityKilogramsPerCubicMeter, double residueDensityKilogramsPerCubicMeter,
    double meltExtractionFraction = depletedKeelReferenceMeltExtractionFraction) noexcept {
    if (!(meltExtractionFraction > 0.0) || !(meltExtractionFraction < 1.0) ||
        !(productDensityKilogramsPerCubicMeter > 0.0) || !(residueDensityKilogramsPerCubicMeter > 0.0)) {
        return 0.0;
    }
    return ((1.0 - meltExtractionFraction) / meltExtractionFraction) *
           (productDensityKilogramsPerCubicMeter / residueDensityKilogramsPerCubicMeter);
}

// Reference thickness ratio at F = 0.22, product density 2,680 kg/m^3, and depleted harzburgite density
// 3,270 kg/m^3 (= 3,300 - 30 kg/m^3) ~= 2.906.
inline constexpr double depletedKeelMeltExtractionResidueRatio =
    computeDepletedKeelResidueThicknessRatio(2680.0, 3270.0, depletedKeelReferenceMeltExtractionFraction);

// Accumulates conserved depleted harzburgite mantle keel residue strictly from mantle peridotite partial melting
// (never from intracrustal basalt -> felsic anatexis), capped physically at maximumDepletedMantleKeelThicknessMeters
// so excess residue mixes into the deep convecting mantle.
inline void accumulateDepletedMantleKeelFromMantlePeridotiteMelt(
    float& depletedKeelThicknessMetersInOut, double extractedMeltThicknessMeters,
    double productDensityKilogramsPerCubicMeter, double fertileMantleDensityKilogramsPerCubicMeter,
    double meltExtractionFraction = depletedKeelReferenceMeltExtractionFraction) noexcept {
    if (!(extractedMeltThicknessMeters > 0.0) || !std::isfinite(extractedMeltThicknessMeters)) {
        return;
    }
    const double residueDensityKilogramsPerCubicMeter = std::max(
        fertileMantleDensityKilogramsPerCubicMeter - depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter, 1.0);
    const double residueThicknessRatio = computeDepletedKeelResidueThicknessRatio(
        productDensityKilogramsPerCubicMeter, residueDensityKilogramsPerCubicMeter, meltExtractionFraction);
    const double currentMeters = std::max(static_cast<double>(depletedKeelThicknessMetersInOut), 0.0);
    const double updatedMeters = std::min(currentMeters + (residueThicknessRatio * extractedMeltThicknessMeters),
                                          maximumDepletedMantleKeelThicknessMeters);
    depletedKeelThicknessMetersInOut = static_cast<float>(updatedMeters);
}

} // namespace derivean::simulation::crustalSurface
