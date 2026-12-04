#include "petrology/fn/DikeAscent.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "material/definition/Basalt.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::petrology {

// Giordano, Russell & Dingwell (2008, EPSL 271, Table 1) VFT viscosity for Gale et al. (2013)
// mean ALL-MORB basalt (anhydrous mean molar mass 62.5346 g/mol). Exact closed-form reduction
// of the 11-oxide mol% formulation: log10(eta) = -4.55 + B(H_mol%) / (T - C(H_mol%)).
double basaltMeltViscosityPaS(double magmaKelvin, double waterWtPct) {
    constexpr double DryMeanMolarMass = 62.5346255172;
    constexpr double WaterMolarMass = 18.015;
    constexpr double BLin = 7895.711117, BQuad = -2472.899820, BH = 57.4, BsH = -57.527633;
    constexpr double CLin = 577.102626, CQuad = 37.696097, CsH = 12.847399;
    const double w = std::clamp(waterWtPct, 0.0, 10.0);
    const double molH = w / WaterMolarMass;
    const double molD = (100.0 - w) / DryMeanMolarMass;
    const double hMolPct = 100.0 * molH / (molH + molD);
    const double s = 1.0 - 0.01 * hMolPct;
    const double log1pH = core::exact::log1p(hMolPct);
    const double B = s * (BLin + s * BQuad + hMolPct * BsH) + hMolPct * BH + 141.5 * log1pH;
    const double C = s * (CLin + s * CQuad + hMolPct * CsH) - 99.5 * log1pH;
    const double t = std::clamp(magmaKelvin, C + 120.0, 2400.0);
    const double log10Eta = std::clamp(-4.55 + B / (t - C), -2.0, 12.0);
    return core::exact::exp10(log10Eta);
}

namespace {

// Pansino et al. (2019), Table 2, credits/planet.md. Representative episodic
// dike collection window over which a subcatchment assembles one batch.
constexpr double CollectionSeconds = 1.0e11;

// Rivalta & Dahm (2006), §5.2, credits/planet.md. Effective fracture toughness
// at dike scale matched to lithospheric elastic moduli.
constexpr double FractureToughnessPaSqrtM = 100.0e6;
constexpr double ShearModulusPa = LithosphereYoungsModulusPa / (2.0 * (1.0 + LithospherePoissonRatio));
constexpr double DiffusivityM2s = SilicateConductivity / (BasaltDensity * SilicateHeatCapacity);

constexpr int CoolingIntervals = 128;
constexpr double CoolingStepK = double(material::definition::Basalt.liquidus) / CoolingIntervals;
constexpr double StefanScale = SilicateHeatCapacity * std::numbers::inv_sqrtpi / SilicateFusionJkg;

struct ChillSample {
    double lambda{};
    double slopePerStep{};
};

std::array<ChillSample, CoolingIntervals + 1> coolingTable() {
    std::array<ChillSample, CoolingIntervals + 1> table{};
    for (int i = 0; i <= CoolingIntervals; ++i) {
        const double target = (StefanScale * CoolingStepK) * i;
        // Lister (1994a), Eq. 3.3c, credits/planet.md.
        double lambda = std::min(target, 1.0);
        double slope = 1.0;
        for (int j = 0; j < 10; ++j) {
            const double wall = core::exact::exp(lambda * lambda) * core::exact::erfc(-lambda);
            slope = (1.0 + 2.0 * lambda * lambda) * wall + 2.0 * lambda * std::numbers::inv_sqrtpi;
            lambda -= (lambda * wall - target) / slope;
        }
        table[size_t(i)] = {lambda, (StefanScale * CoolingStepK) / slope};
    }
    return table;
}

double chillFactor(double contrastK) {
    if (contrastK <= 0.0) return 0.0;
    static const auto table = coolingTable();
    const double position = contrastK / CoolingStepK;
    const int lower = std::min(CoolingIntervals - 1, int(position));
    const auto [low, lowerSlope] = table[size_t(lower)];
    const auto [high, upperSlope] = table[size_t(lower + 1)];
    const double t = position - lower;
    const double difference = high - low;
    return std::clamp(std::lerp(low, high, t) + t * (1.0 - t) *
        std::lerp(lowerSlope - difference, difference - upperSlope, t), low, high);
}

// Davis et al. (2020), Eq. 4, credits/planet.md.
double dikeHeadRadiusM(double buoyancyPaPerM) {
    const double root = core::approx::cbrt(3.0 * FractureToughnessPaSqrtM / (8.0 * std::numbers::inv_sqrtpi * buoyancyPaPerM));
    return root * root;
}

double meanWindowContrast(std::span<const DikeRoofLayer> layers, double top, double window, double liquidDensity) {
    double contrast = 0.0;
    double left = window;
    for (const auto& layer : layers) {
        if (top >= layer.thicknessM) {
            top -= layer.thicknessM;
            continue;
        }
        const double span = std::min(left, layer.thicknessM - top);
        contrast = std::fma(layer.densityKgM3 - liquidDensity, span / window, contrast);
        left -= span;
        if (left <= 0.0) break;
        top = 0.0;
    }
    return contrast;
}

bool hasBuoyantPath(std::span<const DikeRoofLayer> layers, double height, double window, double liquidDensity) {
    // Taisne & Jaupart (2009), credits/planet.md. Buoyancy integrated over the
    // finite leading dike head is piecewise linear between layer interfaces.
    const double end = height - window;
    const auto supported = [&](double top) { return meanWindowContrast(layers, top, window, liquidDensity) > 0.0; };
    if (!supported(0.0) || (end > 0.0 && !supported(end))) return false;
    double boundary = 0.0;
    for (const auto& layer : layers) {
        if (layer.thicknessM == 0.0) continue;
        boundary += layer.thicknessM;
        const double shifted = boundary - window;
        if ((boundary < end && !supported(boundary)) ||
            (shifted > 0.0 && shifted < end && !supported(shifted))) return false;
    }
    return true;
}

} // namespace

double dikeExtrusiveShare(const DikeSupply& supply, std::span<const DikeRoofLayer> topToBase) {
    if (!(supply.areaM2 > 0.0 && supply.volumeM3 > 0.0 && supply.waterM3 >= 0.0 &&
          supply.magmaKelvin > 0.0 && supply.seconds > 0.0 && supply.sourceDensityKgM3 > 0.0) ||
        !std::isfinite(supply.areaM2) || !std::isfinite(supply.volumeM3) || !std::isfinite(supply.waterM3) ||
        !std::isfinite(supply.magmaKelvin) || !std::isfinite(supply.seconds) || !std::isfinite(supply.sourceDensityKgM3))
        return 0.0;

    // Almeev et al. (2007), credits/planet.md. Dissolved water depresses basalt
    // solidus and liquidus by 39.69 * wt%^0.73 K up to 4.2 wt% H2O.
    const double scale = std::max(supply.volumeM3, supply.waterM3);
    const double basaltMass = BasaltDensity * (supply.volumeM3 / scale);
    const double waterMass = physics::LiquidEquivalentDensity * (supply.waterM3 / scale);
    const double waterWtPct = 100.0 * (waterMass / (basaltMass + waterMass));
    const double depressionK = waterWtPct > 0.0 ? 39.69 * core::approx::pow(std::min(4.2, waterWtPct), 0.73) : 0.0;
    if (supply.magmaKelvin <= double(material::definition::Basalt.solidus) - depressionK) return 0.0;
    const double liquidusK = double(material::definition::Basalt.liquidus) - depressionK;

    double height = 0.0;
    for (const auto& layer : topToBase) {
        if (!(layer.thicknessM >= 0.0) || !std::isfinite(layer.thicknessM)) return 0.0;
        if (layer.thicknessM == 0.0) continue;
        if (!(layer.densityKgM3 > 0.0 && layer.wallKelvin >= 0.0) ||
            !std::isfinite(layer.densityKgM3) || !std::isfinite(layer.wallKelvin)) return 0.0;
        height += layer.thicknessM;
    }
    if (!std::isfinite(height)) return 0.0;
    if (height == 0.0) return 1.0;

    // Ochs & Lange (1999) + Lange & Carmichael (1987), credits/planet.md.
    // Partial molar volume of dissolved H2O is 22.9 cm³/mol; anhydrous melt density
    // ranges from ~2700 kg/m³ (basalt) down to ~2420 kg/m³ (differentiated continental arc andesite/dacite).
    constexpr double WaterMolarKg = 0.018015;
    constexpr double WaterDissolvedDensity = WaterMolarKg / 22.9e-6;
    const double dryLiquidDensity = std::clamp(supply.liquidDensityKgM3 > 0.0 ? supply.liquidDensityKgM3 : BasaltLiquidDensityKgM3,
                                               2200.0, 2900.0);
    const double basaltLiquid = basaltMass / dryLiquidDensity;
    const double waterLiquid = waterMass / WaterDissolvedDensity;
    const double liquidVol = basaltLiquid + waterLiquid;
    const double liquidDensity = std::lerp(dryLiquidDensity, WaterDissolvedDensity, waterLiquid / liquidVol);
    const double gradient = physics::Gravity * (supply.sourceDensityKgM3 - liquidDensity);
    if (!(gradient > 0.0) || !std::isfinite(gradient)) return 0.0;

    // Davis et al. (2020), Eqs. 4–5, and (2023), Eq. 2.2; Lister (1994a), credits/planet.md.
    // Steady dike flux rate (m³/s per unit strike) times episodic CollectionSeconds keeps
    // dike propagation independent of step duration dt (no dt⁴ cutoff below 3169 yr).
    const double radius = dikeHeadRadiusM(gradient);
    const double radiusSq = radius * radius;
    const double criticalVolume = (16.0 * (1.0 - LithospherePoissonRatio) / (9.0 * ShearModulusPa)) * gradient * radiusSq * radiusSq;
    const double strike = std::sqrt(std::min(supply.areaM2, 4.0 * radiusSq));
    if (!(strike > 0.0)) return 0.0;
    const double steadyFluxRateM2s = (scale / supply.areaM2) * (strike * liquidVol) / supply.seconds;
    const double pulseM2 = steadyFluxRateM2s * CollectionSeconds;
    if (!(pulseM2 > criticalVolume / strike)) return 0.0;

    double densityContrast = 0.0;
    double cooling = 0.0;
    bool uniformlyBuoyant = true;
    for (const auto& layer : topToBase) {
        if (layer.thicknessM == 0.0) continue;
        const double weight = layer.thicknessM / height;
        const double contrast = layer.densityKgM3 - liquidDensity;
        uniformlyBuoyant &= contrast > 0.0;
        densityContrast = std::fma(weight, contrast, densityContrast);
        cooling = std::fma(weight, chillFactor(liquidusK - layer.wallKelvin), cooling);
    }
    if (!(densityContrast > 0.0) ||
        (!uniformlyBuoyant && !hasBuoyantPath(topToBase, height, std::min(height, 2.0 * radius), liquidDensity)))
        return 0.0;
    if (cooling == 0.0) return 1.0;

    // Lister (1994a), Eqs. 3.5 & 5.1; O'Neill et al. (2007), §2.4–2.5; Giordano et al. (2008).
    const double meltViscosityPaS = basaltMeltViscosityPaS(supply.magmaKelvin, waterWtPct);
    const double scaledHeight = height / 0.48;
    const double areaPerHeight = (0.75 * pulseM2) / scaledHeight;
    const double squared = areaPerHeight * areaPerHeight;
    const double mobility = (physics::Gravity / meltViscosityPaS) * densityContrast;
    const double reachScale = (mobility / DiffusivityM2s) * squared * squared / (scaledHeight * cooling * cooling);
    return reachScale > 1.0 ? 1.0 - core::approx::pow(reachScale, -0.2) : 0.0;
}

} // namespace derivean::petrology
