#pragma once

#include <optional>

namespace derivean::sim {

struct SlabPathIntake;

inline constexpr double MineralWaterMinPressurePa = 0.5e9;
inline constexpr double MineralWaterMaxPressurePa = 4.0e9;
inline constexpr double MineralWaterMinKelvin = 300.0 + 273.15;

struct MineralWaterInterval {
    double supportedShare{};
    double capacityFraction{};
};

struct SlabDehydrationStep {
    double enteringNearM{}, enteringFarM{}, reachedNearM{}, reachedFarM{};
    double enteringKelvin{}, enteringSpanK{}, ambientKelvin{}, thermalExponent{};
    double thermalRetained{-1.0}; // optional precomputed exp(thermalExponent) to avoid duplicate exp()
};

// Hacker (2008) MORB mineral water capacity (mass fraction of dry basalt) below the wet solidus.
std::optional<double> crustMineralWaterCapacityFraction(double pressurePa, double kelvin);
std::optional<double> crustMineralWaterSolidusKelvin(double pressurePa);
MineralWaterInterval crustMineralWaterInterval(double topPa, double basePa, double topKelvin, double baseKelvin);
double mineralWaterSurplusM3(MineralWaterInterval interval, double basaltM3, double boundM3);
double liberateMineralWater(double& boundM3, double& fluidM3, double surplusM3);

// Liberates prograde mineral-bound water from shallow and buried mafic slab hosts into pore fluid
// along a slab descent/heating step (Hacker 2008, credits/planet.md).
void dehydrateSlabMafic(SlabPathIntake& intake, const SlabDehydrationStep& step);

} // namespace derivean::sim
