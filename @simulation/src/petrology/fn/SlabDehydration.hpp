#pragma once

#include <optional>

namespace derivean::petrology {

inline constexpr double MineralWaterMinPressurePa = 0.5e9;
inline constexpr double MineralWaterMaxPressurePa = 4.0e9;
inline constexpr double MineralWaterMinKelvin = 300.0 + 273.15;
inline constexpr double AnhydrousEclogiteWaterFraction = 0.0003; // 0.03 wt% (300 ppm) NAMs in eclogite (Hacker 2008 Table 1)

struct MineralWaterInterval {
    double supportedShare{};    // fraction inside Hacker (2008) [0.5, 4.0] GPa & T >= 300 C
    double capacityFraction{};  // integrated capacity over supportedShare
    double highPressureShare{}; // fraction with P > 4.0 GPa & T >= 300 C (continued from 4.0 GPa boundary)
    double highPressureCap{};   // integrated 4.0 GPa boundary capacity over highPressureShare
};

struct SlabMaficHost {
    double basaltM3{};
    double shallowBasaltShare{-1.0}; // <0 disables P-T MORB dehydration fallback
    double topPressurePa{};
    double basePressurePa{};
    double shallowWaterM3{};
    double buriedWaterM3{};
    double shallowFluidWaterM3{};
    double buriedFluidWaterM3{};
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
double mineralWaterSurplusM3(MineralWaterInterval interval, double basaltM3, double boundM3, double totalWaterM3 = -1.0);
double liberateMineralWater(double& boundM3, double& fluidM3, double surplusM3);

// Liberates prograde mineral-bound water from shallow and buried mafic slab hosts into pore fluid
// along a slab descent/heating step (Hacker 2008, credits/planet.md).
void dehydrateSlabMafic(SlabMaficHost& host, const SlabDehydrationStep& step);

} // namespace derivean::petrology
