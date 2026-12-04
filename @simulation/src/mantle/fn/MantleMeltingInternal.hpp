#pragma once

#include "mantle/fn/MantleMelting.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "physics/constant/Earth.hpp"

#include <array>
#include <cmath>
#include <vector>

namespace derivean::mantle {

// Katz et al. (2003), Table 3 and Herzberg et al. (2000) / Hirschmann (2000) high-pressure
// peridotite continuation to 10 GPa (~309 km), credits/planet.md.
inline constexpr double MeltMaximumPressure = 10.0e9;
inline constexpr double MeltPressurePerMetre = petrology::MantleDensity * physics::Gravity;
inline constexpr double MeltMaximumDepth = MeltMaximumPressure / MeltPressurePerMetre;

// Katz et al. (2003), Eq. 23 and Table 2.
inline constexpr double MeltAdiabat = 40.0e-6 / (petrology::MantleDensity * petrology::SilicateHeatCapacity);
inline constexpr double MeltEntropyRatio = 300.0 / petrology::SilicateHeatCapacity;

// Compact L3-resident float tables (~0.53 MB dry + ~3.0 MB hydrous across slices 1..24).
inline constexpr int DryPotentialSegments = 256;
inline constexpr int DryDepthSegments = 64;
inline constexpr int HydrousWaterSlices = 24;
inline constexpr int HydrousPotentialSegments = 128;
inline constexpr int HydrousDepthSegments = 32;
inline constexpr double MaxTabulatedWater = 0.005;

struct MeltMoment {
    double mass{};
    double thermal{};
    double water{};
    double carbon{};
};

struct MeltMomentF {
    float mass{};
    float thermal{};
    float water{};
    float carbon{};
};

struct MeltIntegralF {
    MeltMomentF uniform;
    MeltMomentF depth;
};

struct ColumnEvaluation {
    double depth{};
    double meltColumn{};
    double thermalColumn{};
    double waterColumn{};
    double carbonColumn{};
    double sourceFluxDepth{};
};

template <int DepthSegs>
struct TabulatedColumn {
    float onsetDepthM{};
    std::array<MeltIntegralF, DepthSegs + 1> integrals{};
};

template <int DepthSegs>
struct MeltingSlice {
    double solidusPotentialK{};
    double liquidusPotentialK{};
    std::vector<TabulatedColumn<DepthSegs>> columns;
};

struct HydrousMeltingGrid {
    // Slices 1..HydrousWaterSlices are stored here; slice 0 routes directly to dryMeltingSlice().
    std::array<MeltingSlice<HydrousDepthSegments>, HydrousWaterSlices> slices;
};

template <int DepthSegs>
constexpr double meltAscentAt(int index) {
    const double share = double(index) / DepthSegs;
    return share * share;
}

inline MeltMoment meltMomentToDouble(const MeltMomentF& m) {
    return {double(m.mass), double(m.thermal), double(m.water), double(m.carbon)};
}

inline MeltMomentF meltMomentToFloat(const MeltMoment& m) {
    return {float(m.mass), float(m.thermal), float(m.water), float(m.carbon)};
}

inline double meltThermalMoment(double meltFraction) {
    return -core::exact::expm1(-MeltEntropyRatio * meltFraction) / MeltEntropyRatio;
}

inline MeltMoment momentForMelt(double meltFraction) {
    if (!(meltFraction > 0.0)) return {};
    return {meltFraction, meltThermalMoment(meltFraction),
            petrology::batchMeltWaterFraction(meltFraction),
            petrology::batchMeltCarbonFraction(meltFraction)};
}

inline MeltMoment blendMeltMoments(const MeltMoment& low, const MeltMoment& high, double fraction) {
    return {std::lerp(low.mass, high.mass, fraction), std::lerp(low.thermal, high.thermal, fraction),
            std::lerp(low.water, high.water, fraction), std::lerp(low.carbon, high.carbon, fraction)};
}

inline MeltMoment integrateMeltMoment(const MeltMoment& prefix, const MeltMoment& previous,
                                      const MeltMoment& next, double span) {
    const double half = 0.5 * span;
    return {prefix.mass + (previous.mass + next.mass) * half,
            prefix.thermal + (previous.thermal + next.thermal) * half,
            prefix.water + (previous.water + next.water) * half,
            prefix.carbon + (previous.carbon + next.carbon) * half};
}

inline ColumnEvaluation blendColumnEvaluations(const ColumnEvaluation& low, const ColumnEvaluation& high, double fraction) {
    const double depth = std::lerp(low.depth, high.depth, fraction);
    if (depth <= 0.0) return {};
    return {depth,
            std::lerp(low.meltColumn, high.meltColumn, fraction),
            std::lerp(low.thermalColumn, high.thermalColumn, fraction),
            std::lerp(low.waterColumn, high.waterColumn, fraction),
            std::lerp(low.carbonColumn, high.carbonColumn, fraction),
            std::lerp(low.sourceFluxDepth, high.sourceFluxDepth, fraction)};
}

inline DecompressionMelting toDecompressionMelting(const ColumnEvaluation& eval, double potentialK) {
    if (eval.depth <= 0.0 || eval.meltColumn <= 0.0) return {};
    const double meltPotential = potentialK * (eval.thermalColumn / eval.meltColumn);
    return {eval.depth, eval.meltColumn, meltPotential, eval.waterColumn, eval.carbonColumn, eval.sourceFluxDepth};
}

const MeltingSlice<DryDepthSegments>& dryMeltingSlice();
const HydrousMeltingGrid& hydrousMeltingGrid();
DecompressionMelting hydrousDecompressionMelting(double potentialK, double lidM, double share, double waterMassFraction);

} // namespace derivean::mantle
