#pragma once

#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/type/OceanState.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::ocean {

inline constexpr double OceanMaskCutoff = 0.30;

// Non-owning view of continental standing freshwater stocks updated during water settling.
struct FreshwaterStorage {
    std::vector<double>& cellM3;
    std::vector<double>& level;
    double& volume;
};

struct StandingWaterInput {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;
    OceanState& ocean;
    FreshwaterStorage freshwater;
    double runningWaterM3{};
    double waterInventoryM3{};
};

// Withdraw proportionally to positive weights, capped by each stock.
// Both spans have the same size. Returns the actual withdrawal in m^3.
double withdrawLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3);

// A physical source has already paid this volume into surfaceWater. Record
// its position in the liquid inventory before the next hydraulic equilibrium.
inline void placeSurfaceWater(OceanState& ocean, std::vector<double>& freshwaterCellM3,
                              double& freshwaterVolume, size_t cell, double volume) {
    if (volume <= 0.0) return;
    if (!ocean.marineCellM3.empty() && ocean.marineCellM3[cell] > 0.0) {
        ocean.marineCellM3[cell] += volume;
    } else if (!ocean.marineCellM3.empty() || !freshwaterCellM3.empty()) {
        if (freshwaterCellM3.empty()) freshwaterCellM3.resize(ocean.marineCellM3.size());
        freshwaterCellM3[cell] += volume;
        freshwaterVolume += volume;
    }
}

// Remap the stored liquid after bed or inventory changes, then publish its
// exact wet cells and, optionally, the reference basin's tide integrals.
void settleStandingWater(const StandingWaterInput& input, bool calculateTides, bool publishGeometry = true,
                         core::Workers* workers = nullptr);
// Fast O(N) exact drawdown when marine water was only subtracted from already-wet ocean
// cells without uncovering any sill or draining detached marine pools. Returns false if
// full basin settling is required.
bool settleMarineDrawdownFast(const StandingWaterInput& input, bool publishGeometry = false);
void publishMarineGeometry(const grid::IcoGrid& grid, OceanState& ocean, bool calculateTides = true);

// The primary ocean and a detached salt basin each have their own head.
inline double marineLevelAt(const OceanState& ocean, std::span<const float> elevation, size_t cell) {
    if (ocean.surfaceWater <= 0.0) return DryWaterLevel;
    const double bed = elevation[cell];
    if (ocean.seaLevel > bed && (ocean.oceanWet.empty() || ocean.oceanWet[cell]))
        return ocean.seaLevel;
    if (!ocean.marinePoolLevel.empty() && ocean.marinePoolLevel[cell] > bed)
        return ocean.marinePoolLevel[cell];
    return DryWaterLevel;
}

inline bool marineWetAt(const OceanState& ocean, std::span<const float> elevation, size_t cell) {
    return marineLevelAt(ocean, elevation, cell) != DryWaterLevel;
}

inline double exposedSurfaceAt(const OceanState& ocean, std::span<const float> elevation,
                               std::span<const double> freshwaterLevel, size_t cell) {
    const double fresh = ocean.surfaceWater > 0.0 && !freshwaterLevel.empty()
        ? freshwaterLevel[cell] : DryWaterLevel;
    return std::max({double(elevation[cell]), marineLevelAt(ocean, elevation, cell), fresh});
}

// Standing liquid depth actually stored above the column (m). Published sea geometry may be stale.
inline double surfaceWaterDepth(const OceanState& ocean, std::span<const double> cellArea,
                                std::span<const float> elevation,
                                std::span<const double> freshwaterCellM3,
                                std::span<const double> freshwaterLevel, size_t cell) {
    if (ocean.surfaceWater <= 0.0) return 0.0;
    if (!ocean.marineCellM3.empty()) {
        const double fresh = freshwaterCellM3.empty() ? 0.0 : freshwaterCellM3[cell];
        return (ocean.marineCellM3[cell] + fresh) / cellArea[cell];
    }
    const double fresh = freshwaterLevel.empty() ? DryWaterLevel : freshwaterLevel[cell];
    return std::max(0.0, std::max(fresh, marineLevelAt(ocean, elevation, cell)) - elevation[cell]);
}

// Lithology receives the pressure from the atmosphere and the water
// actually stored above the column. Published sea geometry may be stale.
inline double surfaceOverburden(double surfacePressurePa, const OceanState& ocean,
                                std::span<const double> cellArea,
                                std::span<const float> elevation,
                                std::span<const double> freshwaterCellM3,
                                std::span<const double> freshwaterLevel, size_t cell) {
    return surfacePressurePa + physics::Gravity * physics::LiquidEquivalentDensity
        * surfaceWaterDepth(ocean, cellArea, elevation, freshwaterCellM3, freshwaterLevel, cell);
}

// Keep only contributors from the sampled water body. Two nearby flooded
// cells can belong to different basins separated by a sill.
inline bool restrictMarineTriangle(const OceanState& ocean, std::span<const float> elevation,
                                   double level, grid::TriangleSample& tri) {
    double weight = 0.0;
    for (size_t k = 0; k < tri.v.size(); ++k) {
        if (marineLevelAt(ocean, elevation, size_t(tri.v[k])) != level) tri.w[k] = 0.0;
        weight += tri.w[k];
    }
    if (weight <= 0.0) return false;
    for (double& w : tri.w) w /= weight;
    return true;
}

} // namespace derivean::ocean
