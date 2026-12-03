#pragma once

#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::core { class Workers; }

namespace derivean::sim {

inline constexpr double SphereOceanMaskCutoff = 0.30;

// A physical source has already paid this volume into surfaceWater. Record
// its position in the liquid inventory before the next hydraulic equilibrium.
inline void placeSphereSurfaceWater(SpherePlanet& planet, size_t cell, double volume) {
    if (volume <= 0.0 || planet.marineCellM3.empty()) return;
    if (planet.marineCellM3[cell] > 0.0) {
        planet.marineCellM3[cell] += volume;
    } else {
        if (planet.freshwaterCellM3.empty()) planet.freshwaterCellM3.resize(planet.marineCellM3.size());
        planet.freshwaterCellM3[cell] += volume;
        planet.freshwaterVolume += volume;
    }
}

// Remap the stored liquid after bed or inventory changes, then publish its
// exact wet cells and, optionally, the reference basin's tide integrals.
void settleSphereStandingWater(SpherePlanet& planet, bool calculateTides, bool publishGeometry = true,
                               core::Workers* workers = nullptr);
// Fast O(N) exact drawdown when marine water was only subtracted from already-wet ocean
// cells without uncovering any sill or draining detached marine pools. Returns false if
// full basin settling is required.
bool settleMarineDrawdownFast(SpherePlanet& planet, bool publishGeometry = false);
void publishSphereMarineGeometry(SpherePlanet& planet, bool calculateTides = true);

// The primary ocean and a detached salt basin each have their own head.
inline double marineLevelAt(const SpherePlanet& planet, size_t cell) {
    if (planet.surfaceWater <= 0.0) return DryWaterLevel;
    const double bed = planet.elevation[cell];
    if (planet.seaLevel > bed && (planet.oceanWet.empty() || planet.oceanWet[cell]))
        return planet.seaLevel;
    if (!planet.marinePoolLevel.empty() && planet.marinePoolLevel[cell] > bed)
        return planet.marinePoolLevel[cell];
    return DryWaterLevel;
}

inline bool marineWetAt(const SpherePlanet& planet, size_t cell) {
    return marineLevelAt(planet, cell) != DryWaterLevel;
}

inline double sphereExposedSurfaceAt(const SpherePlanet& planet, size_t cell) {
    const double fresh = planet.surfaceWater > 0.0 && !planet.freshwaterLevel.empty()
        ? planet.freshwaterLevel[cell] : DryWaterLevel;
    return std::max({double(planet.elevation[cell]), marineLevelAt(planet, cell), fresh});
}

// Standing liquid depth actually stored above the column (m). Published sea geometry may be stale.
inline double sphereSurfaceWaterDepth(const SpherePlanet& planet, size_t cell) {
    if (planet.surfaceWater <= 0.0) return 0.0;
    if (!planet.marineCellM3.empty()) {
        const double fresh = planet.freshwaterCellM3.empty() ? 0.0 : planet.freshwaterCellM3[cell];
        return (planet.marineCellM3[cell] + fresh) / planet.grid->area[cell];
    }
    const double fresh = planet.freshwaterLevel.empty() ? DryWaterLevel : planet.freshwaterLevel[cell];
    return std::max(0.0, std::max(fresh, marineLevelAt(planet, cell)) - planet.elevation[cell]);
}

// Lithology receives the pressure from the atmosphere and the water
// actually stored above the column. Published sea geometry may be stale.
inline double sphereSurfaceOverburden(const SpherePlanet& planet, size_t cell) {
    return planet.state.surfacePressurePa + physics::Gravity * physics::LiquidEquivalentDensity * sphereSurfaceWaterDepth(planet, cell);
}

// Keep only contributors from the sampled water body. Two nearby flooded
// cells can belong to different basins separated by a sill.
inline bool restrictMarineTriangle(const SpherePlanet& planet, double level, grid::TriangleSample& tri) {
    double weight = 0.0;
    for (size_t k = 0; k < tri.v.size(); ++k) {
        if (marineLevelAt(planet, size_t(tri.v[k])) != level) tri.w[k] = 0.0;
        weight += tri.w[k];
    }
    if (weight <= 0.0) return false;
    for (double& w : tri.w) w /= weight;
    return true;
}

} // namespace derivean::sim
