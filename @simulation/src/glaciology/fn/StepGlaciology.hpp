#pragma once

#include "glaciology/type/IceState.hpp"
#include "ocean/type/OceanState.hpp"

#include <cstdint>
#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::glaciology {

// Inputs & mutable state for one planetary glaciology step (strictly planet-free context).
struct GlaciologyContext {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;        // m, bedrock/sediment surface elevation
    std::span<const float> mantleTemp;       // K, optional mantle thermal anomaly per cell
    std::span<const float> geotherm;         // K/m, optional crustal geothermal gradient per cell
    std::span<const float> precipitation;    // m w.e./yr, optional spatial climate precipitation
    std::span<const float> temperature;      // K, optional spatial climate temperature (used when valid)
    ocean::OceanState& ocean;                // marineCellM3, oceanWet, seaLevel, surfaceWater
    std::span<double> freshwaterLevel{};     // m, optional mutable standing freshwater surface level
    std::span<double> freshwaterCellM3{};    // m^3, optional mutable per-cell standing freshwater volume
    double* freshwaterVolumeM3{nullptr};     // m^3, optional mutable non-marine liquid water stock
    IceState& ice;                           // spatially resolved ice thickness, GIA load, occupancy, flux
    double& iceSheetWaterM3;                 // m^3 liquid equivalent in global water ledger
    double co2Bar{};
    double oxygenBar{};
    double surfacePressurePa{};
    double surfaceKelvin{};
    double tropopauseKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    bool localSurface{false};
    int maxSiaCgIters{192};                  // Jacobi-PCG iteration budget for implicit SIA step
    double obliquityRad{0.4070205024184038}; // rad, orbital obliquity (Berger 1978 mean default)
    double eccentricity{0.0};                // orbital eccentricity e
    double precessionPhaseRad{0.0};          // rad, climatic precession longitude varpi
};

// Advances continental ice-sheet mass balance, conservative SIA flow, marine calving,
// exact (< 1e-12) water exchange with the liquid ocean, and viscoelastic GIA load relaxation.
// Returns net liquid-equivalent water transferred from ocean to continental ice sheets (m^3).
double stepGlaciology(GlaciologyContext& ctx, double dtYears, core::Workers* workers = nullptr);

// Clears spatial ice state and returns total stored ice-sheet water volume (m^3).
void clearIceState(IceState& ice, size_t cellCount);

} // namespace derivean::glaciology
