#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::grid { struct IcoGrid; }

namespace derivean::glaciology {

inline constexpr uint8_t WetKindDry = 0u;
inline constexpr uint8_t WetKindMarine = 1u;
inline constexpr uint8_t WetKindFreshwater = 2u;

struct FreshwaterLakeScratch {
    std::vector<double> cellInRate;
    std::vector<uint8_t> visited;
    std::vector<uint8_t> inBasin;
    std::vector<size_t> queue;
    std::vector<size_t> basin;
    std::vector<size_t> touched;
};

// Returns true iff at least one cell is classified as inland standing freshwater.
bool hasFreshwaterCells(std::span<const uint8_t> wetKind) noexcept;

// Computes per-cell coupled lake storage capacity A_eff / IceToWaterRatio (m^2) for closed
// freshwater lakes receiving glacier calving, returning the max head-gap closure rate (1/yr).
// Open lakes already at a bare-dry overflow sill keep lakeCapM2 == 0 (fixed Dirichlet head).
double prepareFreshwaterLakeCoupling(const grid::IcoGrid& grid,
                                     std::span<const float> bedElevationM,
                                     std::span<const uint8_t> wetKind,
                                     std::span<const double> hState,
                                     std::span<const double> waterSurfaceM,
                                     std::span<const double> edgeCalvingM2Yr,
                                     std::span<const double> edgeRateM3Yr,
                                     std::span<double> lakeCapM2,
                                     FreshwaterLakeScratch& sc);

// Advances freshwater lake water surface heads from wsIn to wsOut using accepted per-cell
// calved ice volumes, accounting for connected lake area, closed terraces, and spill sills.
void advanceFreshwaterLakeHeads(const grid::IcoGrid& grid,
                                std::span<const float> bedElevationM,
                                std::span<const uint8_t> wetKind,
                                std::span<const double> hState,
                                std::span<const double> wsIn,
                                std::span<const double> calvedByCellM3,
                                std::span<double> wsOut,
                                FreshwaterLakeScratch& sc);

// Returns the lowest bare-dry overflow sill elevation (m) around `basin` below `headLimit`, or +inf.
double lowestBareDrySpillSill(const grid::IcoGrid& grid,
                              std::span<const float> bedElevationM,
                              std::span<const uint8_t> wetKind,
                              std::span<const double> hState,
                              std::span<const double> waterSurfaceM,
                              std::span<const uint8_t> inBasin,
                              const std::vector<size_t>& basin,
                              double headLimit);

} // namespace derivean::glaciology
