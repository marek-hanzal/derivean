#pragma once


#include "ocean/constant/SeaLevel.hpp"
#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::sim {

// Balance existing nonnegative volumes (m³) over a closed spherical terrain.
// The floor and resulting standing heads are in metres above PlanetRadius.
// Connected or receiving basins become marine when mixed with seawater.
// Dry cells use DryWaterLevel. Each field has one entry per grid cell.
void settleSphereWaterBasins(const grid::IcoGrid&, std::span<const double> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head,
                             core::Workers* workers = nullptr);

// Zero-copy float floor overload (matches SpherePlanet::elevation directly).
void settleSphereWaterBasins(const grid::IcoGrid&, std::span<const float> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head,
                             core::Workers* workers = nullptr);

} // namespace derivean::sim
