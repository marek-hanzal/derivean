#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/schema/CellThermalProperties.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Harmonic series thermal conductance across a shared face between two cells:
//   G = A / (d_1 / k_1 + d_2 / k_2) = (A * k_1 * k_2) / (d_1 * k_2 + d_2 * k_1) [W/K].
[[nodiscard]] double computePairConductanceWattsPerKelvin(double faceAreaSquareMeters, double firstDistanceMeters,
                                                          double firstConductivityWattsPerMeterKelvin,
                                                          double secondDistanceMeters,
                                                          double secondConductivityWattsPerMeterKelvin) noexcept;

// Constructs the canonical undirected thermal conductance network and CSR adjacency directly
// from frozen Voronoi-column MaterialFields geometry, per-cell effective thermal conductivities,
// and optional per-column continental tectosphere thermal-blanketing resistance thicknesses [m].
[[nodiscard]] std::expected<ConductanceNetwork, std::string> buildConductanceNetwork(
    const world::MaterialFields& fields, std::span<const CellThermalProperties> cellProperties,
    core::WorkQueue* workQueue = nullptr, std::span<const double> columnContinentalBlanketingResistanceMeters = {});

} // namespace derivean::simulation::thermalEvolution
