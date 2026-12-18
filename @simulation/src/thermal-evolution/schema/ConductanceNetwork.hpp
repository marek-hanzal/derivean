#pragma once

#include "thermal-evolution/schema/ConductanceEdge.hpp"
#include "thermal-evolution/schema/MagmaOceanRadialInterface.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::thermalEvolution {

// Canonical undirected conductance graph plus compressed-sparse-row adjacency for deterministic linear solves.
struct ConductanceNetwork {
    std::size_t cellCount = 0U;
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t columnCount = 0U;
    std::uint32_t radialLayerCount = 0U;
    std::vector<ConductanceEdge> edges;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<double> neighborConductancesWattsPerKelvin;
    std::vector<double> diagonalConductanceSumsWattsPerKelvin;
    // Optional direct-indexed [columnIndex * radialLayerCount + upperLayerIndex] radial turbulent magma-ocean
    // convective interfaces (empty whenever magma-ocean convective transport is disabled).
    std::vector<MagmaOceanRadialInterface> magmaOceanRadialInterfaces;
};

} // namespace derivean::simulation::thermalEvolution
