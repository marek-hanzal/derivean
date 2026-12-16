#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct VolcanicVentDistribution {
    std::vector<std::uint32_t> ventCells;
    std::vector<double> ventWeights;
    bool isLinearFissure = false;
};

[[nodiscard]] double computeFourthPowerValue(double value) noexcept;

// Radiatively cools an exposed lava layer of given thickness toward ambient Stefan skin temperature.
[[nodiscard]] double coolLavaTemperatureRadiatively(double initialTemperatureKelvin, double ambientTemperatureKelvin,
                                                    double thicknessMeters, double densityKilogramsPerCubicMeter,
                                                    double specificHeatJoulesPerKilogramKelvin, double emissivity,
                                                    double exposedCrustFraction, double durationSeconds) noexcept;

// Selects volcanic vent cells strictly from the continuous 2D horizontal strain-rate tensor on L_surface:
// extensional opening allocates magma linearly along the tensile fracture strike line (fissure vent),
// while neutral/compressive regimes focus onto the weakest damaged conduit cell (zero FaultRegime branching).
[[nodiscard]] VolcanicVentDistribution selectContinuousTensorVentCells(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    std::span<const std::uint32_t> childCells, const CrustalSurfaceState& state);

// Condenses exsolved volcanic volatiles conservatively onto cool vent apron cells in Surface Cap.
void condenseVolcanicVolatileApron(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquared,
                                   const VolcanicVentDistribution& vent,
                                   const crustalTectonics::VolcanicColumnEruptionRecord& record,
                                   CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
