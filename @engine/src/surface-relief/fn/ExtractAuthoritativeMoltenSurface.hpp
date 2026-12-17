#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::surfaceExplorer {

struct MantleColumnMoltenState {
    float availableLiquidDepthMeters = 0.0f;
    float liquidMassFraction = 0.0f;
    float solidusTemperatureKelvin = 0.0f;
    float liquidusTemperatureKelvin = 0.0f;
    float meltPercolationThreshold = 0.40f;
};

struct AuthoritativeMoltenSurfaceFields {
    std::vector<float> cellMobileFluidDepthMeters;
    std::vector<float> cellLiquidMassFractions;
    std::vector<float> cellSolidusTemperaturesKelvin;
    std::vector<float> cellLiquidusTemperaturesKelvin;
    std::vector<float> cellMeltPercolationThresholds;
    std::vector<std::uint8_t> cellHasNearbyMoltenFluid;
    bool hasAnyMoltenSurface = false;
};

[[nodiscard]] std::vector<MantleColumnMoltenState> evaluateMantleColumnMoltenStates(
    const planetRun::Snapshot& snapshot, std::span<const simulation::thermodynamics::ComponentLaw> componentLaws);

[[nodiscard]] AuthoritativeMoltenSurfaceFields extractAuthoritativeMoltenSurfaceFields(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const double> cellSurfaceTemperaturesKelvin,
    std::span<const MantleColumnMoltenState> mantleStates,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mapping,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup* speciesLookup);

} // namespace derivean::engine::surfaceExplorer
