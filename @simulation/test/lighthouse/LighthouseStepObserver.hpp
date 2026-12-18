#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsResult.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

// Immutable view of a committed planetary step handed to passive Lighthouse observers strictly after the second
// thermal half-step completes. All physical references are const& so observation cannot mutate simulation state.
struct LighthouseStepObservation {
    std::uint64_t planetSeed = 0ULL;
    std::uint32_t mantleSubdivisionLevel = 0U;
    std::uint32_t surfaceSubdivisionLevel = 0U;
    std::uint32_t stepIndex = 0U;
    std::uint32_t totalSteps = 0U;
    double stepDurationMillionYears = 0.0;
    double elapsedAgeMillionYears = 0.0;
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid;
    const crustalSurface::SpeciesPropertyLookup& speciesLookup;
    const world::MaterialFields& fields;
    const std::vector<thermodynamics::ThermodynamicState>& states;
    const crustalSurface::CrustalSurfaceState& surfaceState;
    const crustalTectonics::CrustalTectonicsResult& tectonicsResult;
};

struct LighthouseStepObserver {
    virtual ~LighthouseStepObserver() = default;
    [[nodiscard]] virtual bool observeStep(const LighthouseStepObservation& observation) = 0;
};

} // namespace derivean::simulation::test
