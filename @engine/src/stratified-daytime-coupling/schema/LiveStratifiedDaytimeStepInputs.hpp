#pragma once

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Complete physical inputs for advancing one live DayTime multi-hazard coupled step over resident
// StratifiedMatterVolumeTile instances and an optional overlapping LocalSurfaceFlowPatch.
struct LiveStratifiedDaytimeStepInputs {
    const surfaceExplorer::SurfaceRelief* relief = nullptr;
    glm::dvec3 observerDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double stepDeltaSeconds = 0.0;
    surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch = nullptr;
    const surfaceBolides::LiveBolideCraterLedger* liveBolideCraterLedger = nullptr;
    const seismicMechanics::LiveSeismicSystem* liveSeismicSystem = nullptr;
    bool ensureNearFieldTiles = true;
    bool advanceSurfaceFlowHydrodynamics = false;
    std::uint32_t surfaceFlowSubstepCount = 1U;
    std::optional<double> overridePrecipitationFluxMetersPerSecond{};
    std::optional<glm::dvec2> overrideWindVelocityEastNorthMetersPerSecond{};
    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
