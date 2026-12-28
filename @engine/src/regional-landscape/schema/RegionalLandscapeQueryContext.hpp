#pragma once

#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "regional-landscape/schema/MesoscaleFocusDomain.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::regionalLandscape {

// Non-owning per-query view passed at sample time so RegionalLandscapeCache never stores back-pointers or strong
// ownership cycles to PlanetarySurfaceRelief or SurfaceProcessReliefFields.
struct RegionalLandscapeQueryContext {
    const surfaceExplorer::SurfaceProcessReliefFields* processFields = nullptr;
    const surfaceExplorer::SurfaceHydrosphereReliefFields* hydrosphere = nullptr;
    std::span<const float> cellPlasticDamages{};
    std::span<const float> cellLiquidMassFractions{};
    bool hasAuthoritativeSurfaceWater = false;
    double filterWidthMeters = 0.0;
    double mesoscaleFilterWidthMeters = -1.0;
    core::WorkQueue* workQueue = nullptr;
    MesoscaleFocusDomain mesoscaleFocusDomain{};
    std::span<const brittleDiscontinuity::ShearDiscontinuityPlane> explicitDiscontinuityPlanes{};
    bool enableMesoscaleStratifiedRefinement = true;
};

} // namespace derivean::engine::regionalLandscape
