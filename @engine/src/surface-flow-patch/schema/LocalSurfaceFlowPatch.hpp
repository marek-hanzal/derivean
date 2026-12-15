#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative local 3D surface-flow state anchored in world-space sphere coordinates around the player.
// Evolves via the exact same simulation::surfaceFlow::evolveSurfaceFlow solver used on the global Voronoi sphere.
struct LocalSurfaceFlowPatch {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t patchRevision = 0U;
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6.371e6;
    std::uint32_t gridSideCells = defaultLocalFlowGridSideCells;
    double cellSpacingMeters = defaultLocalFlowCellSpacingMeters;
    double edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    double shoreHeadingAngleRadians = 0.0;
    double openSeaTemperatureKelvin = 0.0;
    double shoreCrustTemperatureKelvin = 0.0;
    double surfaceLiquidFractionAtCenter = 0.0;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double localElapsedSeconds = 0.0;
    bool hasActiveMobileFlow = false;

    std::vector<double> cellBaseElevationsMeters;
    std::vector<double> cellInitialBedsMeters;
    std::vector<float> cellIronFractions;
    std::vector<std::uint8_t> cellOpenBoundaryMask;

    simulation::surfaceFlow::SurfaceFlowGraph graph{};
    simulation::surfaceFlow::SurfaceFlowState state{};
    simulation::surfaceFlow::SurfaceFlowWorkspace workspace{};
    simulation::surfaceFlow::SurfaceFlowConfiguration solverConfiguration{};
    std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> snapshot{};
};

} // namespace derivean::engine::surfaceFlowPatch
