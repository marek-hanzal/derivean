#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowBaseOverlayCache.hpp"
#include "surface-flow-patch/schema/NeighborhoodSnapshotGatherTable.hpp"
#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-flow-patch/schema/QuiescentAmbientOceanReference.hpp"
#include "surface-flow-patch/schema/TileBorderAmbientWaveState.hpp"
#include "surface-flow-patch/schema/TileCoriolisRotationCache.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative local 3D surface-flow tile anchored in fixed world-space sphere coordinates.
// Evolves strictly via simulation::surfaceFlow::evolveSurfaceFlow under real gravity, viscosity,
// topography, substrate conduction, radiation, Coriolis acceleration, Boussinesq baroclinic buoyancy,
// upwind momentum advection, Flather open-boundary radiation, and Moon + Sun degree-2 tidal forcing.
struct LocalSurfaceFlowPatch {
    WorldSurfaceFlowTileKey tileKey{};
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t patchRevision = 0U;
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 0.0;
    std::uint32_t gridSideCells = defaultLocalFlowGridSideCells;
    double cellSpacingMeters = defaultLocalFlowCellSpacingMeters;
    double edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    double maximumLiquidFractionInPatch = 0.0;
    double meanAvailableLiquidDepthMeters = 0.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double greenhouseBlanketingFactor = 1.0;
    std::optional<simulation::astronomy::PlanetaryOrbitConfiguration> orbitConfiguration;
    double localElapsedSeconds = 0.0;
    std::uint64_t completedCanonicalSubsteps = 0U;
    simulation::time::SimulationClock lastSimulationClock{};
    bool enableAstronomicalForcing = true;
    bool enableOpenBoundaryOceanWaves = true;
    bool initializedWithAmbientOceanWaves = false;
    surfaceExplorer::SurfaceFlowFluidKind fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    bool hasActiveMobileFlow = false;
    bool hasActiveNeighborhoodFlow = false;
    bool neighborhoodFluidProbeCompleted = false;
    bool usesCubeFaceLattice = false;
    bool hasExternalPhysicalInput = false;
    std::uint32_t wetCellCount = 0U;
    // Bitmask of explicitly impermeable cardinal borders (bit 0 = West, 1 = East, 2 = North, 3 = South).
    std::uint8_t impermeableBorderMask = 0U;
    std::uint64_t lastCommittedStateDigest = 0U;

    QuiescentAmbientOceanReference quiescentAmbientReference{};
    PatchOceanWaveForcingState oceanWaveForcing{};
    TileBorderAmbientWaveState initialBorderAmbientWaveState{};

    std::vector<double> cellBaseElevationsMeters;
    std::vector<double> cellAvailableLiquidDepthsMeters;
    std::vector<double> cellInitialBedsMeters;
    std::vector<double> cellThermalExpansivitiesPerKelvin;
    std::vector<double> cellBoundaryOpenFaceLengthsMeters;
    std::vector<double> cellSkinTemperaturesKelvin;
    std::vector<glm::dvec3> cellDirectionsUnit;
    std::vector<glm::dvec3> cellInitialGlobalTangentVelocitiesMetersPerSecond;
    std::vector<float> cellIronFractions;
    std::vector<glm::vec3> cellBaseMatteAlbedosRgb;
    std::vector<float> cellInitialSkinTemperaturesKelvin;
    std::vector<float> cellInitialBulkTemperaturesKelvin;
    std::vector<std::uint8_t> cellOpenBoundaryMask;
    std::vector<double> cellSubmergedAbyssalDepthsMeters;
    std::vector<float> cellBreakingFoamFraction;

    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph{};
    simulation::surfaceFlow::SurfaceFlowState state{};
    simulation::surfaceFlow::SurfaceFlowConfiguration solverConfiguration{};
    simulation::surfaceFlow::SurfaceFlowLedger cumulativeLedger{};
    LocalSurfaceFlowBaseOverlayCache neighborhoodBaseOverlay{};
    NeighborhoodSnapshotGatherTable neighborhoodGatherTable{};
    TileCoriolisRotationCache coriolisRotationCache{};
    std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> snapshot{};
};

} // namespace derivean::engine::surfaceFlowPatch
