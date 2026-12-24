#pragma once

#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-flow-patch/schema/TileBorderAmbientWaveState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <map>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Compact lossless cold-storage archive of an evolved canonical world surface-flow tile evicted from the
// hot solver cache. Preserves every bit of dynamic fluid, crust, thermal, flux, clock, and ledger state.
struct ArchivedSurfaceFlowTileState {
    WorldSurfaceFlowTileKey tileKey{};
    std::uint32_t gridSideCells = 0U;
    double localElapsedSeconds = 0.0;
    std::uint64_t completedCanonicalSubsteps = 0U;
    simulation::time::SimulationClock lastSimulationClock{};
    bool enableAstronomicalForcing = true;
    bool enableOpenBoundaryOceanWaves = true;
    bool initializedWithAmbientOceanWaves = false;
    surfaceExplorer::SurfaceFlowFluidKind fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    std::uint8_t impermeableBorderMask = 0U;
    std::uint64_t lastAccessSequence = 0U;
    PatchOceanWaveForcingState oceanWaveForcing{};
    TileBorderAmbientWaveState initialBorderAmbientWaveState{};
    simulation::surfaceFlow::SurfaceFlowLedger cumulativeLedger{};

    std::vector<double> cellBedElevationsMeters;
    std::vector<double> cellMobileDepthsMeters;
    std::vector<double> cellAccretedBedThicknessesMeters;
    std::vector<double> cellTemperaturesKelvin;
    std::vector<double> cellSkinTemperaturesKelvin;
    std::vector<double> cellDensitiesKilogramsPerCubicMeter;
    std::vector<double> cellLiquidMassFractions;
    std::vector<float> cellIronFractions;
    std::vector<glm::vec3> cellBaseMatteAlbedosRgb;
    std::vector<float> cellInitialSkinTemperaturesKelvin;
    std::vector<float> cellInitialBulkTemperaturesKelvin;
    std::vector<double> cellSubmergedAbyssalDepthsMeters;
    std::vector<float> cellBreakingFoamFraction;
    std::vector<double> edgeUnitDischargesSquareMetersPerSecond;
    std::map<WorldSurfaceFlowSeamKey, std::uint64_t> seamLastPhysicallyAppliedSubsteps{};
};

} // namespace derivean::engine::surfaceFlowPatch
