#include "surface-flow-patch/fn/PopulateLocalSurfaceFlowPatchCells.hpp"

namespace derivean::engine::surfaceFlowPatch {

void resetPatchToInactive(LocalSurfaceFlowPatch& patch) noexcept {
    patch.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    patch.hasActiveMobileFlow = false;
    patch.hasActiveNeighborhoodFlow = false;
    patch.neighborhoodFluidProbeCompleted = false;
    patch.usesCubeFaceLattice = false;
    patch.hasExternalPhysicalInput = false;
    patch.initializedWithAmbientOceanWaves = false;
    patch.wetCellCount = 0U;
    patch.lastCommittedStateDigest = 0U;
    patch.quiescentAmbientReference = {};
    patch.oceanWaveForcing = {};
    patch.initialBorderAmbientWaveState = {};
    patch.maximumLiquidFractionInPatch = 0.0;
    patch.meanAvailableLiquidDepthMeters = 0.0;
    patch.surfaceGravityMetersPerSecondSquared = 0.0;
    patch.greenhouseBlanketingFactor = 1.0;
    patch.orbitConfiguration.reset();
    patch.cellBaseElevationsMeters.clear();
    patch.cellAvailableLiquidDepthsMeters.clear();
    patch.cellInitialBedsMeters.clear();
    patch.cellThermalExpansivitiesPerKelvin.clear();
    patch.cellBoundaryOpenFaceLengthsMeters.clear();
    patch.cellSkinTemperaturesKelvin.clear();
    patch.cellDirectionsUnit.clear();
    patch.cellInitialGlobalTangentVelocitiesMetersPerSecond.clear();
    patch.cellIronFractions.clear();
    patch.cellBaseMatteAlbedosRgb.clear();
    patch.cellInitialSkinTemperaturesKelvin.clear();
    patch.cellInitialBulkTemperaturesKelvin.clear();
    patch.cellOpenBoundaryMask.clear();
    patch.cellSubmergedAbyssalDepthsMeters.clear();
    patch.cellBreakingFoamFraction.clear();
    patch.state = {};
    patch.cumulativeLedger = {};
    patch.neighborhoodBaseOverlay = {};
    patch.neighborhoodGatherTable = {};
    patch.coriolisRotationCache = {};
    patch.snapshot.reset();
}

} // namespace derivean::engine::surfaceFlowPatch
