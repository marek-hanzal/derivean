#pragma once

#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "history/service/ScratchArena.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct FluxCorrectedAdvectionStepMetrics {
    double volumeConservationRelativeError = 0.0;
    std::uint32_t donorSafetyScaleActivationCount = 0U;
};

struct LayerAdvectionScratch {
    StratigraphyLayerSnapshot snapshot;
    std::vector<StratigraphyChunkInventory> chunkInventories;
    std::vector<double> priorThicknessDoubleMeters;
    std::vector<double> lowOrderThicknessMeters;
    std::vector<double> lowOrderOutflowVolumesCubicMeters;
    std::vector<double> stageOneThicknessMeters;
    std::vector<double> stageTwoThicknessMeters;
    std::vector<double> gradientEastPerMeter;
    std::vector<double> gradientNorthPerMeter;
    std::vector<double> lowOrderEdgeVolumesCubicMeters;
    std::vector<double> stageEdgeVolumesCubicMeters;
    std::vector<double> highOrderAccumulatedEdgeVolumesCubicMeters;
    std::vector<double> antidiffusiveEdgeVolumesCubicMeters;
    std::vector<double> positiveLimitRatios;
    std::vector<double> negativeLimitRatios;
    std::vector<double> donorOutflowLimitRatios;
    std::vector<double> acceptedEdgeVolumesCubicMeters;
    std::vector<double> donorOutflowScales;
    std::vector<double> scaledOutflowVolumesCubicMeters;
    std::vector<double> chunkBeforeVolumesCubicMeters;
    std::vector<double> chunkAfterVolumesCubicMeters;
    std::vector<std::uint32_t> chunkSafetyScaleActivations;
    std::vector<std::uint32_t> chunkActiveSpeciesMasks;
    std::vector<double> approvedTotalEdgeVolumesCubicMeters;
    std::vector<double> approvedNewTotalThicknessMeters;
    std::vector<double> speciesPriorThicknessMeters;
    std::vector<double> speciesLowOrderThicknessMeters;
    std::vector<double> speciesLowOrderOutflowVolumesCubicMeters;
    std::vector<double> speciesPositiveLimitRatios;
    std::vector<double> speciesNegativeLimitRatios;
    std::vector<double> speciesDonorOutflowLimitRatios;
    std::vector<double> speciesLowOrderEdgeVolumesCubicMeters;
    std::vector<double> speciesHighOrderEdgeVolumesCubicMeters;
    std::vector<double> speciesAntidiffusiveEdgeVolumesCubicMeters;
    std::vector<double> jointEdgeLimiterRatios;
    std::vector<double> priorLayerDensitiesKilogramsPerCubicMeter;
    std::vector<double> provenanceDonorOutflowMassesKilograms;
    std::vector<ProvenanceIncomingCellFlux> provenanceIncomingFluxes;
    history::ScratchArena provenanceScratchArena{};
};

// Conservatively advects a single crustal stratigraphic layer on the spherical Voronoi mesh using 3-stage
// strong-stability-preserving Runge-Kutta (Shu & Osher 1988) with 4th-order parallel-transported finite-volume edge
// fluxes limited strictly by Zalesak (1979) Eq. 14-17 multidimensional Flux-Corrected Transport bounds.
[[nodiscard]] FluxCorrectedAdvectionStepMetrics advectLayerFluxCorrectedTransport(
    const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup, std::uint32_t cellCount,
    std::size_t edgeCount, std::uint32_t layerIndex, CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
    core::WorkQueue* workQueue = nullptr);

// Conservatively advects a non-negative extensive scalar thickness field [m] (such as conserved depleted harzburgite
// mantle keel thickness) on the spherical Voronoi mesh using the identical 3-stage SSP-RK3 + 4th-order Zalesak (1979)
// FCT operator with < 1e-13 volume conservation and exact 1T == NT bitwise parity.
[[nodiscard]] FluxCorrectedAdvectionStepMetrics advectExtensiveScalarFluxCorrectedTransport(
    const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount, std::size_t edgeCount,
    std::vector<float>& scalarThicknessMetersInOut, LayerAdvectionScratch& scratch,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
