#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnStratigraphy {

namespace detail {
template <bool IsConst> struct StratigraphicLayerAdvectionPointers;
using StratigraphicLayerAdvectionReadPointers = StratigraphicLayerAdvectionPointers<true>;
using StratigraphicLayerAdvectionWritePointers = StratigraphicLayerAdvectionPointers<false>;
} // namespace detail

// Single conservative upwind neighbor contribution into a receiver column across one Voronoi edge.
struct IncomingAdvectedStackContribution {
    std::uint32_t donorColumnIndex = 0U;
    double areaRatioDonorToReceiver = 1.0;
    double basaltFractionOfDonor = 0.0;
    double felsicFractionOfDonor = 0.0;
    double ironFractionOfDonor = 0.0;
    double volatileAndCarbonateFractionOfDonor = 0.0;
    bool accreteOntoTopAsOffscrapedVeneer = false;
};

// Self-retention fractions and convergent-edge subduction recycling fraction for a column's pre-commit stack.
struct SelfRetentionAdvectionFractions {
    double retainedBasaltFraction = 1.0;
    double retainedFelsicFraction = 1.0;
    double retainedIronFraction = 1.0;
    double retainedVolatileAndCarbonateFraction = 1.0;
    double subductedCarbonateAndFluidFraction = 0.0;
};

// Exact conserved local carbonate CO2, evaporite salt, pore fluid, and dissolved pore solute areal densities recycled
// by convergent-edge subduction on this column [kg/m^2].
struct ColumnAdvectionStratigraphyOutput {
    double subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double subductedEvaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double subductedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
};

// Prepares ping-pong stratigraphy storage matching active's columnCount and exact layer count without freeing memory
// (parking surplus layers in spareLayers when switching to a shallower planet on the same thread).
void preparePingPongStratigraphyBuffers(const ColumnStratigraphyState& active, ColumnStratigraphyState& pingPong,
                                        std::vector<StratigraphicHorizonLayer>& spareLayers);

// O(1) ping-pong swap of activeUnitCount and horizon layers between authoritative state and pre-commit snapshot while
// preserving erosionHiatusPending and exposedSurface in place on active.
void swapActiveStratigraphyLayersWithPingPong(ColumnStratigraphyState& active,
                                              ColumnStratigraphyState& pingPong) noexcept;

// Copies only active horizons for an unmutated column from snapshot into destination and clears any stale slots above.
void copyUnmutatedColumnStratigraphyFromSnapshot(const ColumnStratigraphyState& snapshot,
                                                 ColumnStratigraphyState& destination,
                                                 std::size_t columnIndex) noexcept;

// Chunk-hoisted pointer variant avoiding per-column layer vector indirection during advection commits.
void copyUnmutatedColumnStratigraphyWithPointers(
    const ColumnStratigraphyState& snapshot, const detail::StratigraphicLayerAdvectionReadPointers* snapshotLayers,
    std::uint32_t snapshotLayerCount, ColumnStratigraphyState& destination,
    const detail::StratigraphicLayerAdvectionWritePointers* destinationLayers, std::uint32_t destinationLayerCount,
    std::size_t columnIndex) noexcept;

// Prepares reusable snapshot storage capacity for active layers without shrinking existing layer buffers.
void prepareActiveStratigraphySnapshotCapacity(const ColumnStratigraphyState& source,
                                               ColumnStratigraphyState& destination);

// Copies active horizon layers contiguously for columns in [beginColumnIndex, endColumnIndex).
void copyActiveStratigraphySnapshotRange(const ColumnStratigraphyState& source, ColumnStratigraphyState& destination,
                                         std::size_t beginColumnIndex, std::size_t endColumnIndex) noexcept;

// Copies only active horizon units into a reusable workspace snapshot without reallocating existing layer capacities.
void copyActiveStratigraphySnapshot(const ColumnStratigraphyState& source, ColumnStratigraphyState& destination);

// Applies exact mass-conserving layered horizontal plate advection, offscraped accretionary wedge emplacement, and
// local subduction volatile/carbonate recycling for one receiver column from an immutable pre-commit snapshot.
[[nodiscard]] ColumnAdvectionStratigraphyOutput applyConservativeStratigraphyAdvectionForColumn(
    ColumnStratigraphyState& destination, const ColumnStratigraphyState& snapshot, std::size_t columnIndex,
    const SelfRetentionAdvectionFractions& selfRetention,
    std::span<const IncomingAdvectedStackContribution> incomingContributions) noexcept;

// Chunk-hoisted pointer variant eliminating per-column layer pointer table reconstruction inside advection loops.
[[nodiscard]] ColumnAdvectionStratigraphyOutput applyConservativeStratigraphyAdvectionForColumnWithPointers(
    ColumnStratigraphyState& destination, const detail::StratigraphicLayerAdvectionWritePointers* destinationLayers,
    std::uint32_t destinationLayerCount, const ColumnStratigraphyState& snapshot,
    const detail::StratigraphicLayerAdvectionReadPointers* snapshotLayers, std::uint32_t snapshotLayerCount,
    std::size_t columnIndex, const SelfRetentionAdvectionFractions& selfRetention,
    std::span<const IncomingAdvectedStackContribution> incomingContributions) noexcept;

// Imprints committed tectonic brittle damage and lithospheric fabric orientation across a column's horizons,
// evaluating atan2 strike lazily only when coherence increases on an active horizon.
void imprintTectonicDamageAndFabricOnColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                        double columnBrittleDamage, double columnLithosphereFabric,
                                                        double plateVelocityEastMetersPerSecond,
                                                        double plateVelocityNorthMetersPerSecond) noexcept;

} // namespace derivean::simulation::columnStratigraphy
