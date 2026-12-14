#pragma once
#include <cstdint>
#include <limits>

namespace derivean::simulation::graph {
inline constexpr auto noIndex = std::numeric_limits<std::uint32_t>::max();

enum class Origin : std::uint8_t { committed, intermediate, proposal, previous };
enum class Scope : std::uint8_t { point, volume, region, interval };
enum class Quantity : std::uint8_t {
    components,
    componentMass,
    internalEnergy,
    momentum,
    requestedMass,
    localCoordinate,
    intervalPosition,
    change,
    changes,
    context,
    decision,
    transferStocks,
    transferRequests,
    settlement,
    occupiedVolumes,
    componentLaws,
    thermodynamicStates,
    force,
    spatialPosition,
    materialFields,
    gravityField,
    gravitySample,
    gravityMechanics,
    radialIteration,
    matterView,
    refinementParameters,
    refinementPlan,
    refinementFluxBatch,
    refinementSettlement,
    layerAssignment,
    gravitationalEnergy,
    cancellation,
    motionLimits,
    motionStage,
    motionTrial
};
enum class Shape : std::uint8_t {
    mixture,
    component,
    scalar,
    vector,
    transfer,
    coordinate,
    position,
    location,
    locations,
    context,
    decision,
    stocks,
    settlement,
    occupiedVolumes,
    componentLaws,
    thermodynamicStates,
    materialFields,
    gravityField,
    gravitySample,
    gravityMechanics,
    radialIteration,
    matterView,
    refinementParameters,
    refinementPlan,
    refinementFluxBatch,
    refinementSettlement,
    layerAssignment,
    cancellation,
    motionLimits,
    motionStage,
    motionTrial
};
} // namespace derivean::simulation::graph
