#pragma once

#include <cstdint>

namespace derivean::simulation::graph {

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
    materialFields,
    gravityField,
    gravityMechanics,
    thermalLedger,
    radialLedger,
    tectonicsLedger,
    tectonicSurfaceState,
    planetaryMorphologyMemory,
    crustalSurfaceState,
    surfaceFlowLedger,
    cancellation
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
    gravityMechanics,
    thermalLedger,
    radialLedger,
    tectonicsLedger,
    tectonicSurfaceState,
    planetaryMorphologyMemory,
    crustalSurfaceState,
    surfaceFlowLedger,
    cancellation
};

} // namespace derivean::simulation::graph
