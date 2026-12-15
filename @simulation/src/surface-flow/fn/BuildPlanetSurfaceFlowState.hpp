#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "surface-flow/schema/PlanetSurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::surfaceFlow {

struct PlanetSurfaceFlowAssembly {
    SurfaceFlowGraph graph{};
    SurfaceFlowState state{};
    bool hasMobileSurface = false;
};

// Extracts the outermost Voronoi shell of a planet into the abstract SurfaceFlowGraph + SurfaceFlowState
// using exclusively data-driven MaterialEquationOfState properties and degree-2 tidal potentials.
[[nodiscard]] std::expected<PlanetSurfaceFlowAssembly, std::string> buildPlanetSurfaceFlowAssembly(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    std::span<const double> tidalRadialCoefficientsPerSecondSquared, std::span<const thermodynamics::ComponentLaw> laws,
    const PlanetSurfaceFlowConfiguration& configuration);

// Conservatively transfers donor-cell species masses onto a receiver cell as exact matched pairs.
void transferSurfaceFlowSpeciesMassPair(world::MaterialFields& workingFields,
                                        const world::MaterialFields& initialFields, std::uint32_t donorCell,
                                        std::uint32_t receiverCell, double donorFraction) noexcept;

// Verifies global per-species mass conservation across planet surface flow within relativeTolerance.
[[nodiscard]] std::expected<void, std::string> verifySurfaceFlowSpeciesConservation(
    const world::MaterialFields& initialFields, const world::MaterialFields& workingFields, double relativeTolerance);

} // namespace derivean::simulation::surfaceFlow
