#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/PointProperties.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::simulation::hydrostatic::binding {
[[nodiscard]] std::string shellLocation(const RadialShell& shell);

// Source kilograms are the full shell in S06 and the actual tetrahedron after S07 relaxation.
// Each projection supplies the corresponding mass share and prescribed stored joules.
[[nodiscard]] std::string compareRecoveredPoint(const world::MaterialFields& fields,
                                                const world::PointProperties& properties,
                                                const thermodynamics::ThermodynamicState& actual,
                                                std::span<const world::ComponentMass> sourceComponents,
                                                const thermodynamics::ThermodynamicState& expected, double share,
                                                double expectedEnergyJoules);

// Recovery has already finished without access to the profile. Compare only after that independent solve.
[[nodiscard]] std::expected<void, std::string> verifyProjection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> recovered,
    std::span<const std::size_t> layerByPoint, const RadialInput& input, const RadialSolution& solution);
} // namespace derivean::simulation::hydrostatic::binding
