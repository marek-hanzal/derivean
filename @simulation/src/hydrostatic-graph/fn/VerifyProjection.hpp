#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/PointProperties.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::simulation::hydrostatic::binding {
[[nodiscard]] std::string shellLocation(const RadialShell& shell);

// The source state is evaluated with shell kilograms at the local pressure. Its mass share
// fixes component and phase amounts. Each projection supplies its own rule for the stored joules.
[[nodiscard]] std::string compareRecoveredPoint(const world::MaterialFields& fields,
                                                const world::PointProperties& properties,
                                                const thermodynamics::ThermodynamicState& actual,
                                                const RadialShell& shell,
                                                const thermodynamics::ThermodynamicState& expected, double share,
                                                double expectedEnergyJoules);

// Recovery has already finished without access to the profile. Compare only after that independent solve.
[[nodiscard]] std::expected<void, std::string> verifyProjection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> recovered,
    std::span<const std::size_t> layerByPoint, const RadialInput& input, const RadialSolution& solution);
} // namespace derivean::simulation::hydrostatic::binding
