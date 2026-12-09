#pragma once

#include "edge-crack-tension/schema/TensileEdgeCrackResponse.hpp"
#include "edge-crack-tension/schema/TensileEdgeCrackSpecimen.hpp"

namespace derivean::simulation::edgeCrackTension {

// Evaluate the open edge under a held axial force, growing at most to the geometry fit limit.
[[nodiscard]] std::optional<TensileEdgeCrackResponse> evaluateTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double axialForceNewtons) noexcept;

} // namespace derivean::simulation::edgeCrackTension
