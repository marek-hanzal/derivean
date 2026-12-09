#pragma once

#include "edge-crack-tension/schema/RestrainedTensileEdgeCrackResponse.hpp"
#include "edge-crack-tension/schema/TensileEdgeCrackResponse.hpp"
#include "edge-crack-tension/schema/TensileEdgeCrackSpecimen.hpp"

namespace derivean::simulation::edgeCrackTension {

[[nodiscard]] std::optional<double> measureTensileEdgeCrackComplianceMetersPerNewton(
    double frontWidthMeters, double planeStrainModulusPascals, double depthFraction) noexcept;

// Evaluate the open edge under a held axial force, growing at most to the geometry fit limit.
[[nodiscard]] std::optional<TensileEdgeCrackResponse> evaluateTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double axialForceNewtons) noexcept;

// Keep the actuator separation corresponding to the uncracked frame and allow the crack to relax its load.
[[nodiscard]] std::optional<RestrainedTensileEdgeCrackResponse> evaluateRestrainedTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double uncrackedAxialForceNewtons,
    double uncrackedFrameComplianceMetersPerNewton) noexcept;

} // namespace derivean::simulation::edgeCrackTension
