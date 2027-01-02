#pragma once

#include "planet-tour-verifier/schema/PlanetTourConfiguration.hpp"
#include "planet-tour-verifier/schema/PlanetTourVerificationReport.hpp"

#include <expected>
#include <string>

namespace derivean::application::planetTour {

// Runs the complete deterministic 10-stop Seed 42 Planet Tour verifier: GPU validation capture, HDR zero-NaN/Inf
// readback across Scene/TAA/Bloom buffers, Jolt WALK/jump/walk fall-through probes, and 5x2 contact-sheet PNG export.
[[nodiscard]] std::expected<PlanetTourVerificationReport, std::string> runPlanetTourVerification(
    const PlanetTourConfiguration& configuration);

} // namespace derivean::application::planetTour
