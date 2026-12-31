#pragma once

#include "planet-persistence/schema/PlanetArchiveSummary.hpp"
#include "planet-persistence/schema/PlanetGenerationRequest.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::planetPersistence {

struct PlanetGenerationReport {
    PlanetArchiveSummary archiveSummary{};
    double generationDurationSeconds = 0.0;
};

// Executes deterministic headless planetary evolution using the exact same PlanetModel and core::WorkQueue
// pipeline as the live desktop game, streaming periodic zstd checkpoints and the final state into one
// immutable `.drvplanet` archive.
[[nodiscard]] std::expected<PlanetGenerationReport, std::string> generatePlanetArchive(
    const PlanetGenerationRequest& request, std::stop_token cancellation = {});

} // namespace derivean::engine::planetPersistence
