#pragma once

#include "history/service/PagedHistoryChannel.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Exact conservative per-substep fluxes across one shared inter-tile seam (signed positive from firstTile to
// secondTile). Applying (+flux) to secondTile and (-flux) to firstTile guarantees bitwise zero net seam residual.
struct SurfaceFlowSeamFluxRecord {
    std::uint64_t canonicalSubstepIndex = 0U;
    std::vector<double> edgeVolumeFluxesCubicMeters;
    std::vector<double> edgeMassFluxesKilograms;
    std::vector<double> edgeBulkEnthalpyFluxesJoules;
    std::vector<double> edgeSkinEnthalpyFluxesJoules;

    [[nodiscard]] bool operator==(const SurfaceFlowSeamFluxRecord&) const = default;
};

using SurfaceFlowSeamFluxHistoryChannel =
    simulation::history::PagedHistoryChannel<SurfaceFlowSeamFluxRecord, surfaceFlowSeamHistoryRecordsPerPage>;

enum class SeamFluxLookupStatus : std::uint8_t {
    NoExpectedFlux = 0U,
    ExplicitZeroFlux = 1U,
    AvailableFlux = 2U,
    PendingFlux = 3U,
    CoverageError = 4U,
};

struct SeamFluxLookupResult {
    SeamFluxLookupStatus status = SeamFluxLookupStatus::NoExpectedFlux;
    const SurfaceFlowSeamFluxRecord* record = nullptr;
    std::string errorMessage{};
};

} // namespace derivean::engine::surfaceFlowPatch
