#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <compare>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Exact conservative per-substep fluxes across one shared inter-tile seam (signed positive from firstTile to
// secondTile). Applying (+flux) to secondTile and (-flux) to firstTile guarantees bitwise zero net seam residual.
// When isExplicitZero is true and edgeSlotCount > 0, all four flux arrays are identically zero with zero heap vectors.
struct SurfaceFlowSeamFluxRecord {
    std::uint64_t canonicalSubstepIndex = 0U;
    std::uint32_t edgeSlotCount = 0U;
    bool isExplicitZero = false;
    std::vector<double> edgeVolumeFluxesCubicMeters;
    std::vector<double> edgeMassFluxesKilograms;
    std::vector<double> edgeBulkEnthalpyFluxesJoules;
    std::vector<double> edgeSkinEnthalpyFluxesJoules;

    [[nodiscard]] bool operator==(const SurfaceFlowSeamFluxRecord&) const = default;
};

// Zero-copy read view into one canonical substep of a compact SurfaceFlowSeamFluxHistory page.
struct SurfaceFlowSeamFluxView {
    std::uint64_t canonicalSubstepIndex = 0U;
    std::uint32_t edgeSlotCount = 0U;
    bool isExplicitZero = false;
    std::span<const double> edgeVolumeFluxesCubicMeters{};
    std::span<const double> edgeMassFluxesKilograms{};
    std::span<const double> edgeBulkEnthalpyFluxesJoules{};
    std::span<const double> edgeSkinEnthalpyFluxesJoules{};

    [[nodiscard]] bool valid() const noexcept {
        return canonicalSubstepIndex > 0U && edgeSlotCount > 0U &&
               (isExplicitZero || (edgeVolumeFluxesCubicMeters.size() == edgeSlotCount &&
                                   edgeMassFluxesKilograms.size() == edgeSlotCount &&
                                   edgeBulkEnthalpyFluxesJoules.size() == edgeSlotCount &&
                                   edgeSkinEnthalpyFluxesJoules.size() == edgeSlotCount));
    }
};

// Authoritative physical-application key strictly separating physical flux consumption from read cursors.
struct SurfaceFlowSeamApplicationKey {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    WorldSurfaceFlowTileKey receiverTileKey{};
    WorldSurfaceFlowSeamKey seamKey{};

    [[nodiscard]] bool operator==(const SurfaceFlowSeamApplicationKey&) const noexcept = default;
    [[nodiscard]] auto operator<=>(const SurfaceFlowSeamApplicationKey&) const noexcept = default;
};

enum class SeamFluxLookupStatus : std::uint8_t {
    NoExpectedFlux = 0U,
    ExplicitZeroFlux = 1U,
    AvailableFlux = 2U,
    PendingFlux = 3U,
    CoverageError = 4U,
};

struct SeamFluxLookupResult {
    SeamFluxLookupStatus status = SeamFluxLookupStatus::NoExpectedFlux;
    SurfaceFlowSeamFluxView flux{};
    std::string errorMessage{};

    [[nodiscard]] bool hasFlux() const noexcept {
        return flux.valid();
    }
};

} // namespace derivean::engine::surfaceFlowPatch
