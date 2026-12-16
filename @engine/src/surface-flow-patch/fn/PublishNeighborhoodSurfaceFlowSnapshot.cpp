#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct OwnerTileReadView {
    const LocalSurfaceFlowPatch* hotPatch = nullptr;
    const ArchivedSurfaceFlowTileState* archivedState = nullptr;

    [[nodiscard]] bool valid() const noexcept {
        return hotPatch != nullptr || archivedState != nullptr;
    }

    [[nodiscard]] std::uint32_t gridSideCells() const noexcept {
        return hotPatch != nullptr ? hotPatch->gridSideCells : archivedState->gridSideCells;
    }
};

struct SampledCellOverlay {
    double surfaceElevationMeters = 0.0;
    float temperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float accretedBedThicknessMeters = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f};
};

[[nodiscard]] SampledCellOverlay readOwnerCellOverlay(const OwnerTileReadView& view, std::size_t cellIndex) noexcept {
    if (view.hotPatch != nullptr) {
        const auto& cell = view.hotPatch->state.cells[cellIndex];
        return SampledCellOverlay{
            .surfaceElevationMeters = cell.bedElevationMeters + cell.mobileDepthMeters,
            .temperatureKelvin = static_cast<float>(cell.temperatureKelvin),
            .liquidMassFraction = static_cast<float>(cell.liquidMassFraction),
            .mobileDepthMeters = static_cast<float>(cell.mobileDepthMeters),
            .accretedBedThicknessMeters = static_cast<float>(cell.accretedBedThicknessMeters),
            .matteAlbedoRgb = surfaceExplorer::computeMatteSurfaceAlbedoRgb(
                static_cast<double>(view.hotPatch->cellIronFractions[cellIndex]), cell.liquidMassFraction,
                cell.temperatureKelvin),
        };
    }
    const auto& archived = *view.archivedState;
    const double temperature = archived.cellTemperaturesKelvin[cellIndex];
    const double liquidFraction = archived.cellLiquidMassFractions[cellIndex];
    const double ironFraction = cellIndex < archived.cellIronFractions.size()
                                    ? static_cast<double>(archived.cellIronFractions[cellIndex])
                                    : 0.0;
    return SampledCellOverlay{
        .surfaceElevationMeters =
            archived.cellBedElevationsMeters[cellIndex] + archived.cellMobileDepthsMeters[cellIndex],
        .temperatureKelvin = static_cast<float>(temperature),
        .liquidMassFraction = static_cast<float>(liquidFraction),
        .mobileDepthMeters = static_cast<float>(archived.cellMobileDepthsMeters[cellIndex]),
        .accretedBedThicknessMeters = static_cast<float>(archived.cellAccretedBedThicknessesMeters[cellIndex]),
        .matteAlbedoRgb = surfaceExplorer::computeMatteSurfaceAlbedoRgb(ironFraction, liquidFraction, temperature),
    };
}

[[nodiscard]] SampledCellOverlay sampleOwnerTileBilinear(const OwnerTileReadView& view, double horizontalFraction,
                                                         double verticalFraction) noexcept {
    const std::uint32_t side = view.gridSideCells();
    const double sideDouble = static_cast<double>(side);
    const double continuousColumn = std::clamp(horizontalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const double continuousRow = std::clamp(verticalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const std::size_t firstColumn = static_cast<std::size_t>(continuousColumn);
    const std::size_t firstRow = static_cast<std::size_t>(continuousRow);
    const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(side - 1U));
    const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(side - 1U));
    const double weightEast = continuousColumn - static_cast<double>(firstColumn);
    const double weightSouth = continuousRow - static_cast<double>(firstRow);

    const std::size_t stride = side;
    const SampledCellOverlay northWest = readOwnerCellOverlay(view, firstRow * stride + firstColumn);
    if (weightEast == 0.0 && weightSouth == 0.0) {
        return northWest;
    }
    const SampledCellOverlay northEast = readOwnerCellOverlay(view, firstRow * stride + secondColumn);
    const SampledCellOverlay southWest = readOwnerCellOverlay(view, secondRow * stride + firstColumn);
    const SampledCellOverlay southEast = readOwnerCellOverlay(view, secondRow * stride + secondColumn);

    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;

    const auto blendScalar = [&](double firstValue, double secondValue, double thirdValue,
                                 double fourthValue) noexcept {
        return weightNorthWest * firstValue + weightNorthEast * secondValue + weightSouthWest * thirdValue +
               weightSouthEast * fourthValue;
    };
    return SampledCellOverlay{
        .surfaceElevationMeters = blendScalar(northWest.surfaceElevationMeters, northEast.surfaceElevationMeters,
                                              southWest.surfaceElevationMeters, southEast.surfaceElevationMeters),
        .temperatureKelvin = static_cast<float>(blendScalar(northWest.temperatureKelvin, northEast.temperatureKelvin,
                                                            southWest.temperatureKelvin, southEast.temperatureKelvin)),
        .liquidMassFraction =
            static_cast<float>(blendScalar(northWest.liquidMassFraction, northEast.liquidMassFraction,
                                           southWest.liquidMassFraction, southEast.liquidMassFraction)),
        .mobileDepthMeters = static_cast<float>(blendScalar(northWest.mobileDepthMeters, northEast.mobileDepthMeters,
                                                            southWest.mobileDepthMeters, southEast.mobileDepthMeters)),
        .accretedBedThicknessMeters =
            static_cast<float>(blendScalar(northWest.accretedBedThicknessMeters, northEast.accretedBedThicknessMeters,
                                           southWest.accretedBedThicknessMeters, southEast.accretedBedThicknessMeters)),
        .matteAlbedoRgb = static_cast<float>(weightNorthWest) * northWest.matteAlbedoRgb +
                          static_cast<float>(weightNorthEast) * northEast.matteAlbedoRgb +
                          static_cast<float>(weightSouthWest) * southWest.matteAlbedoRgb +
                          static_cast<float>(weightSouthEast) * southEast.matteAlbedoRgb,
    };
}

[[nodiscard]] OwnerTileReadView resolveSynchronizedOwnerTile(const PersistentSurfaceFlowStore& store,
                                                             const LocalSurfaceFlowPatch& activePatch,
                                                             const WorldSurfaceFlowTileKey& ownerKey) noexcept {
    if (ownerKey == activePatch.tileKey) {
        return OwnerTileReadView{.hotPatch = &activePatch};
    }
    const double targetElapsed = activePatch.localElapsedSeconds;
    if (const auto hotIterator = store.tiles.find(ownerKey); hotIterator != store.tiles.end()) {
        const auto& candidate = hotIterator->second.patch;
        if (candidate.hasActiveMobileFlow && std::abs(candidate.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.hotPatch = &candidate};
        }
        return {};
    }
    if (const auto coldIterator = store.archivedTiles.find(ownerKey); coldIterator != store.archivedTiles.end()) {
        const auto& archived = coldIterator->second;
        if (archived.gridSideCells >= 2U && std::abs(archived.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.archivedState = &archived};
        }
    }
    return {};
}

} // namespace

std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishPersistentSurfaceFlowNeighborhoodSnapshot(
    const PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch, std::uint64_t explicitPatchRevision) {
    if (!activePatch.hasActiveMobileFlow) {
        activePatch.snapshot.reset();
        return nullptr;
    }
    if (!activePatch.usesCubeFaceLattice) {
        return publishLocalSurfaceFlowSnapshot(activePatch, explicitPatchRevision);
    }

    const std::uint32_t snapshotSide = defaultLocalFlowSnapshotGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    auto snapshot = allocateLocalSurfaceFlowSnapshotBuffer(activePatch, snapshotSide, explicitPatchRevision);
    const double spacing = activePatch.cellSpacingMeters;
    const double halfExtent = snapshot->halfExtentMeters;
    const double radiusMeters = activePatch.planetRadiusMeters;

    // Pre-resolve the 3 x 3 same-face canonical neighborhood once so the inner loop performs zero map lookups.
    std::array<OwnerTileReadView, 9> localNeighborhood{};
    for (std::int64_t verticalOffset = -1; verticalOffset <= 1; ++verticalOffset) {
        for (std::int64_t horizontalOffset = -1; horizontalOffset <= 1; ++horizontalOffset) {
            WorldSurfaceFlowTileKey neighborKey = activePatch.tileKey;
            neighborKey.tileHorizontalIndex += horizontalOffset;
            neighborKey.tileVerticalIndex += verticalOffset;
            const std::size_t slot = static_cast<std::size_t>((verticalOffset + 1) * 3 + (horizontalOffset + 1));
            localNeighborhood[slot] = resolveSynchronizedOwnerTile(store, activePatch, neighborKey);
        }
    }

    const bool hasBaseOverlay = activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.size() == cellCount;
    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();

    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(activePatch.centerDirectionUnit + activePatch.eastAxisUnit * (localEast / radiusMeters) +
                               activePatch.southAxisUnit * (localSouth / radiusMeters));
            const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                activePatch.sourceRunIdentity, activePatch.sourceMatterRevision, direction, radiusMeters);

            OwnerTileReadView ownerView{};
            if (ownerKey.cubeFaceIndex == activePatch.tileKey.cubeFaceIndex) {
                const std::int64_t deltaHorizontal =
                    ownerKey.tileHorizontalIndex - activePatch.tileKey.tileHorizontalIndex;
                const std::int64_t deltaVertical = ownerKey.tileVerticalIndex - activePatch.tileKey.tileVerticalIndex;
                if (deltaHorizontal >= -1 && deltaHorizontal <= 1 && deltaVertical >= -1 && deltaVertical <= 1) {
                    const std::size_t slot = static_cast<std::size_t>((deltaVertical + 1) * 3 + (deltaHorizontal + 1));
                    ownerView = localNeighborhood[slot];
                } else {
                    ownerView = resolveSynchronizedOwnerTile(store, activePatch, ownerKey);
                }
            } else {
                ownerView = resolveSynchronizedOwnerTile(store, activePatch, ownerKey);
            }

            SampledCellOverlay sampled{};
            double horizontalFraction = 0.0;
            double verticalFraction = 0.0;
            if (ownerView.valid() && projectDirectionOntoWorldSurfaceFlowTile(ownerKey, direction, radiusMeters,
                                                                              horizontalFraction, verticalFraction)) {
                sampled = sampleOwnerTileBilinear(ownerView, horizontalFraction, verticalFraction);
            } else if (hasBaseOverlay) {
                const auto& base = activePatch.neighborhoodBaseOverlay;
                sampled = SampledCellOverlay{
                    .surfaceElevationMeters = base.surfaceElevationMeters[index],
                    .temperatureKelvin = base.temperatureKelvin[index],
                    .liquidMassFraction = base.liquidMassFraction[index],
                    .mobileDepthMeters = base.mobileDepthMeters[index],
                    .accretedBedThicknessMeters = 0.0f,
                    .matteAlbedoRgb = base.matteAlbedoRgb[index],
                };
            } else if (projectDirectionOntoWorldSurfaceFlowTile(activePatch.tileKey, direction, radiusMeters,
                                                                horizontalFraction, verticalFraction)) {
                sampled = sampleOwnerTileBilinear(OwnerTileReadView{.hotPatch = &activePatch}, horizontalFraction,
                                                  verticalFraction);
            }

            snapshot->surfaceElevationMeters[index] = sampled.surfaceElevationMeters;
            snapshot->temperatureKelvin[index] = sampled.temperatureKelvin;
            snapshot->liquidMassFraction[index] = sampled.liquidMassFraction;
            snapshot->mobileDepthMeters[index] = sampled.mobileDepthMeters;
            snapshot->accretedBedThicknessMeters[index] = sampled.accretedBedThicknessMeters;
            snapshot->matteAlbedoRgb[index] = sampled.matteAlbedoRgb;
            minimumElevation = std::min(minimumElevation, sampled.surfaceElevationMeters);
            maximumElevation = std::max(maximumElevation, sampled.surfaceElevationMeters);
        }
    }

    snapshot->minimumElevationMeters = minimumElevation;
    snapshot->maximumElevationMeters = maximumElevation;
    populateActiveSurfaceFlowSnapshotTelemetry(activePatch, *snapshot);
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
