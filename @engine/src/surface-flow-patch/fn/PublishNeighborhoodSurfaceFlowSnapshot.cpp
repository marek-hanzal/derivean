#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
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
};

struct SampledCellOverlay {
    double surfaceElevationMeters = 0.0;
    float temperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float accretedBedThicknessMeters = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f};
};

[[nodiscard]] SampledCellOverlay buildCellOverlay(double elevation, double skinTemperature, double liquidFraction,
                                                  double mobileDepth, double accretedThickness,
                                                  double ironFraction) noexcept {
    return SampledCellOverlay{
        .surfaceElevationMeters = elevation,
        .temperatureKelvin = static_cast<float>(skinTemperature),
        .liquidMassFraction = static_cast<float>(liquidFraction),
        .mobileDepthMeters = static_cast<float>(mobileDepth),
        .accretedBedThicknessMeters = static_cast<float>(accretedThickness),
        .matteAlbedoRgb = surfaceExplorer::computeMatteSurfaceAlbedoRgb(ironFraction, liquidFraction, skinTemperature),
    };
}

[[nodiscard]] SampledCellOverlay readOwnerCellOverlay(const OwnerTileReadView& view, std::size_t cellIndex) noexcept {
    if (view.hotPatch != nullptr) {
        const auto& cell = view.hotPatch->state.cells[cellIndex];
        const double skin = cellIndex < view.hotPatch->cellSkinTemperaturesKelvin.size()
                                ? view.hotPatch->cellSkinTemperaturesKelvin[cellIndex]
                                : cell.temperatureKelvin;
        return buildCellOverlay(cell.bedElevationMeters + cell.mobileDepthMeters, skin, cell.liquidMassFraction,
                                cell.mobileDepthMeters, cell.accretedBedThicknessMeters,
                                static_cast<double>(view.hotPatch->cellIronFractions[cellIndex]));
    }
    const auto& archived = *view.archivedState;
    const double skin = cellIndex < archived.cellSkinTemperaturesKelvin.size()
                            ? archived.cellSkinTemperaturesKelvin[cellIndex]
                            : archived.cellTemperaturesKelvin[cellIndex];
    const double iron = cellIndex < archived.cellIronFractions.size()
                            ? static_cast<double>(archived.cellIronFractions[cellIndex])
                            : 0.0;
    return buildCellOverlay(archived.cellBedElevationsMeters[cellIndex] + archived.cellMobileDepthsMeters[cellIndex],
                            skin, archived.cellLiquidMassFractions[cellIndex],
                            archived.cellMobileDepthsMeters[cellIndex],
                            archived.cellAccretedBedThicknessesMeters[cellIndex], iron);
}

[[nodiscard]] SampledCellOverlay sampleOwnerTileBilinear(const OwnerTileReadView& view, double horizontalFraction,
                                                         double verticalFraction) noexcept {
    const std::uint32_t side =
        view.hotPatch != nullptr ? view.hotPatch->gridSideCells : view.archivedState->gridSideCells;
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
    const auto blend = [&](auto member) noexcept {
        return weightNorthWest * static_cast<double>(northWest.*member) +
               weightNorthEast * static_cast<double>(northEast.*member) +
               weightSouthWest * static_cast<double>(southWest.*member) +
               weightSouthEast * static_cast<double>(southEast.*member);
    };
    return SampledCellOverlay{
        .surfaceElevationMeters = blend(&SampledCellOverlay::surfaceElevationMeters),
        .temperatureKelvin = static_cast<float>(blend(&SampledCellOverlay::temperatureKelvin)),
        .liquidMassFraction = static_cast<float>(blend(&SampledCellOverlay::liquidMassFraction)),
        .mobileDepthMeters = static_cast<float>(blend(&SampledCellOverlay::mobileDepthMeters)),
        .accretedBedThicknessMeters = static_cast<float>(blend(&SampledCellOverlay::accretedBedThicknessMeters)),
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
    // Read strictly within activePatch's canonical coupled domain for 0.000000 m camera-route overlay stability.
    if (!areTilesInSameCanonicalDomain(ownerKey, activePatch.tileKey, activePatch.planetRadiusMeters)) {
        return {};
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
    for (int slot = 0; slot < 9; ++slot) {
        WorldSurfaceFlowTileKey neighborKey = activePatch.tileKey;
        neighborKey.tileHorizontalIndex += (slot % 3) - 1;
        neighborKey.tileVerticalIndex += (slot / 3) - 1;
        localNeighborhood[static_cast<std::size_t>(slot)] =
            resolveSynchronizedOwnerTile(store, activePatch, neighborKey);
    }

    const bool hasBaseOverlay = activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.size() == cellCount;
    populateActiveSurfaceFlowSnapshotTelemetry(activePatch, *snapshot);
    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();
    const double innerRingSquared = std::pow(std::max(0.0, halfExtent - snapshot->edgeBlendMarginMeters), 2.0);
    const double outerRingSquared = halfExtent * halfExtent;
    double outerRingMinimumSkinKelvin = std::numeric_limits<double>::max();
    double outerRingMaximumSkinKelvin = 0.0;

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
            const std::int64_t deltaHorizontal = ownerKey.tileHorizontalIndex - activePatch.tileKey.tileHorizontalIndex;
            const std::int64_t deltaVertical = ownerKey.tileVerticalIndex - activePatch.tileKey.tileVerticalIndex;
            const bool insideLocalNeighborhood = ownerKey.cubeFaceIndex == activePatch.tileKey.cubeFaceIndex &&
                                                 deltaHorizontal >= -1 && deltaHorizontal <= 1 && deltaVertical >= -1 &&
                                                 deltaVertical <= 1;
            const OwnerTileReadView ownerView =
                insideLocalNeighborhood
                    ? localNeighborhood[static_cast<std::size_t>((deltaVertical + 1) * 3 + (deltaHorizontal + 1))]
                    : resolveSynchronizedOwnerTile(store, activePatch, ownerKey);

            SampledCellOverlay sampled{};
            double horizontalFraction = 0.0;
            double verticalFraction = 0.0;
            if ((ownerView.hotPatch != nullptr || ownerView.archivedState != nullptr) &&
                projectDirectionOntoWorldSurfaceFlowTile(ownerKey, direction, radiusMeters, horizontalFraction,
                                                         verticalFraction)) {
                sampled = sampleOwnerTileBilinear(ownerView, horizontalFraction, verticalFraction);
                const double radiusSquared = localEast * localEast + localSouth * localSouth;
                if (radiusSquared >= innerRingSquared && radiusSquared <= outerRingSquared &&
                    sampled.mobileDepthMeters > 0.05f && sampled.liquidMassFraction > 0.1f) {
                    const double skin = static_cast<double>(sampled.temperatureKelvin);
                    outerRingMinimumSkinKelvin = std::min(outerRingMinimumSkinKelvin, skin);
                    outerRingMaximumSkinKelvin = std::max(outerRingMaximumSkinKelvin, skin);
                }
            } else if (hasBaseOverlay) {
                const auto& base = activePatch.neighborhoodBaseOverlay;
                sampled = {base.surfaceElevationMeters[index],
                           base.temperatureKelvin[index],
                           base.liquidMassFraction[index],
                           base.mobileDepthMeters[index],
                           0.0f,
                           base.matteAlbedoRgb[index]};
                blendUnvisitedNeighborhoodApronCell(activePatch, *snapshot, localEast, localSouth,
                                                    base.surfaceElevationMeters[index], base.temperatureKelvin[index],
                                                    sampled.surfaceElevationMeters, sampled.temperatureKelvin);
            } else if (projectDirectionOntoWorldSurfaceFlowTile(activePatch.tileKey, direction, radiusMeters,
                                                                horizontalFraction, verticalFraction)) {
                sampled = sampleOwnerTileBilinear({&activePatch, nullptr}, horizontalFraction, verticalFraction);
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

    if (outerRingMaximumSkinKelvin >= outerRingMinimumSkinKelvin && snapshot->ambientSkinReferenceBulkKelvin > 0.0) {
        snapshot->ambientSkinTemperatureKelvin =
            std::clamp(0.5 * (outerRingMinimumSkinKelvin + outerRingMaximumSkinKelvin), 1.0,
                       snapshot->ambientSkinReferenceBulkKelvin);
    }
    snapshot->minimumElevationMeters = minimumElevation;
    snapshot->maximumElevationMeters = maximumElevation;
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
