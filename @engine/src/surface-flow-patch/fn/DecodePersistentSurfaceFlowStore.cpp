// Cohesive DRVSFLOW v4 binary decoder (~342 lines): validates byte budget, trailing SHA-256 integrity,
// cryptographic planet-state fingerprint, seed, subdivision level, revision, and restores tiles/crust/albedos/seams.
#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"

#include "planet-archive/fn/ComputePlanetStateDigest.hpp"
#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::size_t trailingSha256DigestBytes = 32U;

struct BinaryByteReader {
    std::span<const std::byte> bytes;
    std::size_t cursor = 0U;

    template <typename ValueType> [[nodiscard]] bool readScalar(ValueType& out) noexcept {
        constexpr std::size_t byteCount = sizeof(ValueType);
        if (bytes.size() - cursor < byteCount) {
            return false;
        }
        std::uint64_t raw = 0U;
        for (std::size_t byteIndex = 0U; byteIndex < byteCount; ++byteIndex) {
            raw |= static_cast<std::uint64_t>(static_cast<std::uint8_t>(bytes[cursor++])) << (byteIndex * 8U);
        }
        if constexpr (byteCount == 1U) {
            out = static_cast<ValueType>(raw);
        } else if constexpr (byteCount == 4U) {
            out = std::bit_cast<ValueType>(static_cast<std::uint32_t>(raw));
        } else {
            out = std::bit_cast<ValueType>(raw);
        }
        return true;
    }

    [[nodiscard]] bool readDigest(planetArchive::Sha256Digest& digestOut) noexcept {
        for (std::uint8_t& digestByte : digestOut) {
            if (!readScalar(digestByte)) {
                return false;
            }
        }
        return true;
    }

    template <typename ElementType> [[nodiscard]] bool readNumericVector(std::vector<ElementType>& out) {
        std::uint32_t count = 0U;
        if (!readScalar(count) || count > persistentSurfaceFlowMaximumEncodedVectorElements ||
            (bytes.size() - cursor) / sizeof(ElementType) < count) {
            return false;
        }
        out.resize(count);
        for (std::uint32_t index = 0U; index < count; ++index) {
            if (!readScalar(out[index])) {
                return false;
            }
        }
        return true;
    }

    [[nodiscard]] bool readVector3FloatVector(std::vector<glm::vec3>& out) {
        std::uint32_t count = 0U;
        constexpr std::size_t elementBytes = 3U * sizeof(float);
        if (!readScalar(count) || count > persistentSurfaceFlowMaximumEncodedVectorElements ||
            (bytes.size() - cursor) / elementBytes < count) {
            return false;
        }
        out.resize(count);
        for (std::uint32_t index = 0U; index < count; ++index) {
            if (!readScalar(out[index].r) || !readScalar(out[index].g) || !readScalar(out[index].b)) {
                return false;
            }
        }
        return true;
    }

    [[nodiscard]] bool readTileKey(WorldSurfaceFlowTileKey& key) noexcept {
        return readScalar(key.sourceRunIdentity) && readScalar(key.sourceMatterRevision) &&
               readScalar(key.cubeFaceIndex) && readScalar(key.tileHorizontalIndex) &&
               readScalar(key.tileVerticalIndex);
    }

    [[nodiscard]] bool readSeamKey(WorldSurfaceFlowSeamKey& seamKey) noexcept {
        return readTileKey(seamKey.firstTileKey) && readTileKey(seamKey.secondTileKey);
    }

    [[nodiscard]] bool readLedger(simulation::surfaceFlow::SurfaceFlowLedger& ledger) noexcept {
        return readScalar(ledger.initialMobileVolumeCubicMeters) && readScalar(ledger.finalMobileVolumeCubicMeters) &&
               readScalar(ledger.initialTotalVolumeCubicMeters) && readScalar(ledger.finalTotalVolumeCubicMeters) &&
               readScalar(ledger.boundaryVolumeFluxCubicMeters) &&
               readScalar(ledger.volumeConservationResidualCubicMeters) &&
               readScalar(ledger.relativeVolumeConservationError) &&
               readScalar(ledger.massConservationResidualKilograms) &&
               readScalar(ledger.relativeMassConservationError) &&
               readScalar(ledger.maximumSubstepVolumeResidualCubicMeters) &&
               readScalar(ledger.maximumSubstepMassResidualKilograms) &&
               readScalar(ledger.availableLiquidDepthMeters) && readScalar(ledger.netSolidifiedVolumeCubicMeters) &&
               readScalar(ledger.viscousDissipationEnergyJoules) && readScalar(ledger.radiatedEnergyJoules) &&
               readScalar(ledger.absorbedSolarEnergyJoules) && readScalar(ledger.substrateConductionEnergyJoules) &&
               readScalar(ledger.maximumUnitDischargeSquareMetersPerSecond) &&
               readScalar(ledger.clippedTransferVolumeCubicMeters) && readScalar(ledger.substepCount) &&
               readScalar(ledger.linearSolverIterations);
    }

    [[nodiscard]] bool readArchivedTile(ArchivedSurfaceFlowTileState& tile, bool& wasHotTileOut) {
        std::uint8_t hotFlag = 0U;
        std::uint8_t astronomyFlag = 0U;
        if (!readScalar(hotFlag) || !readTileKey(tile.tileKey) || !readScalar(tile.gridSideCells) ||
            !readScalar(tile.localElapsedSeconds) || !readScalar(tile.completedCanonicalSubsteps) ||
            !readScalar(tile.lastSimulationClock.epochSeconds) || !readScalar(tile.lastSimulationClock.localSeconds) ||
            !readScalar(astronomyFlag) || !readScalar(tile.impermeableBorderMask) ||
            !readScalar(tile.lastAccessSequence) || !readLedger(tile.cumulativeLedger) ||
            !readNumericVector(tile.cellBedElevationsMeters) || !readNumericVector(tile.cellMobileDepthsMeters) ||
            !readNumericVector(tile.cellAccretedBedThicknessesMeters) ||
            !readNumericVector(tile.cellTemperaturesKelvin) || !readNumericVector(tile.cellSkinTemperaturesKelvin) ||
            !readNumericVector(tile.cellCrustThicknessMeters) ||
            !readNumericVector(tile.cellDensitiesKilogramsPerCubicMeter) ||
            !readNumericVector(tile.cellLiquidMassFractions) || !readNumericVector(tile.cellIronFractions) ||
            !readVector3FloatVector(tile.cellBaseMatteAlbedosRgb) ||
            !readNumericVector(tile.cellInitialSkinTemperaturesKelvin) ||
            !readNumericVector(tile.edgeUnitDischargesSquareMetersPerSecond)) {
            return false;
        }
        wasHotTileOut = hotFlag != 0U;
        tile.enableAstronomicalForcing = astronomyFlag != 0U;
        return true;
    }
};

} // namespace

std::expected<PersistentSurfaceFlowStore, std::string> decodePersistentSurfaceFlowStore(
    std::span<const std::byte> encodedBytes, const planetRun::Snapshot& planetSnapshot, core::WorkQueue* workQueue,
    bool allowRunIdentityRebind, std::size_t maximumArchiveBytes) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->fields->grid) {
        return std::unexpected("Cannot decode persistent surface-flow store without a valid planet snapshot");
    }
    if (encodedBytes.size() > maximumArchiveBytes) {
        return std::unexpected("Persistent surface-flow archive exceeds maximum allowed byte budget");
    }
    if (encodedBytes.size() <= trailingSha256DigestBytes) {
        return std::unexpected("Truncated persistent surface-flow archive payload");
    }

    const std::span<const std::byte> payloadBytes = encodedBytes.first(encodedBytes.size() - trailingSha256DigestBytes);
    const std::span<const std::byte> trailerBytes = encodedBytes.last(trailingSha256DigestBytes);
    const planetArchive::Sha256Digest computedPayloadDigest = planetArchive::computeSha256Digest(payloadBytes);
    for (std::size_t index = 0U; index < trailingSha256DigestBytes; ++index) {
        if (static_cast<std::uint8_t>(trailerBytes[index]) != computedPayloadDigest[index]) {
            return std::unexpected("Persistent surface-flow archive failed SHA-256 integrity verification");
        }
    }

    BinaryByteReader reader{.bytes = payloadBytes, .cursor = 0U};
    for (const std::uint8_t expectedMagicByte : persistentSurfaceFlowCodecMagicBytes) {
        std::uint8_t actualMagicByte = 0U;
        if (!reader.readScalar(actualMagicByte) || actualMagicByte != expectedMagicByte) {
            return std::unexpected("Persistent surface-flow archive has invalid header magic");
        }
    }
    std::uint32_t version = 0U;
    if (!reader.readScalar(version) || version != persistentSurfaceFlowCodecFormatVersion) {
        return std::unexpected("Unsupported persistent surface-flow archive version");
    }

    std::uint64_t archivedPlanetSeed = 0U;
    std::uint32_t archivedSubdivisionLevel = 0U;
    planetArchive::Sha256Digest archivedPlanetStateDigest{};
    if (!reader.readScalar(archivedPlanetSeed) || !reader.readScalar(archivedSubdivisionLevel) ||
        !reader.readDigest(archivedPlanetStateDigest)) {
        return std::unexpected("Truncated persistent surface-flow planet identity header");
    }

    const auto& fields = *planetSnapshot.sample->matter->fields;
    if (archivedPlanetSeed != planetSnapshot.planetSeed || archivedSubdivisionLevel != fields.grid->subdivisionLevel) {
        return std::unexpected("Persistent surface-flow archive does not match planet seed or grid resolution");
    }
    const planetArchive::Sha256Digest expectedPlanetStateDigest =
        planetArchive::computePlanetStateDigest(planetSnapshot);
    if (archivedPlanetStateDigest != expectedPlanetStateDigest) {
        return std::unexpected("Persistent surface-flow archive does not match committed planet state fingerprint");
    }

    PersistentSurfaceFlowStore store{};
    std::uint64_t maximumActive = 0U;
    std::uint64_t maximumInactive = 0U;
    std::uint64_t maximumArchived = 0U;
    std::uint64_t maximumHistory = 0U;
    std::uint8_t hasActiveKey = 0U;
    if (!reader.readScalar(store.sourceRunIdentity) || !reader.readScalar(store.sourceMatterRevision) ||
        !reader.readScalar(store.sessionElapsedSeconds) || !reader.readScalar(store.completedCanonicalSubsteps) ||
        !reader.readScalar(store.maximumCatchUpSeconds) || !reader.readScalar(maximumActive) ||
        !reader.readScalar(maximumInactive) || !reader.readScalar(maximumArchived) ||
        !reader.readScalar(maximumHistory) || !reader.readScalar(store.nextAccessSequence) ||
        !reader.readScalar(store.nextPatchRevision) || !reader.readScalar(store.evictedActiveTileCount) ||
        !reader.readScalar(store.evictedArchivedTileCount) || !reader.readScalar(hasActiveKey)) {
        return std::unexpected("Truncated persistent surface-flow archive header");
    }
    if ((!allowRunIdentityRebind && store.sourceRunIdentity != planetSnapshot.runIdentity) ||
        store.sourceMatterRevision != fields.revision) {
        return std::unexpected("Persistent surface-flow archive does not match planet snapshot identity or revision");
    }

    const std::uint64_t targetRunIdentity = planetSnapshot.runIdentity;
    const auto rebindTileKey = [&](WorldSurfaceFlowTileKey& key) noexcept {
        if (allowRunIdentityRebind) {
            key.sourceRunIdentity = targetRunIdentity;
        }
    };
    const auto rebindSeamKey = [&](WorldSurfaceFlowSeamKey& seamKey) noexcept {
        rebindTileKey(seamKey.firstTileKey);
        rebindTileKey(seamKey.secondTileKey);
    };
    store.sourceRunIdentity = targetRunIdentity;
    store.maximumCachedActiveTiles = static_cast<std::size_t>(maximumActive);
    store.maximumCachedInactiveTiles = static_cast<std::size_t>(maximumInactive);
    store.maximumArchivedTiles = static_cast<std::size_t>(maximumArchived);
    store.maximumSeamHistoryRecordsPerSeam = static_cast<std::size_t>(maximumHistory);
    if (hasActiveKey != 0U) {
        WorldSurfaceFlowTileKey activeKey{};
        if (!reader.readTileKey(activeKey)) {
            return std::unexpected("Truncated active tile key in persistent surface-flow archive");
        }
        rebindTileKey(activeKey);
        store.activeTileKey = activeKey;
    }

    std::uint32_t tileCount = 0U;
    if (!reader.readScalar(tileCount) || tileCount > persistentSurfaceFlowMaximumEncodedTileRecords) {
        return std::unexpected("Invalid tile record count in persistent surface-flow archive");
    }

    struct PendingHotRestore {
        ArchivedSurfaceFlowTileState archivedTile{};
        PersistentSurfaceFlowTileEntry entry{};
        bool succeeded = false;
    };

    std::vector<PendingHotRestore> pendingHotRestores;
    for (std::uint32_t index = 0U; index < tileCount; ++index) {
        ArchivedSurfaceFlowTileState archivedTile{};
        bool wasHotTile = false;
        if (!reader.readArchivedTile(archivedTile, wasHotTile)) {
            return std::unexpected("Truncated tile record in persistent surface-flow archive");
        }
        rebindTileKey(archivedTile.tileKey);
        if (wasHotTile) {
            PendingHotRestore restore{};
            restore.entry.lastAccessSequence = archivedTile.lastAccessSequence;
            restore.archivedTile = std::move(archivedTile);
            pendingHotRestores.push_back(std::move(restore));
        } else {
            store.archivedTiles.emplace(archivedTile.tileKey, std::move(archivedTile));
        }
    }
    if (!pendingHotRestores.empty()) {
        const auto sharedElevationSampler =
            surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot);
        const auto restoreTask = [&](std::size_t restoreIndex) {
            auto& restore = pendingHotRestores[restoreIndex];
            const bool isActiveTile = store.activeTileKey && restore.archivedTile.tileKey == *store.activeTileKey;
            restore.succeeded =
                restoreArchivedSurfaceFlowTile(restore.entry.patch, restore.archivedTile, planetSnapshot, nullptr,
                                               isActiveTile, &sharedElevationSampler);
        };
        if (workQueue == nullptr || pendingHotRestores.size() <= 1U) {
            for (std::size_t restoreIndex = 0U; restoreIndex < pendingHotRestores.size(); ++restoreIndex) {
                restoreTask(restoreIndex);
            }
        } else {
            workQueue->runBatch(pendingHotRestores.size(), restoreTask);
        }
        for (auto& restore : pendingHotRestores) {
            if (!restore.succeeded) {
                return std::unexpected("Failed to restore hot tile from persistent surface-flow archive");
            }
            store.tiles.emplace(restore.archivedTile.tileKey, std::move(restore.entry));
        }
    }

    std::uint32_t seamDischargeCount = 0U;
    if (!reader.readScalar(seamDischargeCount) || seamDischargeCount > persistentSurfaceFlowMaximumEncodedSeamRecords) {
        return std::unexpected("Invalid seam discharge count in persistent surface-flow archive");
    }
    for (std::uint32_t index = 0U; index < seamDischargeCount; ++index) {
        WorldSurfaceFlowSeamKey seamKey{};
        std::vector<double> discharges;
        if (!reader.readSeamKey(seamKey) || !reader.readNumericVector(discharges)) {
            return std::unexpected("Truncated seam discharge entry in persistent surface-flow archive");
        }
        rebindSeamKey(seamKey);
        store.seamEdgeDischargesSquareMetersPerSecond.emplace(seamKey, std::move(discharges));
    }

    std::uint32_t seamHistoryCount = 0U;
    if (!reader.readScalar(seamHistoryCount) || seamHistoryCount > persistentSurfaceFlowMaximumEncodedSeamRecords) {
        return std::unexpected("Invalid seam flux history count in persistent surface-flow archive");
    }
    for (std::uint32_t index = 0U; index < seamHistoryCount; ++index) {
        WorldSurfaceFlowSeamKey seamKey{};
        std::uint32_t recordCount = 0U;
        if (!reader.readSeamKey(seamKey) || !reader.readScalar(recordCount) ||
            recordCount > persistentSurfaceFlowMaximumEncodedVectorElements) {
            return std::unexpected("Truncated seam flux history header in persistent surface-flow archive");
        }
        rebindSeamKey(seamKey);
        std::vector<SurfaceFlowSeamFluxRecord> records(recordCount);
        for (std::uint32_t recordIndex = 0U; recordIndex < recordCount; ++recordIndex) {
            auto& record = records[recordIndex];
            if (!reader.readScalar(record.canonicalSubstepIndex) ||
                !reader.readNumericVector(record.edgeVolumeFluxesCubicMeters) ||
                !reader.readNumericVector(record.edgeMassFluxesKilograms) ||
                !reader.readNumericVector(record.edgeBulkEnthalpyFluxesJoules) ||
                !reader.readNumericVector(record.edgeSkinEnthalpyFluxesJoules)) {
                return std::unexpected("Truncated seam flux history record in persistent surface-flow archive");
            }
        }
        store.seamFluxHistories.emplace(seamKey, std::move(records));
    }

    if (reader.cursor != payloadBytes.size()) {
        return std::unexpected("Trailing unexpected bytes in persistent surface-flow archive");
    }
    if (store.activeTileKey) {
        if (const auto iterator = store.tiles.find(*store.activeTileKey);
            iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
            static_cast<void>(publishPersistentSurfaceFlowNeighborhoodSnapshot(store, iterator->second.patch,
                                                                               store.nextPatchRevision, workQueue));
        }
    }
    return store;
}

} // namespace derivean::engine::surfaceFlowPatch
