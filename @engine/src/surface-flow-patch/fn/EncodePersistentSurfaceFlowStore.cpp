// Cohesive DRVSFLOW v4 binary encoder (~338 lines): serializes hot/cold tiles (including authoritative EOS
// albedos and dynamic crust thickness), seam discharges/histories, planet-state SHA-256 binding, and SHA-256 digest.
#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"

#include "planet-archive/fn/ComputePlanetStateDigest.hpp"
#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <set>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::size_t tileKeyEncodedBytes = 33U;
constexpr std::size_t seamKeyEncodedBytes = tileKeyEncodedBytes * 2U;
constexpr std::size_t ledgerEncodedBytes = 20U * sizeof(double) + 2U * sizeof(std::uint32_t);
constexpr std::size_t trailingSha256DigestBytes = 32U;

[[nodiscard]] std::size_t computeArchivedTileEncodedBytes(const ArchivedSurfaceFlowTileState& tile) noexcept {
    constexpr std::size_t fixedFieldsBytes =
        1U + tileKeyEncodedBytes + 4U + 8U + 8U + 16U + 1U + 1U + 8U + ledgerEncodedBytes + 12U * sizeof(std::uint32_t);
    const std::size_t doubleVectorElements =
        tile.cellBedElevationsMeters.size() + tile.cellMobileDepthsMeters.size() +
        tile.cellAccretedBedThicknessesMeters.size() + tile.cellTemperaturesKelvin.size() +
        tile.cellSkinTemperaturesKelvin.size() + tile.cellCrustThicknessMeters.size() +
        tile.cellDensitiesKilogramsPerCubicMeter.size() + tile.cellLiquidMassFractions.size() +
        tile.edgeUnitDischargesSquareMetersPerSecond.size();
    const std::size_t floatVectorElements = tile.cellIronFractions.size() + tile.cellBaseMatteAlbedosRgb.size() * 3U +
                                            tile.cellInitialSkinTemperaturesKelvin.size();
    return fixedFieldsBytes + doubleVectorElements * sizeof(double) + floatVectorElements * sizeof(float);
}

[[nodiscard]] std::size_t computeSeamHistoryEncodedBytes(
    const std::vector<SurfaceFlowSeamFluxRecord>& records) noexcept {
    std::size_t totalBytes = seamKeyEncodedBytes + sizeof(std::uint32_t);
    for (const auto& record : records) {
        totalBytes += sizeof(std::uint64_t) + 4U * sizeof(std::uint32_t) +
                      (record.edgeVolumeFluxesCubicMeters.size() + record.edgeMassFluxesKilograms.size() +
                       record.edgeBulkEnthalpyFluxesJoules.size() + record.edgeSkinEnthalpyFluxesJoules.size()) *
                          sizeof(double);
    }
    return totalBytes;
}

struct BinaryByteWriter {
    std::vector<std::byte> bytes;

    void writeUnsignedByte(std::uint8_t value) {
        bytes.push_back(static_cast<std::byte>(value));
    }

    void writeUnsigned32(std::uint32_t value) {
        for (unsigned int shift = 0U; shift < 32U; shift += 8U) {
            writeUnsignedByte(static_cast<std::uint8_t>((value >> shift) & 0xFFU));
        }
    }

    void writeUnsigned64(std::uint64_t value) {
        for (unsigned int shift = 0U; shift < 64U; shift += 8U) {
            writeUnsignedByte(static_cast<std::uint8_t>((value >> shift) & 0xFFU));
        }
    }

    void writeSigned64(std::int64_t value) {
        writeUnsigned64(std::bit_cast<std::uint64_t>(value));
    }

    void writeDouble(double value) {
        writeUnsigned64(std::bit_cast<std::uint64_t>(value));
    }

    void writeFloat(float value) {
        writeUnsigned32(std::bit_cast<std::uint32_t>(value));
    }

    void writeDigest(const planetArchive::Sha256Digest& digest) {
        for (const std::uint8_t digestByte : digest) {
            writeUnsignedByte(digestByte);
        }
    }

    void writeDoubleVector(const std::vector<double>& values) {
        writeUnsigned32(static_cast<std::uint32_t>(values.size()));
        for (const double value : values) {
            writeDouble(value);
        }
    }

    void writeFloatVector(const std::vector<float>& values) {
        writeUnsigned32(static_cast<std::uint32_t>(values.size()));
        for (const float value : values) {
            writeFloat(value);
        }
    }

    void writeVector3FloatVector(const std::vector<glm::vec3>& values) {
        writeUnsigned32(static_cast<std::uint32_t>(values.size()));
        for (const glm::vec3& value : values) {
            writeFloat(value.r);
            writeFloat(value.g);
            writeFloat(value.b);
        }
    }

    void writeTileKey(const WorldSurfaceFlowTileKey& key) {
        writeUnsigned64(key.sourceRunIdentity);
        writeUnsigned64(key.sourceMatterRevision);
        writeUnsignedByte(key.cubeFaceIndex);
        writeSigned64(key.tileHorizontalIndex);
        writeSigned64(key.tileVerticalIndex);
    }

    void writeSeamKey(const WorldSurfaceFlowSeamKey& seamKey) {
        writeTileKey(seamKey.firstTileKey);
        writeTileKey(seamKey.secondTileKey);
    }

    void writeLedger(const simulation::surfaceFlow::SurfaceFlowLedger& ledger) {
        writeDouble(ledger.initialMobileVolumeCubicMeters);
        writeDouble(ledger.finalMobileVolumeCubicMeters);
        writeDouble(ledger.initialTotalVolumeCubicMeters);
        writeDouble(ledger.finalTotalVolumeCubicMeters);
        writeDouble(ledger.boundaryVolumeFluxCubicMeters);
        writeDouble(ledger.volumeConservationResidualCubicMeters);
        writeDouble(ledger.relativeVolumeConservationError);
        writeDouble(ledger.massConservationResidualKilograms);
        writeDouble(ledger.relativeMassConservationError);
        writeDouble(ledger.maximumSubstepVolumeResidualCubicMeters);
        writeDouble(ledger.maximumSubstepMassResidualKilograms);
        writeDouble(ledger.availableLiquidDepthMeters);
        writeDouble(ledger.netSolidifiedVolumeCubicMeters);
        writeDouble(ledger.viscousDissipationEnergyJoules);
        writeDouble(ledger.radiatedEnergyJoules);
        writeDouble(ledger.absorbedSolarEnergyJoules);
        writeDouble(ledger.substrateConductionEnergyJoules);
        writeDouble(ledger.maximumUnitDischargeSquareMetersPerSecond);
        writeDouble(ledger.clippedTransferVolumeCubicMeters);
        writeUnsigned32(ledger.substepCount);
        writeUnsigned32(ledger.linearSolverIterations);
    }

    void writeArchivedTile(const ArchivedSurfaceFlowTileState& tile, bool wasHotTile) {
        writeUnsignedByte(wasHotTile ? 1U : 0U);
        writeTileKey(tile.tileKey);
        writeUnsigned32(tile.gridSideCells);
        writeDouble(tile.localElapsedSeconds);
        writeUnsigned64(tile.completedCanonicalSubsteps);
        writeDouble(tile.lastSimulationClock.epochSeconds);
        writeDouble(tile.lastSimulationClock.localSeconds);
        writeUnsignedByte(tile.enableAstronomicalForcing ? 1U : 0U);
        writeUnsignedByte(tile.impermeableBorderMask);
        writeUnsigned64(tile.lastAccessSequence);
        writeLedger(tile.cumulativeLedger);
        writeDoubleVector(tile.cellBedElevationsMeters);
        writeDoubleVector(tile.cellMobileDepthsMeters);
        writeDoubleVector(tile.cellAccretedBedThicknessesMeters);
        writeDoubleVector(tile.cellTemperaturesKelvin);
        writeDoubleVector(tile.cellSkinTemperaturesKelvin);
        writeDoubleVector(tile.cellCrustThicknessMeters);
        writeDoubleVector(tile.cellDensitiesKilogramsPerCubicMeter);
        writeDoubleVector(tile.cellLiquidMassFractions);
        writeFloatVector(tile.cellIronFractions);
        writeVector3FloatVector(tile.cellBaseMatteAlbedosRgb);
        writeFloatVector(tile.cellInitialSkinTemperaturesKelvin);
        writeDoubleVector(tile.edgeUnitDischargesSquareMetersPerSecond);
    }
};

} // namespace

std::expected<std::vector<std::byte>, std::string> encodePersistentSurfaceFlowStore(
    const PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    std::size_t maximumArchiveBytes) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->fields->grid) {
        return std::unexpected("Cannot encode persistent surface-flow store without a valid planet snapshot");
    }

    std::vector<ArchivedSurfaceFlowTileState> hotTiles;
    hotTiles.reserve(store.tiles.size());
    for (const auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        if (entry.patch.hasActiveMobileFlow) {
            hotTiles.push_back(archiveLocalSurfaceFlowPatch(entry.patch, entry.lastAccessSequence));
        }
    }
    std::vector<const ArchivedSurfaceFlowTileState*> coldTiles;
    coldTiles.reserve(store.archivedTiles.size());
    for (const auto& [tileKey, archived] : store.archivedTiles) {
        static_cast<void>(tileKey);
        coldTiles.push_back(&archived);
    }

    const auto computeTotalBytes = [&](const std::vector<const ArchivedSurfaceFlowTileState*>& keptColdTiles,
                                       const std::set<WorldSurfaceFlowTileKey>& prunedKeys) noexcept {
        std::size_t total = persistentSurfaceFlowCodecMagicBytes.size() + sizeof(std::uint32_t) +
                            sizeof(std::uint64_t) + sizeof(std::uint32_t) + 32U + 13U * sizeof(std::uint64_t) + 1U +
                            (store.activeTileKey.has_value() ? tileKeyEncodedBytes : 0U) + 3U * sizeof(std::uint32_t) +
                            trailingSha256DigestBytes;
        for (const auto& tile : hotTiles) {
            total += computeArchivedTileEncodedBytes(tile);
        }
        for (const auto* tile : keptColdTiles) {
            total += computeArchivedTileEncodedBytes(*tile);
        }
        for (const auto& [seamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
            if (!prunedKeys.contains(seamKey.firstTileKey) && !prunedKeys.contains(seamKey.secondTileKey)) {
                total += seamKeyEncodedBytes + sizeof(std::uint32_t) + discharges.size() * sizeof(double);
            }
        }
        for (const auto& [seamKey, records] : store.seamFluxHistories) {
            if (!prunedKeys.contains(seamKey.firstTileKey) && !prunedKeys.contains(seamKey.secondTileKey)) {
                total += computeSeamHistoryEncodedBytes(records);
            }
        }
        return total;
    };

    std::set<WorldSurfaceFlowTileKey> prunedColdKeys;
    std::size_t plannedBytes = computeTotalBytes(coldTiles, prunedColdKeys);
    if (plannedBytes > maximumArchiveBytes && !coldTiles.empty()) {
        std::ranges::sort(coldTiles,
                          [](const ArchivedSurfaceFlowTileState* left, const ArchivedSurfaceFlowTileState* right) {
                              if (left->lastAccessSequence != right->lastAccessSequence) {
                                  return left->lastAccessSequence > right->lastAccessSequence;
                              }
                              return right->tileKey < left->tileKey;
                          });
        while (!coldTiles.empty() && plannedBytes > maximumArchiveBytes) {
            prunedColdKeys.insert(coldTiles.back()->tileKey);
            coldTiles.pop_back();
            plannedBytes = computeTotalBytes(coldTiles, prunedColdKeys);
        }
        std::ranges::sort(coldTiles,
                          [](const ArchivedSurfaceFlowTileState* left, const ArchivedSurfaceFlowTileState* right) {
                              return left->tileKey < right->tileKey;
                          });
    }

    const std::size_t totalTileCount = hotTiles.size() + coldTiles.size();
    if (totalTileCount > persistentSurfaceFlowMaximumEncodedTileRecords) {
        return std::unexpected("Persistent surface-flow store exceeds encoded tile budget");
    }
    if (plannedBytes > maximumArchiveBytes) {
        return std::unexpected("Persistent surface-flow store exceeds maximum archive byte budget");
    }

    const planetArchive::Sha256Digest planetStateDigest = planetArchive::computePlanetStateDigest(planetSnapshot);
    BinaryByteWriter writer{};
    writer.bytes.reserve(plannedBytes);
    for (const std::uint8_t magicByte : persistentSurfaceFlowCodecMagicBytes) {
        writer.writeUnsignedByte(magicByte);
    }
    writer.writeUnsigned32(persistentSurfaceFlowCodecFormatVersion);
    writer.writeUnsigned64(planetSnapshot.planetSeed);
    writer.writeUnsigned32(planetSnapshot.sample->matter->fields->grid->subdivisionLevel);
    writer.writeDigest(planetStateDigest);
    writer.writeUnsigned64(store.sourceRunIdentity);
    writer.writeUnsigned64(store.sourceMatterRevision);
    writer.writeDouble(store.sessionElapsedSeconds);
    writer.writeUnsigned64(store.completedCanonicalSubsteps);
    writer.writeDouble(store.maximumCatchUpSeconds);
    writer.writeUnsigned64(store.maximumCachedActiveTiles);
    writer.writeUnsigned64(store.maximumCachedInactiveTiles);
    writer.writeUnsigned64(store.maximumArchivedTiles);
    writer.writeUnsigned64(store.maximumSeamHistoryRecordsPerSeam);
    writer.writeUnsigned64(store.nextAccessSequence);
    writer.writeUnsigned64(store.nextPatchRevision);
    writer.writeUnsigned64(store.evictedActiveTileCount);
    writer.writeUnsigned64(store.evictedArchivedTileCount + prunedColdKeys.size());
    writer.writeUnsignedByte(store.activeTileKey.has_value() ? 1U : 0U);
    if (store.activeTileKey) {
        writer.writeTileKey(*store.activeTileKey);
    }

    writer.writeUnsigned32(static_cast<std::uint32_t>(totalTileCount));
    for (const auto& hotTile : hotTiles) {
        writer.writeArchivedTile(hotTile, true);
    }
    for (const auto* coldTile : coldTiles) {
        writer.writeArchivedTile(*coldTile, false);
    }

    std::uint32_t retainedSeamDischargeCount = 0U;
    for (const auto& [seamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
        static_cast<void>(discharges);
        if (!prunedColdKeys.contains(seamKey.firstTileKey) && !prunedColdKeys.contains(seamKey.secondTileKey)) {
            ++retainedSeamDischargeCount;
        }
    }
    writer.writeUnsigned32(retainedSeamDischargeCount);
    for (const auto& [seamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
        if (!prunedColdKeys.contains(seamKey.firstTileKey) && !prunedColdKeys.contains(seamKey.secondTileKey)) {
            writer.writeSeamKey(seamKey);
            writer.writeDoubleVector(discharges);
        }
    }

    std::uint32_t retainedSeamHistoryCount = 0U;
    for (const auto& [seamKey, records] : store.seamFluxHistories) {
        static_cast<void>(records);
        if (!prunedColdKeys.contains(seamKey.firstTileKey) && !prunedColdKeys.contains(seamKey.secondTileKey)) {
            ++retainedSeamHistoryCount;
        }
    }
    writer.writeUnsigned32(retainedSeamHistoryCount);
    for (const auto& [seamKey, records] : store.seamFluxHistories) {
        if (prunedColdKeys.contains(seamKey.firstTileKey) || prunedColdKeys.contains(seamKey.secondTileKey)) {
            continue;
        }
        writer.writeSeamKey(seamKey);
        writer.writeUnsigned32(static_cast<std::uint32_t>(records.size()));
        for (const auto& record : records) {
            writer.writeUnsigned64(record.canonicalSubstepIndex);
            writer.writeDoubleVector(record.edgeVolumeFluxesCubicMeters);
            writer.writeDoubleVector(record.edgeMassFluxesKilograms);
            writer.writeDoubleVector(record.edgeBulkEnthalpyFluxesJoules);
            writer.writeDoubleVector(record.edgeSkinEnthalpyFluxesJoules);
        }
    }

    const planetArchive::Sha256Digest payloadDigest = planetArchive::computeSha256Digest(writer.bytes);
    writer.writeDigest(payloadDigest);
    if (writer.bytes.size() > maximumArchiveBytes) {
        return std::unexpected("Encoded persistent surface-flow archive exceeded byte budget");
    }
    return std::move(writer.bytes);
}

} // namespace derivean::engine::surfaceFlowPatch
