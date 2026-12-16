#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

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
        writeDoubleVector(tile.cellDensitiesKilogramsPerCubicMeter);
        writeDoubleVector(tile.cellLiquidMassFractions);
        writeFloatVector(tile.cellIronFractions);
        writeDoubleVector(tile.edgeUnitDischargesSquareMetersPerSecond);
    }
};

} // namespace

std::expected<std::vector<std::byte>, std::string> encodePersistentSurfaceFlowStore(
    const PersistentSurfaceFlowStore& store) {
    std::vector<std::pair<ArchivedSurfaceFlowTileState, bool>> encodedTiles;
    encodedTiles.reserve(store.tiles.size() + store.archivedTiles.size());
    for (const auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        if (entry.patch.hasActiveMobileFlow) {
            encodedTiles.emplace_back(archiveLocalSurfaceFlowPatch(entry.patch, entry.lastAccessSequence), true);
        }
    }
    for (const auto& [tileKey, archived] : store.archivedTiles) {
        static_cast<void>(tileKey);
        encodedTiles.emplace_back(archived, false);
    }
    if (encodedTiles.size() > persistentSurfaceFlowMaximumEncodedTileRecords) {
        return std::unexpected("Persistent surface-flow store exceeds encoded tile budget");
    }

    BinaryByteWriter writer{};
    writer.bytes.reserve(256U + encodedTiles.size() * 262144U);
    for (const std::uint8_t magicByte : persistentSurfaceFlowCodecMagicBytes) {
        writer.writeUnsignedByte(magicByte);
    }
    writer.writeUnsigned32(persistentSurfaceFlowCodecFormatVersion);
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
    writer.writeUnsigned64(store.evictedArchivedTileCount);
    writer.writeUnsignedByte(store.activeTileKey.has_value() ? 1U : 0U);
    if (store.activeTileKey) {
        writer.writeTileKey(*store.activeTileKey);
    }

    writer.writeUnsigned32(static_cast<std::uint32_t>(encodedTiles.size()));
    for (const auto& [archivedTile, wasHot] : encodedTiles) {
        writer.writeArchivedTile(archivedTile, wasHot);
    }

    writer.writeUnsigned32(static_cast<std::uint32_t>(store.seamEdgeDischargesSquareMetersPerSecond.size()));
    for (const auto& [seamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
        writer.writeSeamKey(seamKey);
        writer.writeDoubleVector(discharges);
    }

    writer.writeUnsigned32(static_cast<std::uint32_t>(store.seamFluxHistories.size()));
    for (const auto& [seamKey, records] : store.seamFluxHistories) {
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
    return std::move(writer.bytes);
}

} // namespace derivean::engine::surfaceFlowPatch
