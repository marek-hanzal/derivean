// Cohesive `.drvdelta` frame codec (257 lines): serializes and validates SoA dirty-chunk delta frames, surface edit
// ledgers, embedded player sessions, and CRC-32 protected compressed delta record packets.
#include "planet-persistence/fn/DirtyChunkDeltaCodec.hpp"

#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/SerializePlayerSession.hpp"
#include "planet-persistence/fn/SurfaceEditDeltaSerialization.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"

#include <cmath>
#include <cstring>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] bool isFiniteCellDelta(const SurfaceChunkCellDelta& cell) noexcept {
    return std::isfinite(cell.heightDeltaMeters) && std::isfinite(cell.materialMassDeltaKilograms) &&
           std::isfinite(cell.thermalEnergyDeltaJoules) && std::isfinite(cell.poreFluidMassDeltaKilograms) &&
           std::isfinite(cell.brittleDamageDelta);
}

void writeDirtyChunkRecord(BinaryArchiveWriter& writer, const DirtySurfaceChunkDelta& chunk) {
    writer.writeScalar(chunk.chunkKey.hostColumnIndex);
    writer.writeScalar(chunk.chunkKey.chunkCoordinateEast);
    writer.writeScalar(chunk.chunkKey.chunkCoordinateNorth);
    writer.writeScalar(chunk.chunkKey.levelOfDetail);
    writer.writeScalar(chunk.dirtyGeneration);
    writer.writeScalar(chunk.lastModifiedSequenceIdentifier);
    writer.writeScalar(chunk.editFlags);

    const std::size_t cellCount = chunk.cellDeltas.size();
    std::vector<std::uint16_t> localCellIndices(cellCount);
    std::vector<std::uint16_t> materialConstituentIdentifiers(cellCount);
    std::vector<float> heightDeltasMeters(cellCount);
    std::vector<float> materialMassDeltasKilograms(cellCount);
    std::vector<float> thermalEnergyDeltasJoules(cellCount);
    std::vector<float> poreFluidMassDeltasKilograms(cellCount);
    std::vector<float> brittleDamageDeltas(cellCount);

    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = chunk.cellDeltas[index];
        localCellIndices[index] = cell.localCellIndex;
        materialConstituentIdentifiers[index] = cell.materialConstituentIdentifier;
        heightDeltasMeters[index] = cell.heightDeltaMeters;
        materialMassDeltasKilograms[index] = cell.materialMassDeltaKilograms;
        thermalEnergyDeltasJoules[index] = cell.thermalEnergyDeltaJoules;
        poreFluidMassDeltasKilograms[index] = cell.poreFluidMassDeltaKilograms;
        brittleDamageDeltas[index] = cell.brittleDamageDelta;
    }

    writer.writeScalar<std::uint32_t>(static_cast<std::uint32_t>(cellCount));
    writer.writeNumericVector(localCellIndices);
    writer.writeNumericVector(materialConstituentIdentifiers);
    writer.writeNumericVector(heightDeltasMeters);
    writer.writeNumericVector(materialMassDeltasKilograms);
    writer.writeNumericVector(thermalEnergyDeltasJoules);
    writer.writeNumericVector(poreFluidMassDeltasKilograms);
    writer.writeNumericVector(brittleDamageDeltas);
}

[[nodiscard]] std::expected<DirtySurfaceChunkDelta, std::string> readDirtyChunkRecord(BinaryArchiveReader& reader) {
    const detail::ReadScalarVisitor readScalar{reader};
    DirtySurfaceChunkDelta chunk{};
    std::uint32_t cellCount = 0U;
    if (auto status = detail::applyAllFields(readScalar, chunk.chunkKey.hostColumnIndex,
                                             chunk.chunkKey.chunkCoordinateEast, chunk.chunkKey.chunkCoordinateNorth,
                                             chunk.chunkKey.levelOfDetail, chunk.dirtyGeneration,
                                             chunk.lastModifiedSequenceIdentifier, chunk.editFlags, cellCount);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (cellCount > maximumDeltaCellsPerChunk) {
        return std::unexpected("Dirty surface chunk cell delta count exceeds supported limit");
    }

    std::vector<std::uint16_t> localCellIndices;
    std::vector<std::uint16_t> materialConstituentIdentifiers;
    std::vector<float> heightDeltasMeters;
    std::vector<float> materialMassDeltasKilograms;
    std::vector<float> thermalEnergyDeltasJoules;
    std::vector<float> poreFluidMassDeltasKilograms;
    std::vector<float> brittleDamageDeltas;
    const detail::ReadNumericVectorVisitor readVector{reader, cellCount};
    if (auto status = detail::applyAllFields(readVector, localCellIndices, materialConstituentIdentifiers,
                                             heightDeltasMeters, materialMassDeltasKilograms, thermalEnergyDeltasJoules,
                                             poreFluidMassDeltasKilograms, brittleDamageDeltas);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (localCellIndices.size() != cellCount || materialConstituentIdentifiers.size() != cellCount ||
        heightDeltasMeters.size() != cellCount || materialMassDeltasKilograms.size() != cellCount ||
        thermalEnergyDeltasJoules.size() != cellCount || poreFluidMassDeltasKilograms.size() != cellCount ||
        brittleDamageDeltas.size() != cellCount) {
        return std::unexpected("Dirty surface chunk SoA vector lengths disagree with cell count");
    }

    chunk.cellDeltas.resize(cellCount);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        chunk.cellDeltas[index] = SurfaceChunkCellDelta{
            .localCellIndex = localCellIndices[index],
            .materialConstituentIdentifier = materialConstituentIdentifiers[index],
            .heightDeltaMeters = heightDeltasMeters[index],
            .materialMassDeltaKilograms = materialMassDeltasKilograms[index],
            .thermalEnergyDeltaJoules = thermalEnergyDeltasJoules[index],
            .poreFluidMassDeltaKilograms = poreFluidMassDeltasKilograms[index],
            .brittleDamageDelta = brittleDamageDeltas[index],
        };
        if (!isFiniteCellDelta(chunk.cellDeltas[index])) {
            return std::unexpected("Non-finite cell delta quantity in dirty surface chunk");
        }
    }
    return chunk;
}

} // namespace

std::expected<std::vector<std::uint8_t>, std::string> serializeDirtyChunkDeltaFrame(const DirtyChunkDeltaFrame& frame) {
    if (frame.dirtyChunks.size() > maximumDeltaChunksPerFrame) {
        return std::unexpected("Dirty chunk count in delta frame exceeds supported limit");
    }
    std::size_t estimatedBytes = 512U + frame.appendedSurfaceEditDeltas.size() * 128U;
    for (const auto& chunk : frame.dirtyChunks) {
        if (chunk.cellDeltas.size() > maximumDeltaCellsPerChunk) {
            return std::unexpected("Dirty surface chunk cell delta count exceeds supported limit");
        }
        estimatedBytes += 64U + chunk.cellDeltas.size() * 24U;
    }

    BinaryArchiveWriter writer(estimatedBytes);
    writer.writeFixedByteArray(frame.planetIdentityHash);
    writer.writeScalar(frame.baseCheckpointStep);
    writer.writeScalar(frame.baseSnapshotRevision);
    writer.writeScalar(frame.deltaGeneration);
    writer.writeScalar<std::uint32_t>(static_cast<std::uint32_t>(frame.dirtyChunks.size()));
    for (const auto& chunk : frame.dirtyChunks) {
        writeDirtyChunkRecord(writer, chunk);
    }
    detail::writeSurfaceEditDeltaRecords(writer, frame.appendedSurfaceEditDeltas);

    writer.writeBoolean(frame.playerSession.has_value());
    if (frame.playerSession.has_value()) {
        const std::vector<std::uint8_t> sessionBytes = encodePlayerSessionBytes(*frame.playerSession);
        writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(sessionBytes.size()));
        writer.writeBytes(sessionBytes);
    }
    return writer.takeBuffer();
}

std::expected<DirtyChunkDeltaFrame, std::string> deserializeDirtyChunkDeltaFrame(
    std::span<const std::uint8_t> payloadBytes,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash) {
    BinaryArchiveReader reader(payloadBytes);
    const detail::ReadScalarVisitor readScalar{reader};
    DirtyChunkDeltaFrame frame{};
    std::uint32_t chunkCount = 0U;
    if (auto status = reader.readFixedByteArray(frame.planetIdentityHash); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (expectedPlanetIdentityHash.has_value() && frame.planetIdentityHash != *expectedPlanetIdentityHash) {
        return std::unexpected("Dirty chunk delta frame planet identity hash disagrees with archive");
    }
    if (auto status = detail::applyAllFields(readScalar, frame.baseCheckpointStep, frame.baseSnapshotRevision,
                                             frame.deltaGeneration, chunkCount);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (chunkCount > maximumDeltaChunksPerFrame) {
        return std::unexpected("Dirty chunk count in delta frame exceeds supported limit");
    }

    frame.dirtyChunks.reserve(chunkCount);
    for (std::uint32_t index = 0U; index < chunkCount; ++index) {
        auto chunk = readDirtyChunkRecord(reader);
        if (!chunk) {
            return std::unexpected(std::move(chunk.error()));
        }
        frame.dirtyChunks.push_back(std::move(*chunk));
    }
    if (auto status = detail::readSurfaceEditDeltaRecords(reader, frame.appendedSurfaceEditDeltas); !status) {
        return std::unexpected(std::move(status.error()));
    }

    bool hasPlayerSession = false;
    if (auto status = reader.readBoolean(hasPlayerSession); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (hasPlayerSession) {
        std::uint64_t sessionByteCount = 0U;
        if (auto status = reader.readScalar(sessionByteCount); !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (sessionByteCount == 0U || sessionByteCount > maximumPlayerSessionByteSize ||
            sessionByteCount > reader.remainingBytes()) {
            return std::unexpected("Corrupt embedded player session byte length in delta frame");
        }
        auto sessionSlice = reader.readSlice(static_cast<std::size_t>(sessionByteCount));
        if (!sessionSlice) {
            return std::unexpected(std::move(sessionSlice.error()));
        }
        auto decodedSession = decodePlayerSessionBytes(*sessionSlice, frame.planetIdentityHash);
        if (!decodedSession) {
            return std::unexpected(std::move(decodedSession.error()));
        }
        frame.playerSession = std::move(*decodedSession);
    }
    if (reader.remainingBytes() != 0U) {
        return std::unexpected("Unexpected trailing bytes in dirty chunk delta frame");
    }
    return frame;
}

std::expected<EncodedDeltaAutosaveRecord, std::string> encodeDeltaAutosaveRecordPacket(
    const DirtyChunkDeltaFrame& frame, int compressionLevel, const ZstdDictionaryCodec* compressionDictionary) {
    auto uncompressedBytes = serializeDirtyChunkDeltaFrame(frame);
    if (!uncompressedBytes) {
        return std::unexpected(std::move(uncompressedBytes.error()));
    }
    const ZSTD_CDict_s* const compiledDictionary =
        compressionDictionary != nullptr ? compressionDictionary->acquireCompressionDictionary(compressionLevel)
                                         : nullptr;
    auto compressedBytes = compressArchivePayload(*uncompressedBytes, compressionLevel, nullptr, compiledDictionary);
    if (!compressedBytes) {
        return std::unexpected(std::move(compressedBytes.error()));
    }

    std::uint32_t recordFlags = 0U;
    if (compiledDictionary != nullptr) {
        recordFlags |= deltaRecordFlagUsesSurfaceDictionary;
    }
    if (frame.playerSession.has_value()) {
        recordFlags |= deltaRecordFlagContainsPlayerSession;
    }

    const DeltaAutosaveRecordHeader recordHeader{
        .recordMagic = deltaAutosaveRecordMagic,
        .recordFlags = recordFlags,
        .deltaGeneration = frame.deltaGeneration,
        .compressedPayloadSizeBytes = static_cast<std::uint64_t>(compressedBytes->size()),
        .uncompressedPayloadSizeBytes = static_cast<std::uint64_t>(uncompressedBytes->size()),
        .compressedPayloadChecksum = computeArchiveChecksum(*compressedBytes),
    };
    const auto encodedHeader = encodeDeltaAutosaveRecordHeader(recordHeader);

    std::vector<std::uint8_t> packetBytes(encodedHeader.size() + compressedBytes->size());
    std::memcpy(packetBytes.data(), encodedHeader.data(), encodedHeader.size());
    std::memcpy(packetBytes.data() + encodedHeader.size(), compressedBytes->data(), compressedBytes->size());

    return EncodedDeltaAutosaveRecord{
        .header = recordHeader,
        .serializedRecordBytes = std::move(packetBytes),
        .usedSurfaceDictionary = compiledDictionary != nullptr,
    };
}

} // namespace derivean::engine::planetPersistence
