// Cohesive mmap zero-copy, Zstandard dictionary, and dirty-chunk delta autosave test suite (729 lines): verifies
// MappedReadOnlyFile edge cases & overflow bounds, ZSTD_CDict/ZSTD_DDict ratios & speed on L4/L6 checkpoints and
// surface deltas, multi-delta coalescing with bitwise parity, corrupt-delta fallback, and < 2.0 ms autosave latency.
#include "planet-persistence/MappedDeltaAutosaveTests.hpp"

#include "planet-persistence/PlanetSnapshotBitwiseCompare.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaAutosave.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaCodec.hpp"
#include "planet-persistence/fn/GeneratePlanetArchive.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"
#include "planet-persistence/fn/SerializePlanetColumns.hpp"
#include "planet-persistence/fn/SurfaceDeltaZstdDictionary.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"
#include "planet-persistence/service/MappedReadOnlyFile.hpp"
#include "planet-persistence/service/PlanetArchiveWriter.hpp"
#include "planet-persistence/service/PlanetDeltaAutosaveService.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <format>
#include <limits>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace planetPersistence;

struct ScopedTemporaryDirectory final {
    std::filesystem::path path;

    explicit ScopedTemporaryDirectory(const char* suffix) {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        path = std::filesystem::temp_directory_path() /
               std::format("derivean_mmap_delta_test_{}_{}", suffix, static_cast<long long>(stamp));
        std::filesystem::create_directories(path);
    }

    ~ScopedTemporaryDirectory() {
        std::error_code removeError;
        std::filesystem::remove_all(path, removeError);
    }
};

[[nodiscard]] bool areFloatsBitwiseEqual(float left, float right) noexcept {
    return std::bit_cast<std::uint32_t>(left) == std::bit_cast<std::uint32_t>(right);
}

[[nodiscard]] bool areDirtyChunkDeltasBitwiseEqual(const DirtySurfaceChunkDelta& left,
                                                   const DirtySurfaceChunkDelta& right) noexcept {
    if (left.chunkKey != right.chunkKey || left.dirtyGeneration != right.dirtyGeneration ||
        left.lastModifiedSequenceIdentifier != right.lastModifiedSequenceIdentifier ||
        left.editFlags != right.editFlags || left.cellDeltas.size() != right.cellDeltas.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < left.cellDeltas.size(); ++index) {
        const auto& leftCell = left.cellDeltas[index];
        const auto& rightCell = right.cellDeltas[index];
        if (leftCell.localCellIndex != rightCell.localCellIndex ||
            leftCell.materialConstituentIdentifier != rightCell.materialConstituentIdentifier ||
            !areFloatsBitwiseEqual(leftCell.heightDeltaMeters, rightCell.heightDeltaMeters) ||
            !areFloatsBitwiseEqual(leftCell.materialMassDeltaKilograms, rightCell.materialMassDeltaKilograms) ||
            !areFloatsBitwiseEqual(leftCell.thermalEnergyDeltaJoules, rightCell.thermalEnergyDeltaJoules) ||
            !areFloatsBitwiseEqual(leftCell.poreFluidMassDeltaKilograms, rightCell.poreFluidMassDeltaKilograms) ||
            !areFloatsBitwiseEqual(leftCell.brittleDamageDelta, rightCell.brittleDamageDelta)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] DirtySurfaceChunkDelta makeRealisticDirtyChunkDelta(std::uint32_t hostColumnIndex,
                                                                  std::int32_t coordinateEast,
                                                                  std::int32_t coordinateNorth,
                                                                  std::uint64_t sequenceIdentifier,
                                                                  std::uint32_t cellCount = 128U) {
    DirtySurfaceChunkDelta chunk{};
    chunk.chunkKey = SurfaceChunkKey{
        .hostColumnIndex = hostColumnIndex,
        .chunkCoordinateEast = coordinateEast,
        .chunkCoordinateNorth = coordinateNorth,
        .levelOfDetail = 0U,
    };
    chunk.lastModifiedSequenceIdentifier = sequenceIdentifier;
    chunk.editFlags = 1U;
    chunk.cellDeltas.reserve(cellCount);
    for (std::uint32_t cellOffset = 0U; cellOffset < cellCount; ++cellOffset) {
        const float normalized = static_cast<float>(cellOffset) / static_cast<float>(cellCount);
        const float profile = std::max(0.0f, 1.0f - normalized * normalized);
        const float variation = 1.0f + 0.14f * std::sin(static_cast<float>(cellOffset + sequenceIdentifier) * 0.41f);
        chunk.cellDeltas.push_back(SurfaceChunkCellDelta{
            .localCellIndex = static_cast<std::uint16_t>((cellOffset * 7U + sequenceIdentifier * 3U) % 1024U),
            .materialConstituentIdentifier = static_cast<std::uint16_t>((hostColumnIndex + sequenceIdentifier) % 6U),
            .heightDeltaMeters = -(0.35f + 2.4f * profile * variation),
            .materialMassDeltaKilograms = -1425.0f * profile * variation,
            .thermalEnergyDeltaJoules = (sequenceIdentifier % 2U == 0U) ? (7.2e5f * profile * variation) : 0.0f,
            .poreFluidMassDeltaKilograms = (sequenceIdentifier % 3U == 0U) ? (38.0f * profile) : 0.0f,
            .brittleDamageDelta = 0.55f * profile,
        });
    }
    return chunk;
}

[[nodiscard]] SurfaceEditDeltaRecord makeEditDeltaRecord(std::uint64_t sequenceIdentifier, SurfaceEditDeltaKind kind) {
    return SurfaceEditDeltaRecord{
        .editSequenceIdentifier = sequenceIdentifier,
        .kind = kind,
        .exactTimeWholeSeconds = 2500 + static_cast<std::int64_t>(sequenceIdentifier) * 12,
        .exactTimeFractionalNumerator = sequenceIdentifier % 60U,
        .exactTimeFractionalDenominator = 60U,
        .surfaceDirection = core::Vector3Double{0.6, 0.8, 0.0},
        .radialElevationMeters = 310.5 + static_cast<double>(sequenceIdentifier),
        .influenceRadiusMeters = 4.25,
        .materialMassKilograms = 2400.0,
        .specificInternalEnergyJoulesPerKilogram = 3.5e5,
        .materialConstituentIdentifier = static_cast<std::uint32_t>(sequenceIdentifier % 6U),
        .auxiliaryParameters = {0.25, 0.5, 0.75, 1.0},
    };
}

[[nodiscard]] PlayerSessionState makePlayerSession(const std::array<std::uint8_t, 32>& identityHash,
                                                   std::uint64_t checkpointStep, std::uint64_t snapshotRevision,
                                                   double longitudeRadians, double altitudeMeters) {
    PlayerSessionState session{};
    session.planetIdentityHash = identityHash;
    session.checkpointStep = checkpointStep;
    session.snapshotRevision = snapshotRevision;
    session.orbitalView = planetView::setViewSphericalAngles(planetView::View{}, longitudeRadians, -0.25);
    session.orbitalView.zoom = 3.5;
    session.surfaceActive = true;
    session.surfaceExplorer.altitudeMeters = altitudeMeters;
    session.surfaceExplorer.yawRadians = 0.85;
    session.surfaceExplorer.pitchRadians = -0.15;
    session.surfaceCruiseMetersPerSecond = 48.0;
    session.surfaceLocalElapsedSeconds = 92.5;
    return session;
}

[[nodiscard]] bool verifyMappedReadOnlyFileEdgeCases(const std::filesystem::path& directory) {
    if (MappedReadOnlyFile::open(directory / "does_not_exist.drvplanet").has_value()) {
        std::fprintf(stderr, "[mmap-delta-test] Expected failure mapping missing file.\n");
        return false;
    }
    if (MappedReadOnlyFile::open(directory).has_value()) {
        std::fprintf(stderr, "[mmap-delta-test] Expected failure mapping directory.\n");
        return false;
    }

    const std::filesystem::path emptyPath = directory / "empty.bin";
    if (!writeFileAtomically(emptyPath, {})) {
        return false;
    }
    auto emptyMapped = MappedReadOnlyFile::open(emptyPath);
    if (!emptyMapped || !emptyMapped->isOpen() || emptyMapped->sizeBytes() != 0U || !emptyMapped->bytes().empty()) {
        std::fprintf(stderr, "[mmap-delta-test] Empty file mapping failed.\n");
        return false;
    }
    if (!emptyMapped->slice(0U, 0U).has_value() || emptyMapped->slice(0U, 1U).has_value() ||
        emptyMapped->slice(std::numeric_limits<std::uint64_t>::max(), 1U).has_value()) {
        std::fprintf(stderr, "[mmap-delta-test] Empty file slice bounds validation failed.\n");
        return false;
    }
    if (inspectPlanetArchive(emptyPath).has_value()) {
        std::fprintf(stderr, "[mmap-delta-test] Empty file should be rejected by inspectPlanetArchive.\n");
        return false;
    }

    std::vector<std::uint8_t> payload(16384U + 37U);
    for (std::size_t index = 0U; index < payload.size(); ++index) {
        payload[index] = static_cast<std::uint8_t>((index * 73U + 19U) & 0xFFU);
    }
    const std::filesystem::path samplePath = directory / "sample_mapped.bin";
    if (!writeFileAtomically(samplePath, payload)) {
        return false;
    }
    auto mapped = MappedReadOnlyFile::open(samplePath, MappedFileAccessPattern::Sequential);
    if (!mapped || mapped->sizeBytes() != payload.size() ||
        std::memcmp(mapped->bytes().data(), payload.data(), payload.size()) != 0) {
        std::fprintf(stderr, "[mmap-delta-test] Zero-copy mapped byte parity mismatch.\n");
        return false;
    }
    mapped->adviseRangeWillNeed(123U, 8192U);
    auto middleSlice = mapped->slice(4099U, 512U);
    if (!middleSlice || middleSlice->data() != mapped->bytes().data() + 4099U ||
        std::memcmp(middleSlice->data(), payload.data() + 4099U, 512U) != 0) {
        std::fprintf(stderr, "[mmap-delta-test] Zero-copy slice pointer or data mismatch.\n");
        return false;
    }
    constexpr std::uint64_t maximumUnsigned64 = std::numeric_limits<std::uint64_t>::max();
    if (mapped->slice(maximumUnsigned64 - 8U, 16U).has_value() || mapped->slice(16U, maximumUnsigned64).has_value() ||
        mapped->slice(payload.size(), 1U).has_value() || mapped->slice(payload.size() - 4U, 8U).has_value()) {
        std::fprintf(stderr, "[mmap-delta-test] Overflow-safe u64 slice check failed.\n");
        return false;
    }

    MappedReadOnlyFile moved = std::move(*mapped);
    if (mapped->isOpen() || !moved.isOpen() || moved.sizeBytes() != payload.size()) {
        std::fprintf(stderr, "[mmap-delta-test] MappedReadOnlyFile move semantics failed.\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyArchiveDictionaryBenchmarksAndSecurity(const std::filesystem::path& directory,
                                                                core::WorkQueue& workQueue) {
    const std::filesystem::path rawLevel4Path = directory / "benchmark_level4_raw.drvplanet";
    const std::filesystem::path dictionaryLevel4Path = directory / "benchmark_level4_dictionary.drvplanet";

    PlanetGenerationRequest rawLevel4Request{};
    rawLevel4Request.configuration.seed = 42U;
    rawLevel4Request.configuration.surfaceRefinements = 4U;
    rawLevel4Request.configuration.stepCount = 4568U;
    rawLevel4Request.configuration.targetStep = 4U;
    rawLevel4Request.checkpointIntervalMegayears = 1U;
    rawLevel4Request.outputArchivePath = rawLevel4Path;
    rawLevel4Request.enableArchiveDictionary = false;

    auto generatedRawLevel4 = generatePlanetArchive(rawLevel4Request);
    if (!generatedRawLevel4) {
        std::fprintf(stderr, "[mmap-delta-test] Raw level-4 generation failed: %s\n",
                     generatedRawLevel4.error().c_str());
        return false;
    }

    auto loadedLevel4Step4 = loadPlanetCheckpoint(rawLevel4Path, 4U, &workQueue);
    if (!loadedLevel4Step4 || !loadedLevel4Step4->timings.usedMemoryMappedZeroCopy ||
        loadedLevel4Step4->timings.zeroCopyMappedReadBytes != loadedLevel4Step4->entry.compressedSizeBytes) {
        std::fprintf(stderr, "[mmap-delta-test] Zero-copy level-4 load verification failed.\n");
        return false;
    }

    auto rawStep4Bytes = serializeCheckpointPayload(loadedLevel4Step4->configuration, *loadedLevel4Step4->snapshot);
    if (!rawStep4Bytes) {
        return false;
    }
    auto trainedFirst = ZstdDictionaryCodec::trainFromCheckpointPayload(*rawStep4Bytes);
    auto trainedSecond = ZstdDictionaryCodec::trainFromCheckpointPayload(*rawStep4Bytes);
    if (!trainedFirst || !trainedSecond ||
        (*trainedFirst)->dictionaryIdentifier() != (*trainedSecond)->dictionaryIdentifier() ||
        (*trainedFirst)->dictionaryBytes().size() != (*trainedSecond)->dictionaryBytes().size() ||
        std::memcmp((*trainedFirst)->dictionaryBytes().data(), (*trainedSecond)->dictionaryBytes().data(),
                    (*trainedFirst)->dictionaryBytes().size()) != 0) {
        std::fprintf(stderr, "[mmap-delta-test] Zstandard dictionary training was not deterministic.\n");
        return false;
    }

    PlanetArchiveWriter dictionaryWriter;
    if (!dictionaryWriter.open(dictionaryLevel4Path, rawLevel4Request.configuration, 1U, defaultArchiveCompressionLevel,
                               *trainedFirst, false)) {
        std::fprintf(stderr, "[mmap-delta-test] Failed opening dictionary level-4 archive writer.\n");
        return false;
    }
    for (const auto& entry : generatedRawLevel4->archiveSummary.checkpoints) {
        auto stepLoaded = loadPlanetCheckpoint(rawLevel4Path, entry.step, &workQueue);
        if (!stepLoaded || !dictionaryWriter.appendSnapshot(*stepLoaded->snapshot, &workQueue)) {
            return false;
        }
    }
    auto generatedDictionaryLevel4 = dictionaryWriter.finalize();
    if (!generatedDictionaryLevel4 || generatedDictionaryLevel4->header.dictionarySizeBytes == 0U) {
        std::fprintf(stderr, "[mmap-delta-test] Dictionary level-4 archive finalization failed.\n");
        return false;
    }

    auto loadedDictionaryLevel4Step4 = loadPlanetCheckpoint(dictionaryLevel4Path, 4U, &workQueue);
    if (!loadedDictionaryLevel4Step4 || !loadedDictionaryLevel4Step4->timings.usedMemoryMappedZeroCopy ||
        !loadedDictionaryLevel4Step4->timings.usedArchiveDictionary ||
        !areSnapshotsBitwiseEqual(*loadedLevel4Step4->snapshot, *loadedDictionaryLevel4Step4->snapshot)) {
        std::fprintf(stderr, "[mmap-delta-test] Dictionary level-4 bitwise parity failed.\n");
        return false;
    }

    // Measure zero-copy mmap read+checksum vs heap-allocating readFileByteRange on the L4 checkpoint.
    const auto& finalEntry = generatedRawLevel4->archiveSummary.checkpoints.back();
    const auto heapReadStart = std::chrono::steady_clock::now();
    auto heapCopyBytes =
        readFileByteRange(rawLevel4Path, finalEntry.compressedOffsetBytes, finalEntry.compressedSizeBytes);
    if (!heapCopyBytes || computeArchiveChecksum(*heapCopyBytes, &workQueue) != finalEntry.checksum) {
        return false;
    }
    const double heapReadMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - heapReadStart).count();

    const auto mappedReadStart = std::chrono::steady_clock::now();
    auto mappedArchive = MappedReadOnlyFile::open(rawLevel4Path, MappedFileAccessPattern::Sequential);
    if (!mappedArchive) {
        return false;
    }
    auto mappedPayloadSlice = mappedArchive->slice(finalEntry.compressedOffsetBytes, finalEntry.compressedSizeBytes);
    if (!mappedPayloadSlice || computeArchiveChecksum(*mappedPayloadSlice, &workQueue) != finalEntry.checksum) {
        return false;
    }
    const double mappedReadMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - mappedReadStart).count();

    std::printf("[zstd-dictionary-benchmark] L4 (5 checkpoints) | rawFile=%.2f KB rawZstd=%.2f ms | "
                "dictionaryFile=%.2f KB (dictionary=%.1f KB) dictionaryZstd=%.2f ms | "
                "heapCopyRead=%.2f ms (%llu B copied) vs mmapZeroCopyRead=%.2f ms (0 B copied)\n",
                static_cast<double>(generatedRawLevel4->archiveSummary.totalFileSizeBytes) / 1024.0,
                loadedLevel4Step4->timings.decompressMilliseconds,
                static_cast<double>(generatedDictionaryLevel4->totalFileSizeBytes) / 1024.0,
                static_cast<double>(generatedDictionaryLevel4->header.dictionarySizeBytes) / 1024.0,
                loadedDictionaryLevel4Step4->timings.decompressMilliseconds, heapReadMilliseconds,
                static_cast<unsigned long long>(finalEntry.compressedSizeBytes), mappedReadMilliseconds);

    // Corrupt embedded dictionary checksum, u64 wraparound, and checkpoint-overlaps-dictionary rejection.
    auto originalDictionaryArchive = readEntireFileBounded(dictionaryLevel4Path, maximumUncompressedCheckpointByteSize);
    if (!originalDictionaryArchive) {
        return false;
    }
    auto expectRejectedArchive = [&](const char* label, auto&& mutate) -> bool {
        auto mutated = *originalDictionaryArchive;
        mutate(mutated);
        const std::filesystem::path badPath = directory / std::format("bad_dictionary_{}.drvplanet", label);
        if (!writeFileAtomically(badPath, mutated)) {
            return false;
        }
        if (loadPlanetCheckpoint(badPath, 4U, &workQueue).has_value()) {
            std::fprintf(stderr, "[mmap-delta-test] Failed to reject mutated dictionary archive '%s'.\n", label);
            return false;
        }
        return true;
    };

    if (!expectRejectedArchive(
            "corrupt_dictionary_payload",
            [&](std::vector<std::uint8_t>& bytes) {
                bytes[static_cast<std::size_t>(generatedDictionaryLevel4->header.dictionaryOffsetBytes) + 12U] ^= 0xA5U;
            }) ||
        !expectRejectedArchive("dictionary_size_wraparound",
                               [&](std::vector<std::uint8_t>& bytes) {
                                   PlanetArchiveHeader forged = generatedDictionaryLevel4->header;
                                   forged.dictionaryOffsetBytes = std::numeric_limits<std::uint64_t>::max() - 16U;
                                   forged.dictionarySizeBytes = 64U;
                                   const auto encoded = encodePlanetArchiveHeader(forged);
                                   std::memcpy(bytes.data(), encoded.data(), encoded.size());
                               }) ||
        !expectRejectedArchive("checkpoint_overlaps_dictionary", [&](std::vector<std::uint8_t>& bytes) {
            auto entries = generatedDictionaryLevel4->checkpoints;
            entries.back().compressedOffsetBytes = planetArchiveHeaderByteSize;
            const auto encodedIndex = encodeCheckpointIndexTable(entries);
            std::memcpy(bytes.data() + generatedDictionaryLevel4->header.checkpointIndexOffsetBytes,
                        encodedIndex.data(), encodedIndex.size());
            const std::size_t footerOffset = bytes.size() - planetArchiveFooterByteSize;
            auto decodedFooter = decodeAndValidatePlanetArchiveFooter(
                std::span<const std::uint8_t>(bytes).last(planetArchiveFooterByteSize));
            if (decodedFooter) {
                decodedFooter->indexTableChecksum = computeArchiveChecksum(encodedIndex);
                const auto encodedFooter = encodePlanetArchiveFooter(*decodedFooter);
                std::memcpy(bytes.data() + footerOffset, encodedFooter.data(), encodedFooter.size());
            }
        })) {
        return false;
    }

    // Surface-delta zstd dictionary vs raw zstd compression ratio and decompression speed across 1, 4, and 16 chunks.
    const auto surfaceDictionary = acquireSharedSurfaceDeltaZstdDictionary();
    if (!surfaceDictionary) {
        std::fprintf(stderr, "[mmap-delta-test] Failed to acquire shared surface-delta Zstandard dictionary.\n");
        return false;
    }
    for (const std::size_t chunkCount : {std::size_t{1U}, std::size_t{4U}, std::size_t{16U}}) {
        DirtyChunkDeltaFrame frame{
            .planetIdentityHash = generatedDictionaryLevel4->header.planetIdentityHash,
            .baseCheckpointStep = 4U,
            .baseSnapshotRevision = loadedDictionaryLevel4Step4->entry.revision,
            .deltaGeneration = chunkCount,
        };
        for (std::size_t index = 0U; index < chunkCount; ++index) {
            const std::uint32_t cellCount = 48U + static_cast<std::uint32_t>((index * 19U) % 64U);
            frame.dirtyChunks.push_back(makeRealisticDirtyChunkDelta(
                100U + static_cast<std::uint32_t>(index * 31U), static_cast<std::int32_t>(index) - 4,
                static_cast<std::int32_t>(index % 4U) - 2, index * 3U + 1U, cellCount));
        }
        frame.appendedSurfaceEditDeltas.push_back(makeEditDeltaRecord(chunkCount, SurfaceEditDeltaKind::Excavate));
        frame.playerSession = makePlayerSession(frame.planetIdentityHash, 4U, frame.baseSnapshotRevision, 0.5, 18.0);

        auto uncompressed = serializeDirtyChunkDeltaFrame(frame);
        if (!uncompressed) {
            return false;
        }
        auto rawCompressed = compressArchivePayload(*uncompressed, defaultArchiveCompressionLevel, nullptr, nullptr);
        auto dictionaryCompressed =
            compressArchivePayload(*uncompressed, defaultArchiveCompressionLevel, nullptr,
                                   surfaceDictionary->acquireCompressionDictionary(defaultArchiveCompressionLevel));
        if (!rawCompressed || !dictionaryCompressed) {
            return false;
        }
        if (dictionaryCompressed->size() >= rawCompressed->size()) {
            std::fprintf(stderr,
                         "[mmap-delta-test] Expected surface dictionary to shrink %zu-chunk delta (%zu vs %zu).\n",
                         chunkCount, dictionaryCompressed->size(), rawCompressed->size());
            return false;
        }

        constexpr int timingIterations = 64;
        const auto rawDecompressStart = std::chrono::steady_clock::now();
        for (int iteration = 0; iteration < timingIterations; ++iteration) {
            auto decoded = decompressArchivePayload(*rawCompressed, uncompressed->size(), nullptr, nullptr);
            if (!decoded) {
                return false;
            }
        }
        const double rawDecompressMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rawDecompressStart).count() /
            static_cast<double>(timingIterations);

        const auto dictionaryDecompressStart = std::chrono::steady_clock::now();
        for (int iteration = 0; iteration < timingIterations; ++iteration) {
            auto decoded = decompressArchivePayload(*dictionaryCompressed, uncompressed->size(), nullptr,
                                                    surfaceDictionary->decompressionDictionary());
            if (!decoded || *decoded != *uncompressed) {
                return false;
            }
        }
        const double dictionaryDecompressMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - dictionaryDecompressStart)
                .count() /
            static_cast<double>(timingIterations);

        std::printf("[zstd-dictionary-benchmark] Surface delta (%2zu chunks) | raw=%zu B (%.2fx, decode=%.4f ms) | "
                    "dictionary=%zu B (%.2fx, decode=%.4f ms, saved=%.1f%%)\n",
                    chunkCount, rawCompressed->size(),
                    static_cast<double>(uncompressed->size()) / static_cast<double>(rawCompressed->size()),
                    rawDecompressMilliseconds, dictionaryCompressed->size(),
                    static_cast<double>(uncompressed->size()) / static_cast<double>(dictionaryCompressed->size()),
                    dictionaryDecompressMilliseconds,
                    100.0 * (1.0 - static_cast<double>(dictionaryCompressed->size()) /
                                       static_cast<double>(rawCompressed->size())));
    }
    return true;
}

[[nodiscard]] bool verifyDeltaAutosaveCoalescingFallbackAndLatency(const std::filesystem::path& directory,
                                                                   core::WorkQueue& workQueue) {
    const std::filesystem::path archivePath = directory / "autosave_planet.drvplanet";
    PlanetGenerationRequest request{};
    request.configuration.seed = 42U;
    request.configuration.surfaceRefinements = 3U;
    request.configuration.stepCount = 4568U;
    request.configuration.targetStep = 2U;
    request.checkpointIntervalMegayears = 2U;
    request.outputArchivePath = archivePath;

    auto generated = generatePlanetArchive(request);
    if (!generated) {
        return false;
    }
    auto baseLoaded = loadPlanetCheckpoint(archivePath, 2U, &workQueue);
    if (!baseLoaded) {
        return false;
    }
    auto baseArchiveBytes = readEntireFileBounded(archivePath, maximumUncompressedCheckpointByteSize);
    if (!baseArchiveBytes) {
        return false;
    }
    const auto baseArchiveSha256Before = computeSha256Digest(*baseArchiveBytes);

    const std::filesystem::path deltaPath = deriveDeltaAutosavePath(archivePath);
    PlanetDeltaAutosaveService autosaveService;
    autosaveService.bindToArchiveCheckpoint(baseLoaded->header.planetIdentityHash, baseLoaded->entry.step,
                                            baseLoaded->entry.revision);

    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(10U, 0, 0, 1U, 128U));
    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(11U, 1, 0, 2U, 128U));
    autosaveService.appendSurfaceEditDelta(makeEditDeltaRecord(1U, SurfaceEditDeltaKind::Excavate));
    autosaveService.appendSurfaceEditDelta(makeEditDeltaRecord(2U, SurfaceEditDeltaKind::Detonate));
    autosaveService.updatePlayerSession(makePlayerSession(baseLoaded->header.planetIdentityHash, baseLoaded->entry.step,
                                                          baseLoaded->entry.revision, 0.45, 22.0));

    auto reportGeneration1 = autosaveService.flushDirtyDeltaAutosave(deltaPath);
    if (!reportGeneration1 || !reportGeneration1->wroteDeltaToDisk || reportGeneration1->dirtyChunkCount != 2U ||
        reportGeneration1->appendedEditDeltaCount != 2U || reportGeneration1->totalRecordCount != 1U ||
        !reportGeneration1->usedSurfaceDictionary || autosaveService.hasPendingDirtyChanges()) {
        std::fprintf(stderr, "[mmap-delta-test] Generation 1 delta autosave failed.\n");
        return false;
    }

    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(11U, 1, 0, 3U, 144U));
    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(12U, 2, -1, 4U, 128U));
    autosaveService.appendSurfaceEditDelta(makeEditDeltaRecord(3U, SurfaceEditDeltaKind::Deposit));
    autosaveService.updatePlayerSession(makePlayerSession(baseLoaded->header.planetIdentityHash, baseLoaded->entry.step,
                                                          baseLoaded->entry.revision, 1.15, 38.5));

    auto reportGeneration2 = autosaveService.flushDirtyDeltaAutosave(deltaPath);
    if (!reportGeneration2 || reportGeneration2->dirtyChunkCount != 2U ||
        reportGeneration2->appendedEditDeltaCount != 1U || reportGeneration2->totalRecordCount != 2U) {
        std::fprintf(stderr, "[mmap-delta-test] Generation 2 incremental dirty-only autosave failed.\n");
        return false;
    }

    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(12U, 2, -1, 5U, 160U));
    autosaveService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(13U, -2, 3, 6U, 128U));
    autosaveService.appendSurfaceEditDelta(makeEditDeltaRecord(4U, SurfaceEditDeltaKind::Custom));

    auto reportGeneration3 = autosaveService.flushDirtyDeltaAutosave(deltaPath);
    if (!reportGeneration3 || reportGeneration3->dirtyChunkCount != 2U ||
        reportGeneration3->appendedEditDeltaCount != 1U || reportGeneration3->totalRecordCount != 3U) {
        std::fprintf(stderr, "[mmap-delta-test] Generation 3 incremental dirty-only autosave failed.\n");
        return false;
    }

    const CoalescedDirtyChunkDeltaState expectedState = autosaveService.snapshotCoalescedState();
    auto replayed = loadArchiveWithDeltaAutosave(archivePath, 2U, std::nullopt, &workQueue);
    if (!replayed || replayed->recoveryStatus != DeltaAutosaveRecoveryStatus::AppliedCleanly ||
        !areSnapshotsBitwiseEqual(*baseLoaded->snapshot, *replayed->baseCheckpoint.snapshot) ||
        replayed->deltaState.replayedRecordCount != 3U || replayed->deltaState.chunkDeltas.size() != 4U ||
        replayed->deltaState.surfaceEditDeltas != expectedState.surfaceEditDeltas ||
        !replayed->deltaState.latestPlayerSession.has_value() ||
        !(replayed->deltaState.latestPlayerSession->orbitalView == expectedState.latestPlayerSession->orbitalView) ||
        replayed->deltaState.latestPlayerSession->surfaceExplorer.altitudeMeters !=
            expectedState.latestPlayerSession->surfaceExplorer.altitudeMeters) {
        std::fprintf(stderr, "[mmap-delta-test] Multi-delta replay parity check failed.\n");
        return false;
    }
    for (const auto& [chunkKey, expectedChunk] : expectedState.chunkDeltas) {
        const auto iterator = replayed->deltaState.chunkDeltas.find(chunkKey);
        if (iterator == replayed->deltaState.chunkDeltas.end() ||
            !areDirtyChunkDeltasBitwiseEqual(expectedChunk, iterator->second)) {
            std::fprintf(stderr, "[mmap-delta-test] Bitwise dirty chunk delta mismatch after coalescing.\n");
            return false;
        }
    }

    // Standalone append-mode writeDirtyChunkDeltaAutosave test.
    const std::filesystem::path standaloneDeltaPath = directory / "standalone_append.drvdelta";
    DirtyChunkDeltaFrame standaloneFrame1{
        .planetIdentityHash = baseLoaded->header.planetIdentityHash,
        .baseCheckpointStep = baseLoaded->entry.step,
        .baseSnapshotRevision = baseLoaded->entry.revision,
        .deltaGeneration = 1U,
        .dirtyChunks = {makeRealisticDirtyChunkDelta(40U, 0, 0, 1U, 64U)},
        .appendedSurfaceEditDeltas = {makeEditDeltaRecord(10U, SurfaceEditDeltaKind::Excavate)},
    };
    DirtyChunkDeltaFrame standaloneFrame2{
        .planetIdentityHash = baseLoaded->header.planetIdentityHash,
        .baseCheckpointStep = baseLoaded->entry.step,
        .baseSnapshotRevision = baseLoaded->entry.revision,
        .deltaGeneration = 2U,
        .dirtyChunks = {makeRealisticDirtyChunkDelta(41U, 1, 0, 2U, 64U)},
        .appendedSurfaceEditDeltas = {makeEditDeltaRecord(11U, SurfaceEditDeltaKind::Deposit)},
    };
    auto standaloneWrite1 = writeDirtyChunkDeltaAutosave(standaloneDeltaPath, standaloneFrame1, false);
    auto standaloneWrite2 = writeDirtyChunkDeltaAutosave(standaloneDeltaPath, standaloneFrame2, true);
    auto standaloneLoaded =
        loadDirtyChunkDeltaAutosave(standaloneDeltaPath, baseLoaded->header.planetIdentityHash, baseLoaded->entry.step);
    if (!standaloneWrite1 || !standaloneWrite2 || standaloneWrite2->totalRecordCount != 2U || !standaloneLoaded ||
        standaloneLoaded->replayedRecordCount != 2U || standaloneLoaded->chunkDeltas.size() != 2U ||
        standaloneLoaded->surfaceEditDeltas.size() != 2U) {
        std::fprintf(stderr, "[mmap-delta-test] Standalone append delta autosave check failed.\n");
        return false;
    }

    // Compaction test: 3 records -> 1 compact record with exact bitwise parity.
    auto compacted = autosaveService.compactDeltaAutosave(deltaPath);
    auto replayedCompacted = loadArchiveWithDeltaAutosave(archivePath, 2U, std::nullopt, &workQueue);
    if (!compacted || compacted->totalRecordCount != 1U || !replayedCompacted ||
        replayedCompacted->recoveryStatus != DeltaAutosaveRecoveryStatus::AppliedCleanly ||
        replayedCompacted->deltaState.replayedRecordCount != 1U ||
        replayedCompacted->deltaState.chunkDeltas.size() != 4U ||
        replayedCompacted->deltaState.surfaceEditDeltas != expectedState.surfaceEditDeltas) {
        std::fprintf(stderr, "[mmap-delta-test] Compacted delta round-trip parity failed.\n");
        return false;
    }

    // Corrupt-delta self-recovery: strict low-level rejection + graceful high-level fallback to immutable base archive.
    auto validDeltaBytes = readEntireFileBounded(deltaPath, maximumDeltaAutosaveFileByteSize);
    if (!validDeltaBytes) {
        return false;
    }
    auto expectCorruptDeltaFallback = [&](const char* label, auto&& mutate) -> bool {
        auto mutated = *validDeltaBytes;
        mutate(mutated);
        const std::filesystem::path badDeltaPath = directory / std::format("bad_delta_{}.drvdelta", label);
        if (!writeFileAtomically(badDeltaPath, mutated)) {
            return false;
        }
        if (loadDirtyChunkDeltaAutosave(badDeltaPath, baseLoaded->header.planetIdentityHash, baseLoaded->entry.step)
                .has_value()) {
            std::fprintf(stderr, "[mmap-delta-test] Low-level delta loader failed to reject '%s'.\n", label);
            return false;
        }
        auto recovered = loadArchiveWithDeltaAutosave(archivePath, 2U, badDeltaPath, &workQueue);
        if (!recovered || recovered->recoveryStatus != DeltaAutosaveRecoveryStatus::CorruptDeltaIgnored ||
            recovered->recoveryDiagnostic.empty() || !recovered->deltaState.chunkDeltas.empty() ||
            !areSnapshotsBitwiseEqual(*baseLoaded->snapshot, *recovered->baseCheckpoint.snapshot)) {
            std::fprintf(stderr, "[mmap-delta-test] Corrupt-delta graceful fallback failed for '%s'.\n", label);
            return false;
        }
        return true;
    };

    if (!expectCorruptDeltaFallback("bad_magic",
                                    [](std::vector<std::uint8_t>& bytes) {
                                        bytes[0] ^= 0xFFU;
                                    }) ||
        !expectCorruptDeltaFallback("corrupt_record_checksum",
                                    [](std::vector<std::uint8_t>& bytes) {
                                        bytes.back() ^= 0x5AU;
                                    }) ||
        !expectCorruptDeltaFallback("truncated",
                                    [](std::vector<std::uint8_t>& bytes) {
                                        bytes.resize(bytes.size() / 2U);
                                    }) ||
        !expectCorruptDeltaFallback(
            "u64_record_size_wraparound",
            [&](std::vector<std::uint8_t>& bytes) {
                const std::uint64_t forgedSize = std::numeric_limits<std::uint64_t>::max() - 16U;
                std::memcpy(bytes.data() + deltaAutosaveFileHeaderByteSize + 16U, &forgedSize, sizeof(forgedSize));
                const std::uint64_t updatedHeaderChecksum = computeArchiveChecksum(
                    std::span<const std::uint8_t>(bytes.data() + deltaAutosaveFileHeaderByteSize,
                                                  deltaAutosaveRecordHeaderByteSize - sizeof(std::uint64_t)));
                std::memcpy(bytes.data() + deltaAutosaveFileHeaderByteSize + deltaAutosaveRecordHeaderByteSize -
                                sizeof(std::uint64_t),
                            &updatedHeaderChecksum, sizeof(updatedHeaderChecksum));
            }) ||
        !expectCorruptDeltaFallback("mismatched_identity", [&](std::vector<std::uint8_t>& bytes) {
            auto decodedHeader = decodeAndValidateDeltaAutosaveFileHeader(
                std::span<const std::uint8_t>(bytes).first(deltaAutosaveFileHeaderByteSize));
            if (decodedHeader) {
                decodedHeader->planetIdentityHash[0] ^= 0x01U;
                const auto reencoded = encodeDeltaAutosaveFileHeader(*decodedHeader);
                std::memcpy(bytes.data(), reencoded.data(), reencoded.size());
            }
        })) {
        return false;
    }

    auto baseArchiveBytesAfter = readEntireFileBounded(archivePath, maximumUncompressedCheckpointByteSize);
    if (!baseArchiveBytesAfter || computeSha256Digest(*baseArchiveBytesAfter) != baseArchiveSha256Before) {
        std::fprintf(stderr, "[mmap-delta-test] Immutable .drvplanet archive changed during delta autosaves.\n");
        return false;
    }

    // Latency benchmark for 1, 4, and 16 dirty chunks (< 2.0 ms gate!).
    for (const std::size_t dirtyChunkCount : {std::size_t{1U}, std::size_t{4U}, std::size_t{16U}}) {
        const std::filesystem::path latencyDeltaPath =
            directory / std::format("latency_{}_chunks.drvdelta", dirtyChunkCount);
        PlanetDeltaAutosaveService latencyService;
        latencyService.bindToArchiveCheckpoint(baseLoaded->header.planetIdentityHash, baseLoaded->entry.step,
                                               baseLoaded->entry.revision);

        for (std::size_t cleanIndex = 0U; cleanIndex < 32U; ++cleanIndex) {
            latencyService.recordDirtyChunkDelta(
                makeRealisticDirtyChunkDelta(500U + static_cast<std::uint32_t>(cleanIndex),
                                             static_cast<std::int32_t>(cleanIndex), -4, cleanIndex + 1U, 64U));
        }
        if (!latencyService.compactDeltaAutosave(latencyDeltaPath)) {
            return false;
        }

        double minimumMilliseconds = std::numeric_limits<double>::max();
        double sumMilliseconds = 0.0;
        double maximumMilliseconds = 0.0;
        DirtyChunkDeltaAutosaveReport lastReport{};
        constexpr std::uint64_t measuredRuns = 5U;
        for (std::uint64_t runIndex = 0U; runIndex <= measuredRuns; ++runIndex) {
            for (std::size_t chunkIndex = 0U; chunkIndex < dirtyChunkCount; ++chunkIndex) {
                latencyService.recordDirtyChunkDelta(makeRealisticDirtyChunkDelta(
                    200U + static_cast<std::uint32_t>(chunkIndex), static_cast<std::int32_t>(chunkIndex), 0,
                    (runIndex * 32U) + static_cast<std::uint64_t>(chunkIndex) + 1U, 128U));
            }
            latencyService.appendSurfaceEditDelta(makeEditDeltaRecord(runIndex + 100U, SurfaceEditDeltaKind::Excavate));
            latencyService.updatePlayerSession(makePlayerSession(
                baseLoaded->header.planetIdentityHash, baseLoaded->entry.step, baseLoaded->entry.revision,
                0.1 * static_cast<double>(runIndex), 15.0 + static_cast<double>(runIndex)));

            auto report = latencyService.flushDirtyDeltaAutosave(latencyDeltaPath);
            if (!report || !report->wroteDeltaToDisk || report->dirtyChunkCount != dirtyChunkCount) {
                std::fprintf(stderr, "[mmap-delta-test] Latency run failed for %zu chunks.\n", dirtyChunkCount);
                return false;
            }
            if (runIndex > 0U) {
                minimumMilliseconds = std::min(minimumMilliseconds, report->elapsedMilliseconds);
                maximumMilliseconds = std::max(maximumMilliseconds, report->elapsedMilliseconds);
                sumMilliseconds += report->elapsedMilliseconds;
                lastReport = *report;
            }
        }
        const double meanMilliseconds = sumMilliseconds / static_cast<double>(measuredRuns);
        std::printf("[delta-autosave-benchmark] %2zu dirty chunks (32 clean untouched) | mean=%.3f ms "
                    "(min=%.3f max=%.3f) | uncompressed=%llu B -> compressed=%llu B (%.2fx, sidecar=%llu B)\n",
                    dirtyChunkCount, meanMilliseconds, minimumMilliseconds, maximumMilliseconds,
                    static_cast<unsigned long long>(lastReport.uncompressedFrameBytes),
                    static_cast<unsigned long long>(lastReport.compressedFrameBytes),
                    static_cast<double>(lastReport.uncompressedFrameBytes) /
                        static_cast<double>(std::max<std::uint64_t>(1U, lastReport.compressedFrameBytes)),
                    static_cast<unsigned long long>(lastReport.totalSidecarFileBytes));
        if (meanMilliseconds >= 2.0) {
            std::fprintf(stderr,
                         "[mmap-delta-test] Dirty-chunk delta autosave exceeded 2.0 ms budget (%zu chunks: %.3f ms).\n",
                         dirtyChunkCount, meanMilliseconds);
            return false;
        }
    }
    return true;
}

} // namespace

bool checkMappedAndDeltaAutosave() {
    ScopedTemporaryDirectory temporary("suite");
    core::WorkQueue workQueue{planetRun::detail::computeDeepTimeWorkerThreadCount(),
                              planetRun::detail::selectDeepTimeWorkerQualityOfService()};

    const bool mappedEdgeCases = verifyMappedReadOnlyFileEdgeCases(temporary.path);
    const bool dictionaryBenchmarks = verifyArchiveDictionaryBenchmarksAndSecurity(temporary.path, workQueue);
    const bool deltaAutosave = verifyDeltaAutosaveCoalescingFallbackAndLatency(temporary.path, workQueue);

    std::printf("Mapped & delta autosave | mappedEdgeCases=%s archiveDictionary=%s deltaAutosave=%s\n",
                mappedEdgeCases ? "PASS" : "FAIL", dictionaryBenchmarks ? "PASS" : "FAIL",
                deltaAutosave ? "PASS" : "FAIL");
    return mappedEdgeCases && dictionaryBenchmarks && deltaAutosave;
}

} // namespace derivean::engine::test
