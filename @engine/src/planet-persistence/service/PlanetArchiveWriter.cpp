#include "planet-persistence/service/PlanetArchiveWriter.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"

#include <cstring>
#include <format>
#include <system_error>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] std::FILE* openBinaryWriteStream(const std::filesystem::path& filePath) noexcept {
#ifdef _WIN32
    std::FILE* rawHandle = nullptr;
    if (_wfopen_s(&rawHandle, filePath.c_str(), L"w+b") != 0) {
        return nullptr;
    }
    return rawHandle;
#else
    return std::fopen(filePath.c_str(), "w+b");
#endif
}

[[nodiscard]] bool seekStreamStart(std::FILE* fileHandle) noexcept {
#ifdef _WIN32
    return _fseeki64(fileHandle, 0, SEEK_SET) == 0;
#else
    return fseeko(fileHandle, 0, SEEK_SET) == 0;
#endif
}

} // namespace

PlanetArchiveWriter::~PlanetArchiveWriter() noexcept {
    abort();
}

std::expected<void, std::string> PlanetArchiveWriter::open(const std::filesystem::path& outputArchivePath,
                                                           const planetRun::Configuration& configuration,
                                                           std::uint64_t checkpointIntervalMegayears,
                                                           int compressionLevel) {
    abort();
    if (auto validConfiguration = planetRun::checkConfiguration(configuration); !validConfiguration) {
        return std::unexpected(std::move(validConfiguration.error()));
    }
    if (outputArchivePath.empty()) {
        return std::unexpected("Planet archive output path cannot be empty");
    }

    const std::filesystem::path parentDirectory = outputArchivePath.parent_path();
    if (!parentDirectory.empty()) {
        std::error_code directoryError;
        std::filesystem::create_directories(parentDirectory, directoryError);
        if (directoryError) {
            return std::unexpected(std::format("Failed to create archive directory '{}': {}", parentDirectory.string(),
                                               directoryError.message()));
        }
    }

    destinationPath_ = outputArchivePath;
    temporaryPath_ = createSiblingTemporaryFilePath(outputArchivePath);
    fileHandle_ = openBinaryWriteStream(temporaryPath_);
    if (fileHandle_ == nullptr) {
        temporaryPath_.clear();
        destinationPath_.clear();
        return std::unexpected(
            std::format("Failed to create temporary archive file for '{}'", outputArchivePath.string()));
    }

    compressionLevel_ = compressionLevel;
    checkpoints_.clear();
    header_ = PlanetArchiveHeader{
        .formatMagic = planetArchiveFormatMagic,
        .formatVersion = planetArchiveFormatVersion,
        .simulationVersion = planetRun::planetSimulationVersion,
        .initializationVersion = simulation::planetColumns::planetColumnsInitializationVersion,
        .surfaceRefinements = configuration.surfaceRefinements,
        .seed = configuration.seed,
        .stepCount = configuration.stepCount,
        .checkpointIntervalMegayears = checkpointIntervalMegayears,
        .planetIdentityHash = computePlanetIdentityHash(configuration, planetRun::planetSimulationVersion,
                                                        simulation::planetColumns::planetColumnsInitializationVersion),
        .configuration = configuration,
        .checkpointIndexOffsetBytes = planetArchiveHeaderByteSize,
        .checkpointCount = 0U,
        .headerFlags = 0U,
    };

    const std::array<std::uint8_t, planetArchiveHeaderByteSize> placeholderHeader{};
    if (std::fwrite(placeholderHeader.data(), 1U, placeholderHeader.size(), fileHandle_) != placeholderHeader.size()) {
        abort();
        return std::unexpected("Failed to reserve header space in temporary planet archive");
    }
    currentOffsetBytes_ = planetArchiveHeaderByteSize;
    return {};
}

std::expected<PlanetArchiveCheckpointEntry, std::string> PlanetArchiveWriter::appendSnapshot(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue) {
    if (fileHandle_ == nullptr) {
        return std::unexpected("Planet archive writer is not open");
    }
    auto captured = captureCompressedPlanetCheckpoint(header_.configuration, snapshot, compressionLevel_, workQueue);
    if (!captured) {
        return std::unexpected(std::move(captured.error()));
    }
    return appendCapturedCheckpoint(*captured);
}

std::expected<PlanetArchiveCheckpointEntry, std::string> PlanetArchiveWriter::appendCapturedCheckpoint(
    const CapturedPlanetCheckpoint& capturedCheckpoint) {
    if (fileHandle_ == nullptr) {
        return std::unexpected("Planet archive writer is not open");
    }
    if (checkpoints_.size() >= maximumArchiveCheckpointCount) {
        return std::unexpected("Planet archive checkpoint count exceeds supported limit");
    }
    if (!capturedCheckpoint.compressedPayload || capturedCheckpoint.compressedPayload->empty()) {
        return std::unexpected("Cannot append empty compressed checkpoint payload");
    }

    const std::size_t payloadSize = capturedCheckpoint.compressedPayload->size();
    if (std::fwrite(capturedCheckpoint.compressedPayload->data(), 1U, payloadSize, fileHandle_) != payloadSize) {
        return std::unexpected("Failed to write compressed checkpoint bytes to planet archive");
    }

    PlanetArchiveCheckpointEntry entry = capturedCheckpoint.entry;
    entry.compressedOffsetBytes = currentOffsetBytes_;
    entry.compressedSizeBytes = static_cast<std::uint64_t>(payloadSize);
    currentOffsetBytes_ += entry.compressedSizeBytes;
    checkpoints_.push_back(entry);
    return entry;
}

std::expected<PlanetArchiveSummary, std::string> PlanetArchiveWriter::finalize() {
    if (fileHandle_ == nullptr) {
        return std::unexpected("Planet archive writer is not open");
    }
    if (checkpoints_.empty()) {
        abort();
        return std::unexpected("Cannot finalize a planet archive with zero checkpoints");
    }

    const std::uint64_t indexOffsetBytes = currentOffsetBytes_;
    const std::vector<std::uint8_t> indexTableBytes = encodeCheckpointIndexTable(checkpoints_);
    if (std::fwrite(indexTableBytes.data(), 1U, indexTableBytes.size(), fileHandle_) != indexTableBytes.size()) {
        abort();
        return std::unexpected("Failed to write checkpoint index table to planet archive");
    }
    currentOffsetBytes_ += static_cast<std::uint64_t>(indexTableBytes.size());

    const PlanetArchiveFooter footer{
        .checkpointIndexOffsetBytes = indexOffsetBytes,
        .checkpointCount = static_cast<std::uint32_t>(checkpoints_.size()),
        .reservedPadding = 0U,
        .indexTableChecksum = computeArchiveChecksum(indexTableBytes),
        .footerMagic = planetArchiveFooterMagic,
    };
    const auto footerBytes = encodePlanetArchiveFooter(footer);
    if (std::fwrite(footerBytes.data(), 1U, footerBytes.size(), fileHandle_) != footerBytes.size()) {
        abort();
        return std::unexpected("Failed to write footer to planet archive");
    }
    currentOffsetBytes_ += static_cast<std::uint64_t>(footerBytes.size());

    header_.checkpointIndexOffsetBytes = indexOffsetBytes;
    header_.checkpointCount = static_cast<std::uint32_t>(checkpoints_.size());
    const auto finalizedHeaderBytes = encodePlanetArchiveHeader(header_);
    if (!seekStreamStart(fileHandle_) || std::fwrite(finalizedHeaderBytes.data(), 1U, finalizedHeaderBytes.size(),
                                                     fileHandle_) != finalizedHeaderBytes.size()) {
        abort();
        return std::unexpected("Failed to write finalized header to planet archive");
    }

    if (auto flushed = flushFileStreamToStorage(fileHandle_); !flushed) {
        abort();
        return std::unexpected(std::move(flushed.error()));
    }
    std::fclose(fileHandle_);
    fileHandle_ = nullptr;

    if (auto replaced = replaceFileAtomically(temporaryPath_, destinationPath_); !replaced) {
        std::error_code removeError;
        std::filesystem::remove(temporaryPath_, removeError);
        temporaryPath_.clear();
        return std::unexpected(std::move(replaced.error()));
    }

    PlanetArchiveSummary summary{
        .archivePath = destinationPath_,
        .header = header_,
        .checkpoints = std::move(checkpoints_),
        .totalFileSizeBytes = currentOffsetBytes_,
    };
    temporaryPath_.clear();
    destinationPath_.clear();
    currentOffsetBytes_ = 0U;
    return summary;
}

void PlanetArchiveWriter::abort() noexcept {
    if (fileHandle_ != nullptr) {
        std::fclose(fileHandle_);
        fileHandle_ = nullptr;
    }
    if (!temporaryPath_.empty()) {
        std::error_code removeError;
        std::filesystem::remove(temporaryPath_, removeError);
        temporaryPath_.clear();
    }
    destinationPath_.clear();
    checkpoints_.clear();
    currentOffsetBytes_ = 0U;
}

} // namespace derivean::engine::planetPersistence
