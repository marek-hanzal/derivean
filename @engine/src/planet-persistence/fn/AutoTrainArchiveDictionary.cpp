#include "planet-persistence/fn/AutoTrainArchiveDictionary.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/SerializePlanetColumns.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"
#include "planet-run/fn/AgeYears.hpp"

#include <utility>

namespace derivean::engine::planetPersistence {
namespace {

constexpr std::size_t minimumAutoTrainPayloadBytes = 64U * 1024U;

} // namespace

std::expected<AutoTrainedCheckpointResult, std::string> captureFirstCheckpointWithOptionalDictionary(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot,
    std::uint64_t checkpointIntervalMegayears, int compressionLevel, core::WorkQueue* workQueue) {
    auto uncompressedPayload = serializeCheckpointPayload(configuration, snapshot);
    if (!uncompressedPayload) {
        return std::unexpected(std::move(uncompressedPayload.error()));
    }
    auto rawCompressed = compressArchivePayload(*uncompressedPayload, compressionLevel, workQueue, nullptr);
    if (!rawCompressed) {
        return std::unexpected(std::move(rawCompressed.error()));
    }

    std::vector<std::uint8_t> selectedCompressed = std::move(*rawCompressed);
    std::shared_ptr<const ZstdDictionaryCodec> selectedDictionary;

    if (uncompressedPayload->size() >= minimumAutoTrainPayloadBytes) {
        if (auto trained = ZstdDictionaryCodec::trainFromCheckpointPayload(
                *uncompressedPayload, defaultArchiveDictionaryByteSize, compressionLevel);
            trained) {
            const ZSTD_CDict_s* const compiledDictionary = (*trained)->acquireCompressionDictionary(compressionLevel);
            if (auto dictionaryCompressed =
                    compressArchivePayload(*uncompressedPayload, compressionLevel, workQueue, compiledDictionary);
                dictionaryCompressed) {
                const bool expectsMultipleCheckpoints =
                    configuration.targetStep > 0U && checkpointIntervalMegayears > 0U;
                const std::size_t dictionaryBytes = (*trained)->dictionaryBytes().size();
                const bool beneficial =
                    expectsMultipleCheckpoints
                        ? (dictionaryCompressed->size() < selectedCompressed.size())
                        : (dictionaryCompressed->size() + dictionaryBytes < selectedCompressed.size());
                if (beneficial) {
                    selectedDictionary = std::move(*trained);
                    selectedCompressed = std::move(*dictionaryCompressed);
                }
            }
        }
    }

    const auto& sampleTime = snapshot.sample->time;
    std::uint64_t entryFlags = 0U;
    if (sampleTime.step >= configuration.stepCount) {
        entryFlags |= checkpointEntryFlagFinalState;
    }
    if (sampleTime.mode == simulation::time::TimeMode::DayTime) {
        entryFlags |= checkpointEntryFlagDayTimeMode;
    }
    if (selectedDictionary != nullptr) {
        entryFlags |= checkpointEntryFlagUsesArchiveDictionary;
    }

    AutoTrainedCheckpointResult result{
        .capturedCheckpoint =
            CapturedPlanetCheckpoint{
                .entry =
                    PlanetArchiveCheckpointEntry{
                        .step = sampleTime.step,
                        .revision = snapshot.revision(),
                        .ageYears = planetRun::ageYears(sampleTime).toDouble(),
                        .compressedOffsetBytes = 0U,
                        .compressedSizeBytes = static_cast<std::uint64_t>(selectedCompressed.size()),
                        .uncompressedSizeBytes = static_cast<std::uint64_t>(uncompressedPayload->size()),
                        .checksum = computeArchiveChecksum(selectedCompressed, workQueue),
                        .entryFlags = entryFlags,
                    },
                .compressedPayload = std::make_shared<const std::vector<std::uint8_t>>(std::move(selectedCompressed)),
                .dictionaryChecksum = selectedDictionary != nullptr ? selectedDictionary->dictionaryChecksum() : 0U,
            },
        .selectedDictionary = std::move(selectedDictionary),
    };
    return result;
}

} // namespace derivean::engine::planetPersistence
