#include "planet-persistence/fn/SurfaceDeltaZstdDictionary.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaCodec.hpp"
#include "planet-persistence/schema/DirtyChunkDeltaAutosaveTypes.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] std::vector<std::vector<std::uint8_t>> buildDeterministicSurfaceDeltaTrainingCorpus() {
    constexpr std::uint32_t sampleCount = 160U;
    std::vector<std::vector<std::uint8_t>> serializedSamples;
    serializedSamples.reserve(sampleCount);

    for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        DirtyChunkDeltaFrame frame{};
        for (std::size_t hashByteIndex = 0U; hashByteIndex < frame.planetIdentityHash.size(); ++hashByteIndex) {
            frame.planetIdentityHash[hashByteIndex] =
                static_cast<std::uint8_t>((sampleIndex * 29U + hashByteIndex * 13U + 7U) & 0xFFU);
        }
        frame.baseCheckpointStep = static_cast<std::uint64_t>(sampleIndex % 19U) * 250U;
        frame.baseSnapshotRevision = static_cast<std::uint64_t>(sampleIndex) + 1U;
        frame.deltaGeneration = static_cast<std::uint64_t>(sampleIndex) + 1U;

        const std::uint32_t chunksInFrame = 1U + (sampleIndex % 4U);
        frame.dirtyChunks.reserve(chunksInFrame);
        for (std::uint32_t chunkOffset = 0U; chunkOffset < chunksInFrame; ++chunkOffset) {
            DirtySurfaceChunkDelta chunk{};
            chunk.chunkKey = SurfaceChunkKey{
                .hostColumnIndex = (sampleIndex * 37U + chunkOffset * 11U) % 40962U,
                .chunkCoordinateEast = static_cast<std::int32_t>((sampleIndex % 17U)) - 8,
                .chunkCoordinateNorth = static_cast<std::int32_t>((chunkOffset * 5U + sampleIndex) % 17U) - 8,
                .levelOfDetail = chunkOffset % 3U,
            };
            chunk.dirtyGeneration = frame.deltaGeneration;
            chunk.lastModifiedSequenceIdentifier = frame.deltaGeneration * 4U + chunkOffset;
            chunk.editFlags = 1U << (sampleIndex % 4U);

            const std::uint32_t modifiedCells = 32U + ((sampleIndex * 17U + chunkOffset * 23U) % 112U);
            chunk.cellDeltas.reserve(modifiedCells);
            const bool wetEvent = (sampleIndex % 3U) == 0U;
            const bool thermalEvent = (sampleIndex % 2U) == 0U;
            for (std::uint32_t cellOffset = 0U; cellOffset < modifiedCells; ++cellOffset) {
                const float normalizedRadius = static_cast<float>(cellOffset) / static_cast<float>(modifiedCells);
                const float radialProfile = std::max(0.0f, 1.0f - normalizedRadius * normalizedRadius);
                const float azimuthalModulation =
                    1.0f + 0.12f * std::sin(static_cast<float>(cellOffset + sampleIndex) * 0.43f);
                chunk.cellDeltas.push_back(SurfaceChunkCellDelta{
                    .localCellIndex = static_cast<std::uint16_t>((cellOffset * 7U + sampleIndex * 3U) % 1024U),
                    .materialConstituentIdentifier = static_cast<std::uint16_t>((sampleIndex + chunkOffset) % 8U),
                    .heightDeltaMeters = ((sampleIndex % 5U) == 0U ? 1.0f : -1.0f) *
                                         (0.25f + 2.75f * radialProfile * azimuthalModulation),
                    .materialMassDeltaKilograms = -1450.0f * radialProfile * azimuthalModulation,
                    .thermalEnergyDeltaJoules = thermalEvent ? (8.5e5f * radialProfile * azimuthalModulation) : 0.0f,
                    .poreFluidMassDeltaKilograms = wetEvent ? (42.0f * radialProfile) : 0.0f,
                    .brittleDamageDelta = 0.65f * radialProfile,
                });
            }
            frame.dirtyChunks.push_back(std::move(chunk));
        }

        const std::uint32_t editCount = 1U + (sampleIndex % 3U);
        frame.appendedSurfaceEditDeltas.reserve(editCount);
        for (std::uint32_t editOffset = 0U; editOffset < editCount; ++editOffset) {
            const double angle = static_cast<double>(sampleIndex + editOffset) * 0.17;
            frame.appendedSurfaceEditDeltas.push_back(SurfaceEditDeltaRecord{
                .editSequenceIdentifier = frame.deltaGeneration * 4U + editOffset,
                .kind = static_cast<SurfaceEditDeltaKind>((sampleIndex + editOffset) % 4U),
                .exactTimeWholeSeconds = 1000 + static_cast<std::int64_t>(sampleIndex) * 15,
                .exactTimeFractionalNumerator = editOffset,
                .exactTimeFractionalDenominator = 60U,
                .surfaceDirection = core::Vector3Double{std::cos(angle), std::sin(angle), 0.25},
                .radialElevationMeters = 120.0 + static_cast<double>(sampleIndex % 50U) * 4.5,
                .influenceRadiusMeters = 2.5 + static_cast<double>(editOffset) * 1.25,
                .materialMassKilograms = 1800.0 + static_cast<double>(editOffset) * 350.0,
                .specificInternalEnergyJoulesPerKilogram = 3.2e5 + static_cast<double>(sampleIndex % 10U) * 1.5e4,
                .materialConstituentIdentifier = (sampleIndex + editOffset) % 8U,
                .auxiliaryParameters = {0.25, 0.5, 0.75, 1.0},
            });
        }

        if ((sampleIndex % 2U) == 0U) {
            PlayerSessionState session{};
            session.planetIdentityHash = frame.planetIdentityHash;
            session.checkpointStep = frame.baseCheckpointStep;
            session.snapshotRevision = frame.baseSnapshotRevision;
            session.orbitalView =
                planetView::setViewSphericalAngles(planetView::View{}, static_cast<double>(sampleIndex) * 0.09,
                                                   -0.3 + 0.01 * static_cast<double>(sampleIndex % 20U));
            session.orbitalView.zoom = 2.0 + 0.25 * static_cast<double>(sampleIndex % 12U);
            session.surfaceActive = (sampleIndex % 4U) == 0U;
            session.surfaceExplorer.altitudeMeters = 8.0 + static_cast<double>(sampleIndex % 40U) * 1.5;
            session.surfaceExplorer.yawRadians = static_cast<double>(sampleIndex % 32U) * 0.19;
            session.surfaceExplorer.pitchRadians = -0.2 + 0.02 * static_cast<double>(sampleIndex % 15U);
            session.surfaceCruiseMetersPerSecond = 32.0 + static_cast<double>(sampleIndex % 4U) * 16.0;
            session.surfaceLocalElapsedSeconds = static_cast<double>(sampleIndex) * 7.5;
            frame.playerSession = std::move(session);
        }

        if (auto serialized = serializeDirtyChunkDeltaFrame(frame); serialized) {
            serializedSamples.push_back(std::move(*serialized));
        }
    }
    return serializedSamples;
}

} // namespace

std::shared_ptr<const ZstdDictionaryCodec> acquireSharedSurfaceDeltaZstdDictionary() {
    static const std::shared_ptr<const ZstdDictionaryCodec> sharedDictionary = []() {
        const std::vector<std::vector<std::uint8_t>> corpus = buildDeterministicSurfaceDeltaTrainingCorpus();
        std::vector<std::span<const std::uint8_t>> sampleSpans;
        sampleSpans.reserve(corpus.size());
        for (const auto& sample : corpus) {
            sampleSpans.emplace_back(sample);
        }
        auto trained = ZstdDictionaryCodec::trainFromSamples(sampleSpans, defaultSurfaceDeltaDictionaryByteSize,
                                                             defaultArchiveCompressionLevel);
        return trained ? std::move(*trained) : std::shared_ptr<const ZstdDictionaryCodec>{};
    }();
    return sharedDictionary;
}

} // namespace derivean::engine::planetPersistence
