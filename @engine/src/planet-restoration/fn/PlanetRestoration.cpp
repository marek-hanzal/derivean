// Cohesive planet-archive encode/decode & restoration module (~292 lines): owns full PlanetRun status
// serialization, length-prefixed continuation blocks (morphology, tectonic surface, crustal surface, sidecar digest),
// and skin-temperature recovery on load.
#include "planet-restoration/fn/PlanetRestoration.hpp"

#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ArchiveCrustalSurface.hpp"
#include "planet-archive/fn/ArchiveMorphologyMemory.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include "planet-archive/fn/ArchiveTectonicSurface.hpp"
#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RestoredRunIdentity.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <format>
#include <utility>
#include <vector>

namespace derivean::engine::planetRestoration {
namespace {

std::expected<std::span<const std::byte>, std::string> takeLengthPrefixedBlock(std::span<const std::byte>& cursor,
                                                                               const char* blockName) {
    if (cursor.size() < sizeof(std::uint32_t)) {
        return std::unexpected(std::format("Truncated planetary continuation {} header", blockName));
    }
    const std::uint32_t byteCount = planetArchive::number::take<std::uint32_t>(cursor);
    if (cursor.size() < byteCount) {
        return std::unexpected(std::format("Truncated planetary continuation {} payload", blockName));
    }
    const auto block = cursor.first(byteCount);
    cursor = cursor.subspan(byteCount);
    return block;
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encode(const planetRun::Status& status) {
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter ||
        !status.snapshot->sample->matter->fields) {
        return std::unexpected("No committed planet to archive");
    }
    const auto& snapshot = *status.snapshot;
    const planetArchive::Metadata metadata{
        .originRunIdentity = snapshot.runIdentity,
        .seed = status.configuration.seed,
        .initializationVersion = snapshot.version,
        .surfaceRefinements = status.configuration.surfaceRefinements,
        .mixingAmplitude = status.configuration.mixingAmplitude,
        .massKilograms = status.configuration.massKilograms,
        .ironMassFraction = status.configuration.ironMassFraction,
        .potentialTemperatureKelvin = status.configuration.potentialTemperatureKelvin,
    };

    const auto& crustalSurfacePointer =
        snapshot.crustalSurface ? snapshot.crustalSurface : snapshot.sample->continuation.crustalSurface;
    const bool hasSidecarDigest = !planetArchive::isZeroSha256Digest(snapshot.expectedSurfaceFlowSidecarDigestSha256);
    std::vector<std::byte> continuationBytes;
    if (snapshot.sample->continuation.morphologyMemory || snapshot.tectonicSurface || crustalSurfacePointer ||
        hasSidecarDigest) {
        std::vector<std::byte> morphologyBytes;
        if (snapshot.sample->continuation.morphologyMemory) {
            auto encodedMorphology =
                planetArchive::encodeMorphologyMemory(*snapshot.sample->continuation.morphologyMemory);
            if (!encodedMorphology) {
                return std::unexpected(std::move(encodedMorphology.error()));
            }
            morphologyBytes = std::move(*encodedMorphology);
        }
        std::vector<std::byte> tectonicSurfaceBytes;
        if (snapshot.tectonicSurface) {
            auto encodedTectonicSurface = planetArchive::encodeTectonicSurfaceState(*snapshot.tectonicSurface);
            if (!encodedTectonicSurface) {
                return std::unexpected(std::move(encodedTectonicSurface.error()));
            }
            tectonicSurfaceBytes = std::move(*encodedTectonicSurface);
        }
        std::vector<std::byte> crustalSurfaceBytes;
        if (crustalSurfacePointer) {
            auto encodedCrustalSurface = planetArchive::encodeCrustalSurfaceState(*crustalSurfacePointer);
            if (!encodedCrustalSurface) {
                return std::unexpected(std::move(encodedCrustalSurface.error()));
            }
            crustalSurfaceBytes = std::move(*encodedCrustalSurface);
        }
        const std::uint32_t sidecarDigestBytesCount = hasSidecarDigest ? 32U : 0U;
        continuationBytes.reserve(sizeof(std::uint32_t) * 4U + morphologyBytes.size() + tectonicSurfaceBytes.size() +
                                  crustalSurfaceBytes.size() + sidecarDigestBytesCount);
        planetArchive::number::append(continuationBytes, static_cast<std::uint32_t>(morphologyBytes.size()));
        continuationBytes.insert(continuationBytes.end(), morphologyBytes.begin(), morphologyBytes.end());
        planetArchive::number::append(continuationBytes, static_cast<std::uint32_t>(tectonicSurfaceBytes.size()));
        continuationBytes.insert(continuationBytes.end(), tectonicSurfaceBytes.begin(), tectonicSurfaceBytes.end());
        planetArchive::number::append(continuationBytes, static_cast<std::uint32_t>(crustalSurfaceBytes.size()));
        continuationBytes.insert(continuationBytes.end(), crustalSurfaceBytes.begin(), crustalSurfaceBytes.end());
        planetArchive::number::append(continuationBytes, sidecarDigestBytesCount);
        if (hasSidecarDigest) {
            for (const std::uint8_t digestByte : snapshot.expectedSurfaceFlowSidecarDigestSha256) {
                continuationBytes.push_back(static_cast<std::byte>(digestByte));
            }
        }
    }
    return planetArchive::encodeArchive(
        {metadata, snapshot.sample->matter->fields, snapshot.sample->time, std::move(continuationBytes)},
        planetArchive::productionGraphSchema);
}

std::expected<planetRun::Status, std::string> decode(std::span<const std::byte> bytes,
                                                     std::uint64_t firstAvailableIdentity,
                                                     std::size_t workerCount) try {
    auto decoded = planetArchive::decodeArchive(bytes, planetArchive::productionGraphSchema);
    if (!decoded) {
        return std::unexpected(std::move(decoded.error()));
    }
    const auto& metadata = decoded->metadata;
    const auto& clock = decoded->time;
    const auto runIdentity = planetRun::restoredRunIdentity(firstAvailableIdentity, metadata.originRunIdentity);
    if (!runIdentity) {
        return std::unexpected(runIdentity.error());
    }
    const planetRun::Configuration configuration{
        .seed = metadata.seed,
        .surfaceRefinements = metadata.surfaceRefinements,
        .stepCount = clock.stepCount,
        .targetStep = clock.step,
        .mixingAmplitude = metadata.mixingAmplitude,
        .massKilograms = metadata.massKilograms,
        .ironMassFraction = metadata.ironMassFraction,
        .potentialTemperatureKelvin = metadata.potentialTemperatureKelvin,
    };
    if (auto valid = planetRun::checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }

    auto matter = world::makeMatterView(*decoded->matter);
    if (!matter) {
        return std::unexpected("Invalid restored Voronoi matter: " + matter.error());
    }
    const auto& fields = (*matter)->fields;
    const std::uint64_t revision = fields->revision;

    std::expected<std::vector<simulation::thermodynamics::ThermodynamicState>,
                  simulation::thermodynamics::MaterialRecoveryError>
        materialStates;
    std::expected<simulation::gravity::GravityMechanics, std::string> mechanics;
    core::WorkQueue workers{std::min<std::size_t>(std::max<std::size_t>(workerCount, 1U), 2U)};
    workers.runBatch(2U, [&](std::size_t task) {
        if (task == 0U) {
            materialStates = simulation::thermodynamics::recoverMaterialStates(*fields);
        } else {
            auto field = simulation::gravity::assembleGravityField(fields);
            if (!field) {
                mechanics = std::unexpected(std::move(field.error()));
                return;
            }
            auto integrated = simulation::gravity::gravityMechanicsWithDiagnostics(*field);
            if (!integrated) {
                mechanics = std::unexpected(std::move(integrated.error().reason));
                return;
            }
            mechanics = std::move(*integrated);
        }
    });
    if (!materialStates) {
        return std::unexpected("Restored material recovery failed: " + materialStates.error().materialError.reason);
    }
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error()));
    }

    planetRun::ProductionContinuation restoredContinuation{};
    std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState> restoredTectonicSurface;
    planetArchive::Sha256Digest restoredSidecarDigestSha256{};
    if (!decoded->continuation.empty()) {
        std::span<const std::byte> cursor = decoded->continuation;
        auto morphologySpan = takeLengthPrefixedBlock(cursor, "morphology");
        if (!morphologySpan) {
            return std::unexpected(std::move(morphologySpan.error()));
        }
        auto tectonicSurfaceSpan = takeLengthPrefixedBlock(cursor, "tectonic surface");
        if (!tectonicSurfaceSpan) {
            return std::unexpected(std::move(tectonicSurfaceSpan.error()));
        }
        auto crustalSurfaceSpan = takeLengthPrefixedBlock(cursor, "crustal surface");
        if (!crustalSurfaceSpan) {
            return std::unexpected(std::move(crustalSurfaceSpan.error()));
        }
        if (!cursor.empty()) {
            auto sidecarDigestSpan = takeLengthPrefixedBlock(cursor, "surface-flow sidecar digest");
            if (!sidecarDigestSpan) {
                return std::unexpected(std::move(sidecarDigestSpan.error()));
            }
            if (!sidecarDigestSpan->empty()) {
                if (sidecarDigestSpan->size() != restoredSidecarDigestSha256.size()) {
                    return std::unexpected("Invalid surface-flow sidecar SHA-256 digest length in planet archive");
                }
                for (std::size_t index = 0U; index < restoredSidecarDigestSha256.size(); ++index) {
                    restoredSidecarDigestSha256[index] = static_cast<std::uint8_t>((*sidecarDigestSpan)[index]);
                }
            }
        }
        if (!cursor.empty()) {
            return std::unexpected("Trailing bytes in planetary continuation payload");
        }

        if (!morphologySpan->empty()) {
            auto decodedMorphology = planetArchive::decodeMorphologyMemory(
                *morphologySpan, fields->grid->totalCellCount, static_cast<std::uint32_t>(fields->grid->edges.size()));
            if (!decodedMorphology) {
                return std::unexpected("Restored morphology continuation failed: " + decodedMorphology.error());
            }
            restoredContinuation.morphologyMemory =
                std::make_shared<const simulation::crustalTectonics::PlanetaryMorphologyMemory>(
                    std::move(*decodedMorphology));
        }
        if (!tectonicSurfaceSpan->empty()) {
            auto decodedTectonicSurface =
                planetArchive::decodeTectonicSurfaceState(*tectonicSurfaceSpan, fields->grid->totalCellCount);
            if (!decodedTectonicSurface) {
                return std::unexpected("Restored tectonic surface continuation failed: " +
                                       decodedTectonicSurface.error());
            }
            restoredTectonicSurface = std::make_shared<const simulation::crustalTectonics::TectonicSurfaceState>(
                std::move(*decodedTectonicSurface));
        }
        if (!crustalSurfaceSpan->empty()) {
            auto decodedCrustalSurface =
                planetArchive::decodeCrustalSurfaceState(*crustalSurfaceSpan, fields->grid->subdivisionLevel);
            if (!decodedCrustalSurface) {
                return std::unexpected("Restored crustal surface continuation failed: " +
                                       decodedCrustalSurface.error());
            }
            restoredContinuation.crustalSurface =
                std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(
                    std::move(*decodedCrustalSurface));
        }
    }

    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = simulation::thermalEvolution::makeDefaultThermalStepConfiguration();
    auto columnSkinTemperatures = simulation::thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        *fields, *materialStates, componentLaws, clock.elapsedSeconds, thermalConfiguration);
    if (!restoredContinuation.crustalSurface) {
        auto initializedSurface = simulation::crustalSurface::initializeCrustalSurface(
            *fields, *materialStates, componentLaws, columnSkinTemperatures);
        if (!initializedSurface) {
            return std::unexpected(std::move(initializedSurface.error()));
        }
        restoredContinuation.crustalSurface =
            std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(std::move(*initializedSurface));
    } else {
        auto mutableSurface = *restoredContinuation.crustalSurface;
        columnSkinTemperatures = simulation::crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(
            columnSkinTemperatures, mutableSurface);
        restoredContinuation.crustalSurface =
            std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(std::move(mutableSurface));
    }
    auto sharedCrustalSurface = restoredContinuation.crustalSurface;
    auto sharedColumnSkinTemperatures = std::make_shared<const std::vector<double>>(std::move(columnSkinTemperatures));

    const auto reference = (*matter)->reference;
    auto sample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(
        planetRun::PlanetSampleStore::Sample{std::move(*matter), clock, std::move(restoredContinuation)});
    auto snapshot = std::make_shared<const planetRun::Snapshot>(
        *runIdentity, std::move(sample), std::move(*materialStates), std::move(*mechanics), reference,
        metadata.initializationVersion, std::nullopt, std::move(restoredTectonicSurface),
        std::move(sharedCrustalSurface), std::move(sharedColumnSkinTemperatures), metadata.seed,
        restoredSidecarDigestSha256);
    return planetRun::Status{
        *runIdentity,
        configuration,
        configuration.targetStep,
        planetRun::Phase::paused,
        {},
        std::move(snapshot),
        planetRun::Revision{metadata.originRunIdentity, revision, clock},
    };
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRestoration
