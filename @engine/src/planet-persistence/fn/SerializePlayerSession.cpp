// Cohesive `.drvsession` player-session binary encoder/decoder (253 lines): serializes and validates orbital view,
// surface explorer kinematics, flashlight, and live edit deltas against the planet archive identity hash.
#include "planet-persistence/fn/SerializePlayerSession.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/ValidatePlayerSessionState.hpp"

#include <cstring>
#include <format>

namespace derivean::engine::planetPersistence {
namespace {

template <typename ScalarVisitor, typename BooleanVisitor>
[[nodiscard]] std::expected<void, std::string> visitOrbitalViewCoreFields(auto& view, ScalarVisitor&& visitScalar,
                                                                          BooleanVisitor&& visitBoolean) {
    if (auto status = detail::applyAllFields(
            visitScalar, view.longitudeRadians, view.latitudeRadians, view.orbitalOrientation.scalarW,
            view.orbitalOrientation.vectorX, view.orbitalOrientation.vectorY, view.orbitalOrientation.vectorZ,
            view.zoom, view.flatZoom, view.flatCenterLongitudeRadians, view.flatCenterLatitudeRadians);
        !status) {
        return status;
    }
    return detail::applyAllFields(visitBoolean, view.flatMap, view.showGrid, view.showContours, view.daylight);
}

template <typename ScalarVisitor, typename BooleanVisitor>
[[nodiscard]] std::expected<void, std::string> visitSurfaceExplorerCoreFields(auto& explorer,
                                                                              ScalarVisitor&& visitScalar,
                                                                              BooleanVisitor&& visitBoolean) {
    if (auto status = detail::applyAllFields(
            visitScalar, explorer.east.x, explorer.east.y, explorer.east.z, explorer.up.x, explorer.up.y, explorer.up.z,
            explorer.south.x, explorer.south.y, explorer.south.z, explorer.chartMeters.x, explorer.chartMeters.y,
            explorer.surfaceGridOriginCells.x, explorer.surfaceGridOriginCells.y, explorer.yawRadians,
            explorer.pitchRadians, explorer.altitudeMeters, explorer.radialVelocityMetersPerSecond,
            explorer.horizontalVelocityMetersPerSecond.x, explorer.horizontalVelocityMetersPerSecond.y,
            explorer.absoluteFlightElevationMeters, explorer.synchronizedFlightAltitudeMeters);
        !status) {
        return status;
    }
    return detail::applyAllFields(visitBoolean, explorer.flying, explorer.grounded, explorer.insideSurfaceGap,
                                  explorer.hasAbsoluteFlightElevation);
}

template <typename ScalarVisitor, typename Vector3Visitor>
[[nodiscard]] std::expected<void, std::string> visitSurfaceEditDeltaFields(auto& delta, ScalarVisitor&& visitScalar,
                                                                           Vector3Visitor&& visitVector3) {
    if (auto status = detail::applyAllFields(
            visitScalar, delta.editSequenceIdentifier, delta.exactTimeWholeSeconds, delta.exactTimeFractionalNumerator,
            delta.exactTimeFractionalDenominator, delta.radialElevationMeters, delta.influenceRadiusMeters,
            delta.materialMassKilograms, delta.specificInternalEnergyJoulesPerKilogram,
            delta.materialConstituentIdentifier, delta.auxiliaryParameters[0], delta.auxiliaryParameters[1],
            delta.auxiliaryParameters[2], delta.auxiliaryParameters[3]);
        !status) {
        return status;
    }
    return visitVector3(delta.surfaceDirection);
}

} // namespace

std::expected<void, std::string> savePlayerSession(const std::filesystem::path& sessionPath,
                                                   const PlayerSessionState& sessionState) {
    BinaryArchiveWriter writer(1024U + sessionState.liveSurfaceEditDeltas.size() * 128U);
    const detail::WriteScalarVisitor writeScalar{writer};
    const detail::WriteBooleanVisitor writeBoolean{writer};
    const detail::WriteVector3Visitor writeVector3{writer};

    writer.writeFixedCharacterArray(playerSessionFormatMagic);
    writer.writeScalar(playerSessionFormatVersion);
    writer.writeFixedByteArray(sessionState.planetIdentityHash);
    writer.writeScalar(sessionState.checkpointStep);
    writer.writeScalar(sessionState.snapshotRevision);

    detail::ignoreExpected(visitOrbitalViewCoreFields(sessionState.orbitalView, writeScalar, writeBoolean));
    writer.writeScalar(static_cast<std::uint32_t>(sessionState.orbitalView.layer));
    writer.writeScalar(static_cast<std::uint32_t>(sessionState.orbitalView.vectorOverlay));
    writer.writeBoolean(sessionState.orbitalView.selection.has_value());
    if (sessionState.orbitalView.selection.has_value()) {
        const auto& selection = *sessionState.orbitalView.selection;
        writer.writeVector3Double(selection.positionMeters);
        writer.writeVector3Double(selection.surfaceDirectionUnit);
        writer.writeScalar(selection.columnIndex);
        writer.writeScalar(selection.depthMeters);
        writer.writeBoolean(selection.followsSurfaceDepth);
    }

    writer.writeBoolean(sessionState.inspectorVisible);
    writer.writeBoolean(sessionState.surfaceActive);
    detail::ignoreExpected(visitSurfaceExplorerCoreFields(sessionState.surfaceExplorer, writeScalar, writeBoolean));
    writer.writeBoolean(sessionState.surfaceExplorer.terrainChartYawOffsetRadians.has_value());
    if (sessionState.surfaceExplorer.terrainChartYawOffsetRadians.has_value()) {
        writer.writeScalar(*sessionState.surfaceExplorer.terrainChartYawOffsetRadians);
    }
    writer.writeScalar(sessionState.surfaceCruiseMetersPerSecond);
    writer.writeScalar(sessionState.surfaceLocalElapsedSeconds);
    writer.writeBoolean(sessionState.surfaceLiveTimePlaying);
    writer.writeScalar(sessionState.surfaceDayNightTimeScalePreset);
    writer.writeScalar(sessionState.surfaceFlashlightMode);

    writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(sessionState.liveSurfaceEditDeltas.size()));
    for (const auto& delta : sessionState.liveSurfaceEditDeltas) {
        writer.writeScalar(static_cast<std::uint8_t>(delta.kind));
        detail::ignoreExpected(visitSurfaceEditDeltaFields(delta, writeScalar, writeVector3));
    }

    writer.writeScalar(computeArchiveChecksum(writer.bytes()));
    return writeFileAtomically(sessionPath, writer.bytes());
}

std::expected<PlayerSessionState, std::string> loadPlayerSession(
    const std::filesystem::path& sessionPath,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash) {
    auto fileBytes = readEntireFileBounded(sessionPath, maximumPlayerSessionByteSize);
    if (!fileBytes) {
        return std::unexpected(std::move(fileBytes.error()));
    }
    if (fileBytes->size() < sizeof(std::uint64_t) + playerSessionFormatMagic.size() + sizeof(std::uint32_t)) {
        return std::unexpected("Player session file is truncated");
    }
    const std::span<const std::uint8_t> payloadSpan(fileBytes->data(), fileBytes->size() - sizeof(std::uint64_t));
    std::uint64_t storedChecksum = 0U;
    std::memcpy(&storedChecksum, fileBytes->data() + payloadSpan.size(), sizeof(storedChecksum));
    if (computeArchiveChecksum(payloadSpan) != storedChecksum) {
        return std::unexpected("Corrupt player session checksum");
    }

    BinaryArchiveReader reader(payloadSpan);
    const detail::ReadScalarVisitor readScalar{reader};
    const detail::ReadBooleanVisitor readBoolean{reader};
    const detail::ReadVector3Visitor readVector3{reader};

    std::array<char, 8> magic{};
    std::uint32_t formatVersion = 0U;
    PlayerSessionState session{};
    if (auto status = reader.readFixedCharacterArray(magic); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (magic != playerSessionFormatMagic) {
        return std::unexpected("Invalid player session file magic");
    }
    if (auto status = reader.readScalar(formatVersion); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (formatVersion != playerSessionFormatVersion) {
        return std::unexpected(std::format("Incompatible player session format version {} (expected {})", formatVersion,
                                           playerSessionFormatVersion));
    }
    if (auto status = reader.readFixedByteArray(session.planetIdentityHash); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (expectedPlanetIdentityHash.has_value() && session.planetIdentityHash != *expectedPlanetIdentityHash) {
        return std::unexpected("Player session planet identity hash does not match loaded planet archive");
    }
    std::uint32_t encodedLayer = 0U;
    std::uint32_t encodedVectorOverlay = 0U;
    bool hasSelection = false;
    if (auto status = detail::applyAllFields(readScalar, session.checkpointStep, session.snapshotRevision); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = visitOrbitalViewCoreFields(session.orbitalView, readScalar, readBoolean); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::applyAllFields(readScalar, encodedLayer, encodedVectorOverlay); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readBoolean(hasSelection); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (encodedLayer > static_cast<std::uint32_t>(planetView::Layer::biogenicCarbonate)) {
        return std::unexpected("Unknown orbital layer in player session");
    }
    if (encodedVectorOverlay > static_cast<std::uint32_t>(planetView::VectorOverlayMode::MantleVelocity)) {
        return std::unexpected("Unknown vector overlay mode in player session");
    }
    session.orbitalView.layer = static_cast<planetView::Layer>(encodedLayer);
    session.orbitalView.vectorOverlay = static_cast<planetView::VectorOverlayMode>(encodedVectorOverlay);
    if (hasSelection) {
        planetView::Selection selection{};
        if (auto status = reader.readVector3Double(selection.positionMeters); !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (auto status = reader.readVector3Double(selection.surfaceDirectionUnit); !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (auto status = detail::applyAllFields(readScalar, selection.columnIndex, selection.depthMeters); !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (auto status = reader.readBoolean(selection.followsSurfaceDepth); !status) {
            return std::unexpected(std::move(status.error()));
        }
        session.orbitalView.selection = selection;
    }

    bool hasYawOffset = false;
    if (auto status = detail::applyAllFields(readBoolean, session.inspectorVisible, session.surfaceActive); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = visitSurfaceExplorerCoreFields(session.surfaceExplorer, readScalar, readBoolean); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readBoolean(hasYawOffset); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (hasYawOffset) {
        double yawOffsetRadians = 0.0;
        if (auto status = reader.readScalar(yawOffsetRadians); !status) {
            return std::unexpected(std::move(status.error()));
        }
        session.surfaceExplorer.terrainChartYawOffsetRadians = yawOffsetRadians;
    }
    if (auto status = detail::applyAllFields(readScalar, session.surfaceCruiseMetersPerSecond,
                                             session.surfaceLocalElapsedSeconds);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readBoolean(session.surfaceLiveTimePlaying); !status) {
        return std::unexpected(std::move(status.error()));
    }
    std::uint64_t editDeltaCount = 0U;
    if (auto status = detail::applyAllFields(readScalar, session.surfaceDayNightTimeScalePreset,
                                             session.surfaceFlashlightMode, editDeltaCount);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (editDeltaCount > maximumPlayerSessionEditDeltaCount) {
        return std::unexpected("Player session edit delta count exceeds supported limit");
    }
    session.liveSurfaceEditDeltas.resize(static_cast<std::size_t>(editDeltaCount));
    for (auto& delta : session.liveSurfaceEditDeltas) {
        std::uint8_t encodedKind = 0U;
        if (auto status = reader.readScalar(encodedKind); !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (encodedKind > static_cast<std::uint8_t>(SurfaceEditDeltaKind::Custom)) {
            return std::unexpected("Unknown surface edit delta kind in player session");
        }
        delta.kind = static_cast<SurfaceEditDeltaKind>(encodedKind);
        if (auto status = visitSurfaceEditDeltaFields(delta, readScalar, readVector3); !status) {
            return std::unexpected(std::move(status.error()));
        }
    }
    if (reader.remainingBytes() != 0U) {
        return std::unexpected("Unexpected trailing bytes in player session file");
    }
    if (auto validSession = validatePlayerSessionState(session); !validSession) {
        return std::unexpected(std::move(validSession.error()));
    }
    return session;
}

} // namespace derivean::engine::planetPersistence
