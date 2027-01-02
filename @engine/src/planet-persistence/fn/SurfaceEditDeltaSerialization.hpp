#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/schema/SurfaceEditDeltaRecord.hpp"

#include <cmath>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence::detail {

template <typename ScalarVisitor, typename Vector3Visitor>
[[nodiscard]] inline std::expected<void, std::string> visitSurfaceEditDeltaFields(auto& delta,
                                                                                  ScalarVisitor&& visitScalar,
                                                                                  Vector3Visitor&& visitVector3) {
    if (auto status = applyAllFields(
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

[[nodiscard]] inline bool isFiniteSurfaceEditDelta(const SurfaceEditDeltaRecord& delta) noexcept {
    return std::isfinite(delta.surfaceDirection.coordinateX) && std::isfinite(delta.surfaceDirection.coordinateY) &&
           std::isfinite(delta.surfaceDirection.coordinateZ) && std::isfinite(delta.radialElevationMeters) &&
           std::isfinite(delta.influenceRadiusMeters) && std::isfinite(delta.materialMassKilograms) &&
           std::isfinite(delta.specificInternalEnergyJoulesPerKilogram) &&
           std::isfinite(delta.auxiliaryParameters[0]) && std::isfinite(delta.auxiliaryParameters[1]) &&
           std::isfinite(delta.auxiliaryParameters[2]) && std::isfinite(delta.auxiliaryParameters[3]);
}

inline void writeSurfaceEditDeltaRecords(BinaryArchiveWriter& writer,
                                         std::span<const SurfaceEditDeltaRecord> editDeltas) {
    const WriteScalarVisitor writeScalar{writer};
    const WriteVector3Visitor writeVector3{writer};
    writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(editDeltas.size()));
    for (const auto& delta : editDeltas) {
        writer.writeScalar(static_cast<std::uint8_t>(delta.kind));
        ignoreExpected(visitSurfaceEditDeltaFields(delta, writeScalar, writeVector3));
    }
}

[[nodiscard]] inline std::expected<void, std::string> readSurfaceEditDeltaRecords(
    BinaryArchiveReader& reader, std::vector<SurfaceEditDeltaRecord>& editDeltasOut) {
    const ReadScalarVisitor readScalar{reader};
    const ReadVector3Visitor readVector3{reader};
    std::uint64_t editDeltaCount = 0U;
    if (auto status = reader.readScalar(editDeltaCount); !status) {
        return status;
    }
    if (editDeltaCount > maximumPlayerSessionEditDeltaCount) {
        return std::unexpected("Surface edit delta count exceeds supported limit");
    }
    editDeltasOut.resize(static_cast<std::size_t>(editDeltaCount));
    for (auto& delta : editDeltasOut) {
        std::uint8_t encodedKind = 0U;
        if (auto status = reader.readScalar(encodedKind); !status) {
            return status;
        }
        if (encodedKind > static_cast<std::uint8_t>(SurfaceEditDeltaKind::Custom)) {
            return std::unexpected("Unknown surface edit delta kind in archive payload");
        }
        delta.kind = static_cast<SurfaceEditDeltaKind>(encodedKind);
        if (auto status = visitSurfaceEditDeltaFields(delta, readScalar, readVector3); !status) {
            return status;
        }
        if (!isFiniteSurfaceEditDelta(delta)) {
            return std::unexpected("Non-finite surface edit delta parameter in archive payload");
        }
    }
    return {};
}

} // namespace derivean::engine::planetPersistence::detail
