// Cohesive ImpactCraterCatalog binary serializer (253 lines): encodes and decodes macro crater records, per-cell
// impact fluence/burial/degradation vectors, sparse history tracks, and mesoscale crater band arrays.
#include "planet-persistence/fn/SerializeImpactCraterCatalog.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/PlanetColumnsArrayVisitors.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::planetPersistence::detail {
namespace {

void writeImpactHistoryTrack(BinaryArchiveWriter& writer,
                             const simulation::crustalImpacts::CellImpactHistoryTrack& track) {
    const std::uint8_t clampedCount = std::min<std::uint8_t>(
        track.knotCount, static_cast<std::uint8_t>(simulation::crustalImpacts::maximumCellImpactHistoryKnotCount));
    writer.writeScalar(clampedCount);
    for (std::uint8_t knotIndex = 0U; knotIndex < clampedCount; ++knotIndex) {
        const auto& knot = track.knots[knotIndex];
        writer.writeScalar(knot.fluencePerSquareKilometer);
        writer.writeScalar(knot.cumulativeBurialDepthMeters);
        writer.writeScalar(knot.cumulativeDegradationOpticalDepth);
    }
}

[[nodiscard]] std::expected<void, std::string> readImpactHistoryTrack(
    BinaryArchiveReader& reader, simulation::crustalImpacts::CellImpactHistoryTrack& trackOut) {
    trackOut = {};
    if (auto status = reader.readScalar(trackOut.knotCount); !status) {
        return status;
    }
    if (trackOut.knotCount > simulation::crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return std::unexpected("Corrupt impact history track knot count in planet archive");
    }
    for (std::uint8_t knotIndex = 0U; knotIndex < trackOut.knotCount; ++knotIndex) {
        auto& knot = trackOut.knots[knotIndex];
        if (auto status = reader.readScalar(knot.fluencePerSquareKilometer); !status) {
            return status;
        }
        if (auto status = reader.readScalar(knot.cumulativeBurialDepthMeters); !status) {
            return status;
        }
        if (auto status = reader.readScalar(knot.cumulativeDegradationOpticalDepth); !status) {
            return status;
        }
    }
    return {};
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitImpactCatalogScalars(auto& catalog, ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(catalog.bombardmentSeed, catalog.elapsedBombardmentSeconds, catalog.elapsedBombardmentWholeSeconds,
          catalog.elapsedBombardmentFractionalSeconds, catalog.referenceGravityMetersPerSecondSquared,
          catalog.cumulativeImpactorAccretedMassKilograms, catalog.cumulativeImpactorDeliveredKineticEnergyJoules,
          catalog.cumulativeImpactMeltVolumeCubicMeters);
    return outcome;
}

} // namespace

void writeImpactCraterCatalog(BinaryArchiveWriter& writer,
                              const simulation::crustalImpacts::ImpactCraterCatalog& catalog) {
    const WriteScalarVisitor writeScalar{writer};
    ignoreExpected(visitImpactCatalogScalars(catalog, writeScalar));

    const std::uint64_t craterCount = static_cast<std::uint64_t>(catalog.macroCraters.size());
    writer.writeScalar(craterCount);
    for (std::size_t craterIndex = 0U; craterIndex < catalog.macroCraters.size(); ++craterIndex) {
        ignoreExpected(visitImpactCraterRecordFields(catalog.macroCraters[craterIndex], writeScalar));
    }

    writer.writeNumericVector(catalog.cellImpactFluencePerSquareKilometer);
    writer.writeNumericVector(catalog.cellImpactBurialDepthMeters);
    writer.writeNumericVector(catalog.cellImpactDegradation);
    const bool anyHistoryTrackNonEmpty =
        std::ranges::any_of(catalog.cellImpactHistoryTracks, [](const auto& track) noexcept {
            return track.knotCount > 0U;
        });
    writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(catalog.cellImpactHistoryTracks.size()));
    writer.writeBoolean(anyHistoryTrackNonEmpty);
    if (anyHistoryTrackNonEmpty) {
        for (const auto& track : catalog.cellImpactHistoryTracks) {
            writeImpactHistoryTrack(writer, track);
        }
    }

    const bool anyBandFluenceNonZero =
        std::ranges::any_of(catalog.cellMesoscaleBandFluencePerSquareKilometer, [](const auto& bandFluences) noexcept {
            return std::ranges::any_of(bandFluences, [](float value) noexcept {
                return value != 0.0F;
            });
        });
    writer.writeScalar<std::uint64_t>(
        static_cast<std::uint64_t>(catalog.cellMesoscaleBandFluencePerSquareKilometer.size()));
    writer.writeBoolean(anyBandFluenceNonZero);
    if (anyBandFluenceNonZero) {
        for (const auto& bandFluences : catalog.cellMesoscaleBandFluencePerSquareKilometer) {
            for (const float bandFluence : bandFluences) {
                writer.writeScalar(bandFluence);
            }
        }
    }
    writer.writeNumericVector(catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer);

    const bool anyBandTrackNonEmpty =
        std::ranges::any_of(catalog.cellMesoscaleBandHistoryTracks, [](const auto& bandTracks) noexcept {
            return std::ranges::any_of(bandTracks, [](const auto& track) noexcept {
                return track.knotCount > 0U;
            });
        });
    writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(catalog.cellMesoscaleBandHistoryTracks.size()));
    writer.writeBoolean(anyBandTrackNonEmpty);
    if (anyBandTrackNonEmpty) {
        for (const auto& bandTracks : catalog.cellMesoscaleBandHistoryTracks) {
            for (const auto& track : bandTracks) {
                writeImpactHistoryTrack(writer, track);
            }
        }
    }

    writer.writeNumericVector(catalog.cellSurfaceGenerationId);
    writer.writeNumericVector(catalog.cellMaterialOriginX);
    writer.writeNumericVector(catalog.cellMaterialOriginY);
    writer.writeNumericVector(catalog.cellMaterialOriginZ);
}

std::expected<void, std::string> readImpactCraterCatalog(BinaryArchiveReader& reader,
                                                         simulation::crustalImpacts::ImpactCraterCatalog& catalogOut,
                                                         std::uint64_t expectedColumnCount) {
    auto readScalar = [&](auto& field) -> std::expected<void, std::string> {
        return reader.readScalar(field);
    };
    if (auto status = visitImpactCatalogScalars(catalogOut, readScalar); !status) {
        return status;
    }

    std::uint64_t craterCount = 0U;
    if (auto status = reader.readScalar(craterCount); !status) {
        return status;
    }
    if (craterCount > simulation::crustalImpacts::defaultMaximumTechnicalMacroCraterCount) {
        return std::unexpected("Archive macro crater count exceeds supported safety limit");
    }
    catalogOut.macroCraters.clear();
    for (std::uint64_t craterIndex = 0U; craterIndex < craterCount; ++craterIndex) {
        simulation::crustalImpacts::ImpactCraterRecord record{};
        if (auto status = visitImpactCraterRecordFields(record, readScalar); !status) {
            return status;
        }
        if (auto appended = catalogOut.macroCraters.append(record); !appended) {
            return std::unexpected(std::move(appended.error()));
        }
    }

    if (auto status = reader.readNumericVector(catalogOut.cellImpactFluencePerSquareKilometer, expectedColumnCount);
        !status) {
        return status;
    }
    if (auto status = reader.readNumericVector(catalogOut.cellImpactBurialDepthMeters, expectedColumnCount); !status) {
        return status;
    }
    if (auto status = reader.readNumericVector(catalogOut.cellImpactDegradation, expectedColumnCount); !status) {
        return status;
    }

    std::uint64_t historyTrackCount = 0U;
    bool anyHistoryTrackNonEmpty = false;
    if (auto status = reader.readScalar(historyTrackCount); !status) {
        return status;
    }
    if (auto status = reader.readBoolean(anyHistoryTrackNonEmpty); !status) {
        return status;
    }
    if (historyTrackCount > expectedColumnCount) {
        return std::unexpected("Archive impact history track count exceeds column count");
    }
    catalogOut.cellImpactHistoryTracks.assign(static_cast<std::size_t>(historyTrackCount), {});
    if (anyHistoryTrackNonEmpty) {
        for (auto& track : catalogOut.cellImpactHistoryTracks) {
            if (auto status = readImpactHistoryTrack(reader, track); !status) {
                return status;
            }
        }
    }

    std::uint64_t bandFluenceCount = 0U;
    bool anyBandFluenceNonZero = false;
    if (auto status = reader.readScalar(bandFluenceCount); !status) {
        return status;
    }
    if (auto status = reader.readBoolean(anyBandFluenceNonZero); !status) {
        return status;
    }
    if (bandFluenceCount > expectedColumnCount) {
        return std::unexpected("Archive mesoscale band fluence count exceeds column count");
    }
    catalogOut.cellMesoscaleBandFluencePerSquareKilometer.assign(static_cast<std::size_t>(bandFluenceCount), {});
    if (anyBandFluenceNonZero) {
        for (auto& bandFluences : catalogOut.cellMesoscaleBandFluencePerSquareKilometer) {
            for (float& bandFluence : bandFluences) {
                if (auto status = reader.readScalar(bandFluence); !status) {
                    return status;
                }
            }
        }
    }
    if (auto status = reader.readNumericVector(catalogOut.cellMesoscaleBandReferenceFluencePerSquareKilometer,
                                               expectedColumnCount);
        !status) {
        return status;
    }

    std::uint64_t bandTrackCount = 0U;
    bool anyBandTrackNonEmpty = false;
    if (auto status = reader.readScalar(bandTrackCount); !status) {
        return status;
    }
    if (auto status = reader.readBoolean(anyBandTrackNonEmpty); !status) {
        return status;
    }
    if (bandTrackCount > expectedColumnCount) {
        return std::unexpected("Archive mesoscale band history track count exceeds column count");
    }
    catalogOut.cellMesoscaleBandHistoryTracks.assign(static_cast<std::size_t>(bandTrackCount), {});
    if (anyBandTrackNonEmpty) {
        for (auto& bandTracks : catalogOut.cellMesoscaleBandHistoryTracks) {
            for (auto& track : bandTracks) {
                if (auto status = readImpactHistoryTrack(reader, track); !status) {
                    return status;
                }
            }
        }
    }

    if (auto status = reader.readNumericVector(catalogOut.cellSurfaceGenerationId, expectedColumnCount); !status) {
        return status;
    }
    if (auto status = reader.readNumericVector(catalogOut.cellMaterialOriginX, expectedColumnCount); !status) {
        return status;
    }
    if (auto status = reader.readNumericVector(catalogOut.cellMaterialOriginY, expectedColumnCount); !status) {
        return status;
    }
    return reader.readNumericVector(catalogOut.cellMaterialOriginZ, expectedColumnCount);
}

} // namespace derivean::engine::planetPersistence::detail
