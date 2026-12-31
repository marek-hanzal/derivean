#include "planet-persistence/fn/SerializePlanetColumns.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/PlanetColumnsArrayVisitors.hpp"
#include "planet-persistence/fn/PlanetStateFieldVisitors.hpp"
#include "planet-persistence/fn/SerializeImpactCraterCatalog.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::engine::planetPersistence {
namespace {

constexpr std::uint64_t maximumSupportedColumnCount =
    world::voronoiSphere::computeIcosahedralCellCount(world::voronoiSphere::maximumPlanetarySubdivisionLevel);

} // namespace

std::expected<std::vector<std::uint8_t>, std::string> serializeCheckpointPayload(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot) {
    if (!snapshot.sample || !snapshot.sample->columns || !snapshot.sample->columns->grid) {
        return std::unexpected("Cannot serialize checkpoint without committed PlanetColumns");
    }
    const auto& columns = *snapshot.sample->columns;
    const std::size_t columnCount = columns.columnCount();
    const std::size_t estimatedBytes = (columnCount * 56U * sizeof(double)) +
                                       (columns.stratigraphy.layers.size() * columnCount * 144U) + (columnCount * 64U) +
                                       65536U;
    BinaryArchiveWriter writer(estimatedBytes);

    const detail::WriteScalarVisitor writeScalar{writer};
    const detail::WriteBooleanVisitor writeBoolean{writer};
    const detail::WriteVector3Visitor writeVector3{writer};
    const detail::WriteNumericVectorVisitor writeVector{writer};

    detail::ignoreExpected(detail::visitConfigurationFields(configuration, writeScalar, writeBoolean));
    writer.writeScalar(snapshot.version);
    writer.writeScalar<std::uint64_t>(static_cast<std::uint64_t>(snapshot.initialPointCount));
    writer.writeScalar(snapshot.planetSeed);

    const auto& sampleTime = snapshot.sample->time;
    writer.writeScalar(static_cast<std::uint8_t>(sampleTime.mode));
    writer.writeScalar(sampleTime.step);
    writer.writeScalar(sampleTime.stepCount);
    writer.writeScalar(sampleTime.elapsedSeconds.wholeSeconds);
    writer.writeScalar(sampleTime.elapsedSeconds.fractionalNumerator);
    writer.writeScalar(sampleTime.elapsedSeconds.fractionalDenominator);

    detail::ignoreExpected(detail::visitSurfaceReferenceFields(snapshot.reference, writeScalar));
    detail::ignoreExpected(detail::visitPlanetColumnBalanceFields(snapshot.balance, writeScalar, writeVector3));

    writer.writeScalar(columns.revision);
    writer.writeScalar<std::uint32_t>(columns.columnCount());
    detail::ignoreExpected(detail::visitPlanetParametersFields(columns.parameters, writeScalar, writeBoolean));
    detail::ignoreExpected(detail::visitPlanetCoreFields(columns.core, writeScalar));
    detail::ignoreExpected(detail::visitPlanetColumnArrays(columns, writeVector));

    writer.writeScalar(columns.stratigraphy.columnCount);
    writer.writeBoolean(columns.stratigraphy.deferExposedSurfaceRefresh);
    writer.writeNumericVector(columns.stratigraphy.activeUnitCount);
    writer.writeNumericVector(columns.stratigraphy.erosionHiatusPending);
    writer.writeScalar<std::uint32_t>(static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
    for (const auto& layer : columns.stratigraphy.layers) {
        detail::ignoreExpected(detail::visitStratigraphicHorizonLayerArrays(layer, writeVector));
    }
    detail::ignoreExpected(detail::visitExposedSurfaceAndTotalsArrays(columns.stratigraphy, writeVector));

    detail::writeImpactCraterCatalog(writer, columns.impactCraters);
    detail::ignoreExpected(detail::visitPlanetAtmosphereFields(columns.atmosphere, writeScalar));
    detail::ignoreExpected(detail::visitPlanetColumnsCumulativeLedgers(columns, writeScalar));
    detail::ignoreExpected(detail::visitBolideLedgerFields(columns.bolideLedger, writeScalar, writeVector3));

    return writer.takeBuffer();
}

std::expected<DecodedCheckpointState, std::string> deserializeCheckpointPayload(
    std::span<const std::uint8_t> uncompressedBytes, core::WorkQueue* workQueue) {
    const auto deserializeStartClock = std::chrono::steady_clock::now();
    BinaryArchiveReader reader(uncompressedBytes);
    const detail::ReadScalarVisitor readScalar{reader};
    const detail::ReadBooleanVisitor readBoolean{reader};
    const detail::ReadVector3Visitor readVector3{reader};

    planetRun::Configuration configuration{};
    if (auto status = detail::visitConfigurationFields(configuration, readScalar, readBoolean); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto validConfiguration = planetRun::checkConfiguration(configuration); !validConfiguration) {
        return std::unexpected(std::move(validConfiguration.error()));
    }

    std::uint32_t snapshotVersion = 0U;
    std::uint64_t initialPointCount = 0U;
    std::uint64_t planetSeed = 0U;
    std::uint8_t encodedTimeMode = 0U;
    simulation::time::SampleTime sampleTime{};
    if (auto status = detail::applyAllFields(
            readScalar, snapshotVersion, initialPointCount, planetSeed, encodedTimeMode, sampleTime.step,
            sampleTime.stepCount, sampleTime.elapsedSeconds.wholeSeconds, sampleTime.elapsedSeconds.fractionalNumerator,
            sampleTime.elapsedSeconds.fractionalDenominator);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (snapshotVersion != simulation::planetColumns::planetColumnsInitializationVersion) {
        return std::unexpected("Incompatible checkpoint initialization version");
    }
    if (encodedTimeMode > 1U) {
        return std::unexpected("Corrupt clock mode in planet checkpoint");
    }
    sampleTime.mode =
        encodedTimeMode == 0U ? simulation::time::TimeMode::DeepTime : simulation::time::TimeMode::DayTime;
    if (auto validClock = simulation::time::validateSampleTime(sampleTime); !validClock) {
        return std::unexpected("Corrupt SampleTime in planet checkpoint");
    }

    world::SurfaceReference reference{};
    simulation::planetColumns::PlanetColumnBalance balance{};
    if (auto status = detail::visitSurfaceReferenceFields(reference, readScalar); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::visitPlanetColumnBalanceFields(balance, readScalar, readVector3); !status) {
        return std::unexpected(std::move(status.error()));
    }

    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>();
    std::uint32_t expectedColumnCount = 0U;
    if (auto status = detail::applyAllFields(readScalar, columns->revision, expectedColumnCount); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (expectedColumnCount == 0U || expectedColumnCount > maximumSupportedColumnCount) {
        return std::unexpected("Unsupported Voronoi column count in planet checkpoint");
    }
    if (auto status = detail::visitPlanetParametersFields(columns->parameters, readScalar, readBoolean); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::visitPlanetCoreFields(columns->core, readScalar); !status) {
        return std::unexpected(std::move(status.error()));
    }

    const detail::ReadNumericVectorVisitor readColumnVector{reader, expectedColumnCount};
    if (auto status = detail::visitPlanetColumnArrays(*columns, readColumnVector); !status) {
        return std::unexpected(std::move(status.error()));
    }

    std::uint32_t layerCount = 0U;
    if (auto status = reader.readScalar(columns->stratigraphy.columnCount); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readBoolean(columns->stratigraphy.deferExposedSurfaceRefresh); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readNumericVector(columns->stratigraphy.activeUnitCount, expectedColumnCount); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readNumericVector(columns->stratigraphy.erosionHiatusPending, expectedColumnCount);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readScalar(layerCount); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (layerCount == 0U || layerCount > simulation::columnStratigraphy::maximumStratigraphicUnitsPerColumn) {
        return std::unexpected("Invalid stratigraphy horizon count in planet checkpoint");
    }
    columns->stratigraphy.layers.resize(layerCount);
    for (auto& layer : columns->stratigraphy.layers) {
        if (auto status = detail::visitStratigraphicHorizonLayerArrays(layer, readColumnVector); !status) {
            return std::unexpected(std::move(status.error()));
        }
    }
    if (auto status = detail::visitExposedSurfaceAndTotalsArrays(columns->stratigraphy, readColumnVector); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::readImpactCraterCatalog(reader, columns->impactCraters, expectedColumnCount); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::visitPlanetAtmosphereFields(columns->atmosphere, readScalar); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::visitPlanetColumnsCumulativeLedgers(*columns, readScalar); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::visitBolideLedgerFields(columns->bolideLedger, readScalar, readVector3); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (reader.remainingBytes() != 0U) {
        return std::unexpected("Unexpected trailing bytes in planet checkpoint payload");
    }

    const auto gridStartClock = std::chrono::steady_clock::now();
    columns->grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        columns->parameters.subdivisionLevel, columns->parameters.referenceRadiusMeters);
    if (!columns->grid || columns->grid->totalCellCount != expectedColumnCount) {
        return std::unexpected("VoronoiSphereGrid reconstruction disagreed with checkpoint column count");
    }
    const auto validateStartClock = std::chrono::steady_clock::now();
    if (auto validated = simulation::planetColumns::validatePlanetColumnsState(*columns, workQueue); !validated) {
        return std::unexpected("Loaded planet checkpoint failed physical validation: " + validated.error());
    }
    const auto validateEndClock = std::chrono::steady_clock::now();

    auto sample =
        std::make_shared<const planetRun::PlanetSample>(planetRun::PlanetSample{std::move(columns), sampleTime});
    auto snapshot =
        std::make_shared<const planetRun::Snapshot>(0U, std::move(sample), balance, reference, snapshotVersion,
                                                    static_cast<std::size_t>(initialPointCount), planetSeed);
    return DecodedCheckpointState{
        .configuration = configuration,
        .snapshot = std::move(snapshot),
        .deserializeMilliseconds =
            std::chrono::duration<double, std::milli>(gridStartClock - deserializeStartClock).count(),
        .gridAcquireMilliseconds =
            std::chrono::duration<double, std::milli>(validateStartClock - gridStartClock).count(),
        .validateMilliseconds =
            std::chrono::duration<double, std::milli>(validateEndClock - validateStartClock).count(),
    };
}

} // namespace derivean::engine::planetPersistence
