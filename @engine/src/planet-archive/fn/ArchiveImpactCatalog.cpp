#include "planet-archive/fn/ArchiveImpactCatalog.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::uint32_t impactCatalogRecordSignature = 0x504D4943U; // "CIMP" little-endian
constexpr std::size_t impactCatalogHeaderBytes =
    sizeof(std::uint32_t) * 2U + sizeof(std::uint64_t) * 3U + sizeof(double) * 5U;
constexpr std::size_t impactCraterRecordBytes = sizeof(float) * 12U + sizeof(std::uint32_t);
constexpr std::size_t impactCatalogPerCellBytes = sizeof(float) * 9U + sizeof(std::uint32_t);
constexpr float maximumArchivedImpactAngleRadians = static_cast<float>(0.5 * std::numbers::pi + 1.0e-3);

[[nodiscard]] bool appendFiniteFloatSpan(std::vector<std::byte>& bytes, std::span<const float> values) {
    for (float value : values) {
        if (!std::isfinite(value)) {
            return false;
        }
        number::appendBinary32(bytes, value);
    }
    return true;
}

[[nodiscard]] bool takeFiniteFloatVector(std::span<const std::byte>& cursor, std::vector<float>& output,
                                         std::uint32_t count) {
    output.resize(count);
    for (std::uint32_t index = 0U; index < count; ++index) {
        const float value = number::takeBinary32(cursor);
        if (!std::isfinite(value)) {
            return false;
        }
        output[index] = value;
    }
    return true;
}

void appendUnsigned32Span(std::vector<std::byte>& bytes, std::span<const std::uint32_t> values) {
    for (std::uint32_t value : values) {
        number::append(bytes, value);
    }
}

void takeUnsigned32Vector(std::span<const std::byte>& cursor, std::vector<std::uint32_t>& output, std::uint32_t count) {
    output.resize(count);
    for (std::uint32_t index = 0U; index < count; ++index) {
        output[index] = number::take<std::uint32_t>(cursor);
    }
}

} // namespace

std::size_t computeImpactCraterCatalogArchiveBytes(const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
                                                   std::uint32_t cellCount) noexcept {
    return impactCatalogHeaderBytes + catalog.macroCraters.size() * impactCraterRecordBytes +
           static_cast<std::size_t>(cellCount) * impactCatalogPerCellBytes;
}

std::expected<void, std::string> appendImpactCraterCatalog(
    std::vector<std::byte>& bytes, const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
    std::uint32_t expectedCellCount) {
    if (!std::isfinite(catalog.elapsedBombardmentSeconds) || catalog.elapsedBombardmentSeconds < 0.0 ||
        !std::isfinite(catalog.referenceGravityMetersPerSecondSquared) ||
        !(catalog.referenceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(catalog.cumulativeImpactorAccretedMassKilograms) ||
        catalog.cumulativeImpactorAccretedMassKilograms < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactorDeliveredKineticEnergyJoules) ||
        catalog.cumulativeImpactorDeliveredKineticEnergyJoules < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactMeltVolumeCubicMeters) ||
        catalog.cumulativeImpactMeltVolumeCubicMeters < 0.0) {
        return std::unexpected("Impact crater catalog header contains invalid or non-finite values");
    }
    if (catalog.macroCraters.size() > simulation::crustalImpacts::maximumSurvivingMacroCraterCount) {
        return std::unexpected("Impact crater catalog exceeds maximum surviving macro crater bound");
    }
    const std::size_t count = expectedCellCount;
    if (catalog.cellImpactFluencePerSquareKilometer.size() != count ||
        catalog.cellImpactBurialDepthMeters.size() != count || catalog.cellImpactBurialFluenceFloor.size() != count ||
        catalog.cellImpactBurialFluenceCeiling.size() != count || catalog.cellImpactDegradation.size() != count ||
        catalog.cellBakedImpactReliefMeters.size() != count || catalog.cellSurfaceGenerationId.size() != count ||
        catalog.cellMaterialOriginX.size() != count || catalog.cellMaterialOriginY.size() != count ||
        catalog.cellMaterialOriginZ.size() != count) {
        return std::unexpected("Impact crater catalog per-cell arrays do not match crustal surface cell count");
    }

    number::append(bytes, impactCatalogRecordSignature);
    number::append(bytes, catalog.bombardmentSeed);
    number::appendBinary64(bytes, catalog.elapsedBombardmentSeconds);
    number::append(bytes, catalog.completedStepCount);
    number::appendBinary64(bytes, catalog.referenceGravityMetersPerSecondSquared);
    number::append(bytes, catalog.cumulativeBolideCount);
    number::appendBinary64(bytes, catalog.cumulativeImpactorAccretedMassKilograms);
    number::appendBinary64(bytes, catalog.cumulativeImpactorDeliveredKineticEnergyJoules);
    number::appendBinary64(bytes, catalog.cumulativeImpactMeltVolumeCubicMeters);
    number::append(bytes, static_cast<std::uint32_t>(catalog.macroCraters.size()));

    for (const auto& crater : catalog.macroCraters) {
        if (!std::isfinite(crater.centerDirectionX) || !std::isfinite(crater.centerDirectionY) ||
            !std::isfinite(crater.centerDirectionZ) || !std::isfinite(crater.rimRadiusMeters) ||
            !(crater.rimRadiusMeters > 0.0F) || !std::isfinite(crater.excavationDepthMeters) ||
            !std::isfinite(crater.rimHeightMeters) || !std::isfinite(crater.centralUpliftHeightMeters) ||
            !std::isfinite(crater.burialFillMeters) || !std::isfinite(crater.degradationFraction) ||
            !std::isfinite(crater.complexityBlend) || !std::isfinite(crater.impactAngleRadians) ||
            !(crater.impactAngleRadians > 0.0F) || crater.impactAngleRadians > maximumArchivedImpactAngleRadians ||
            !std::isfinite(crater.impactAzimuthRadians) || crater.hostCellIndex >= expectedCellCount) {
            return std::unexpected("Impact crater record contains invalid or non-finite values");
        }
        number::appendBinary32(bytes, crater.centerDirectionX);
        number::appendBinary32(bytes, crater.centerDirectionY);
        number::appendBinary32(bytes, crater.centerDirectionZ);
        number::appendBinary32(bytes, crater.rimRadiusMeters);
        number::appendBinary32(bytes, crater.excavationDepthMeters);
        number::appendBinary32(bytes, crater.rimHeightMeters);
        number::appendBinary32(bytes, crater.centralUpliftHeightMeters);
        number::appendBinary32(bytes, crater.burialFillMeters);
        number::appendBinary32(bytes, crater.degradationFraction);
        number::appendBinary32(bytes, crater.complexityBlend);
        number::appendBinary32(bytes, crater.impactAngleRadians);
        number::appendBinary32(bytes, crater.impactAzimuthRadians);
        number::append(bytes, crater.hostCellIndex);
    }

    if (!appendFiniteFloatSpan(bytes, catalog.cellImpactFluencePerSquareKilometer) ||
        !appendFiniteFloatSpan(bytes, catalog.cellImpactBurialDepthMeters) ||
        !appendFiniteFloatSpan(bytes, catalog.cellImpactBurialFluenceFloor) ||
        !appendFiniteFloatSpan(bytes, catalog.cellImpactBurialFluenceCeiling) ||
        !appendFiniteFloatSpan(bytes, catalog.cellImpactDegradation) ||
        !appendFiniteFloatSpan(bytes, catalog.cellBakedImpactReliefMeters) ||
        !appendFiniteFloatSpan(bytes, catalog.cellMaterialOriginX) ||
        !appendFiniteFloatSpan(bytes, catalog.cellMaterialOriginY) ||
        !appendFiniteFloatSpan(bytes, catalog.cellMaterialOriginZ)) {
        return std::unexpected("Impact crater per-cell array contains non-finite values");
    }
    appendUnsigned32Span(bytes, catalog.cellSurfaceGenerationId);
    return {};
}

std::expected<simulation::crustalImpacts::ImpactCraterCatalog, std::string> takeImpactCraterCatalog(
    std::span<const std::byte>& cursor, std::uint32_t expectedCellCount) {
    if (cursor.size() < impactCatalogHeaderBytes) {
        return std::unexpected("Truncated archived impact crater catalog header");
    }
    if (number::take<std::uint32_t>(cursor) != impactCatalogRecordSignature) {
        return std::unexpected("Unknown archived impact crater catalog signature");
    }

    simulation::crustalImpacts::ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = number::take<std::uint64_t>(cursor);
    catalog.elapsedBombardmentSeconds = number::takeBinary64(cursor);
    catalog.completedStepCount = number::take<std::uint64_t>(cursor);
    catalog.referenceGravityMetersPerSecondSquared = number::takeBinary64(cursor);
    catalog.cumulativeBolideCount = number::take<std::uint64_t>(cursor);
    catalog.cumulativeImpactorAccretedMassKilograms = number::takeBinary64(cursor);
    catalog.cumulativeImpactorDeliveredKineticEnergyJoules = number::takeBinary64(cursor);
    catalog.cumulativeImpactMeltVolumeCubicMeters = number::takeBinary64(cursor);
    const std::uint32_t macroCraterCount = number::take<std::uint32_t>(cursor);

    if (!std::isfinite(catalog.elapsedBombardmentSeconds) || catalog.elapsedBombardmentSeconds < 0.0 ||
        !std::isfinite(catalog.referenceGravityMetersPerSecondSquared) ||
        !(catalog.referenceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(catalog.cumulativeImpactorAccretedMassKilograms) ||
        catalog.cumulativeImpactorAccretedMassKilograms < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactorDeliveredKineticEnergyJoules) ||
        catalog.cumulativeImpactorDeliveredKineticEnergyJoules < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactMeltVolumeCubicMeters) ||
        catalog.cumulativeImpactMeltVolumeCubicMeters < 0.0 ||
        macroCraterCount > simulation::crustalImpacts::maximumSurvivingMacroCraterCount) {
        return std::unexpected("Archived impact crater catalog header contains invalid values");
    }

    const std::size_t expectedPayloadBytes = static_cast<std::size_t>(macroCraterCount) * impactCraterRecordBytes +
                                             static_cast<std::size_t>(expectedCellCount) * impactCatalogPerCellBytes;
    if (cursor.size() < expectedPayloadBytes) {
        return std::unexpected("Archived impact crater catalog payload length mismatch");
    }

    catalog.macroCraters.resize(macroCraterCount);
    for (std::uint32_t index = 0U; index < macroCraterCount; ++index) {
        auto& crater = catalog.macroCraters[index];
        crater.centerDirectionX = number::takeBinary32(cursor);
        crater.centerDirectionY = number::takeBinary32(cursor);
        crater.centerDirectionZ = number::takeBinary32(cursor);
        crater.rimRadiusMeters = number::takeBinary32(cursor);
        crater.excavationDepthMeters = number::takeBinary32(cursor);
        crater.rimHeightMeters = number::takeBinary32(cursor);
        crater.centralUpliftHeightMeters = number::takeBinary32(cursor);
        crater.burialFillMeters = number::takeBinary32(cursor);
        crater.degradationFraction = number::takeBinary32(cursor);
        crater.complexityBlend = number::takeBinary32(cursor);
        crater.impactAngleRadians = number::takeBinary32(cursor);
        crater.impactAzimuthRadians = number::takeBinary32(cursor);
        crater.hostCellIndex = number::take<std::uint32_t>(cursor);
        if (!std::isfinite(crater.centerDirectionX) || !std::isfinite(crater.centerDirectionY) ||
            !std::isfinite(crater.centerDirectionZ) || !std::isfinite(crater.rimRadiusMeters) ||
            !(crater.rimRadiusMeters > 0.0F) || !std::isfinite(crater.excavationDepthMeters) ||
            !std::isfinite(crater.rimHeightMeters) || !std::isfinite(crater.centralUpliftHeightMeters) ||
            !std::isfinite(crater.burialFillMeters) || !std::isfinite(crater.degradationFraction) ||
            !std::isfinite(crater.complexityBlend) || !std::isfinite(crater.impactAngleRadians) ||
            !(crater.impactAngleRadians > 0.0F) || crater.impactAngleRadians > maximumArchivedImpactAngleRadians ||
            !std::isfinite(crater.impactAzimuthRadians) || crater.hostCellIndex >= expectedCellCount) {
            return std::unexpected("Archived impact crater record contains invalid or non-finite values");
        }
    }

    if (!takeFiniteFloatVector(cursor, catalog.cellImpactFluencePerSquareKilometer, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellImpactBurialDepthMeters, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellImpactBurialFluenceFloor, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellImpactBurialFluenceCeiling, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellImpactDegradation, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellBakedImpactReliefMeters, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellMaterialOriginX, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellMaterialOriginY, expectedCellCount) ||
        !takeFiniteFloatVector(cursor, catalog.cellMaterialOriginZ, expectedCellCount)) {
        return std::unexpected("Archived impact crater per-cell arrays contain non-finite values");
    }
    takeUnsigned32Vector(cursor, catalog.cellSurfaceGenerationId, expectedCellCount);
    return catalog;
}

} // namespace derivean::engine::planetArchive
