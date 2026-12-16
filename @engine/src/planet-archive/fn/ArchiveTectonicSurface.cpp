#include "planet-archive/fn/ArchiveTectonicSurface.hpp"

#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::uint32_t tectonicSurfaceRecordSignature = 0x54434554U; // "TECT" little-endian
constexpr std::size_t tectonicSurfaceHeaderBytes = sizeof(std::uint32_t) * 2U + sizeof(std::uint64_t);
constexpr std::size_t columnDiagnosticRecordBytes = sizeof(std::uint8_t) + sizeof(double) * 11U;
constexpr std::size_t legacyTectonicsLedgerRecordBytes =
    sizeof(double) * 24U + sizeof(std::uint64_t) * 5U + sizeof(std::uint32_t) * 8U;
constexpr std::size_t extendedTectonicsLedgerExtraBytes = sizeof(double) * 7U;
constexpr std::size_t tectonicsLedgerRecordBytes = legacyTectonicsLedgerRecordBytes + extendedTectonicsLedgerExtraBytes;

[[nodiscard]] bool isValidColumnDiagnostic(
    const simulation::crustalTectonics::TectonicColumnDiagnostics& column) noexcept {
    const auto regimeByte = static_cast<std::uint8_t>(column.faultRegime);
    return regimeByte <= 3U && std::isfinite(column.faultDipRadians) &&
           std::isfinite(column.faultStrikeDirectionUnit.coordinateX) &&
           std::isfinite(column.faultStrikeDirectionUnit.coordinateY) &&
           std::isfinite(column.faultStrikeDirectionUnit.coordinateZ) &&
           std::isfinite(column.horizontalDivergencePerSecond) && std::isfinite(column.shearStrainRatePerSecond) &&
           std::isfinite(column.deviatoricStressPascals) && std::isfinite(column.yieldStressPascals) &&
           std::isfinite(column.brittleDuctileTransitionDepthMeters) &&
           std::isfinite(column.volcanicEruptionRateMetersPerSecond) &&
           std::isfinite(column.convectiveHeatFluxWattsPerSquareMeter);
}

void appendLedger(std::vector<std::byte>& bytes, const simulation::crustalTectonics::TectonicsLedger& ledger) {
    number::appendBinary64(bytes, ledger.totalSpeciesMassRelativeError);
    number::appendBinary64(bytes, ledger.advectionEnergyResidualJoules);
    number::appendBinary64(bytes, ledger.viscousDissipationEnergyJoules);
    number::appendBinary64(bytes, ledger.pressureVolumeWorkJoules);
    number::appendBinary64(bytes, ledger.netInternalEnergyChangeJoules);
    number::appendBinary64(bytes, ledger.balanceResidualJoules);
    number::appendBinary64(bytes, ledger.convectiveHeatTransportWatts);
    number::appendBinary64(bytes, ledger.eruptedVolcanicMassKilograms);
    number::appendBinary64(bytes, ledger.emergedSurfaceFluidVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.netVolcanicRadialVolumeDeltaCubicMeters);
    number::appendBinary64(bytes, ledger.emplacedSurfaceFluidVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.surfaceFluidVolumeConservationRelativeError);
    number::appendBinary64(bytes, ledger.exsolvedVolatileVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.condensedVolatileVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.petrologicDifferentiatedMassKilograms);
    number::appendBinary64(bytes, ledger.petrologicMetamorphosedMassKilograms);
    number::appendBinary64(bytes, ledger.crustalPlatenessMetric);
    number::appendBinary64(bytes, ledger.crustalRigidInteriorAreaFraction);
    number::appendBinary64(bytes, ledger.peakMountainToRiftReliefMeters);
    number::appendBinary64(bytes, ledger.maximumConvectiveVelocityMetersPerSecond);
    number::appendBinary64(bytes, ledger.maximumDivergenceRelativeResidual);
    number::appendBinary64(bytes, ledger.clippedConvectionMassKilograms);
    number::appendBinary64(bytes, ledger.clippedCrustalVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.clippedVolcanicVolumeCubicMeters);
    number::append(bytes, ledger.viscosityBelowFloorCellCount);
    number::append(bytes, ledger.viscosityInteriorCellCount);
    number::append(bytes, ledger.viscosityAboveCeilingCellCount);
    number::append(bytes, ledger.hydrostaticPressureClampCount);
    number::append(bytes, ledger.hydrostaticGravityClampCount);
    number::append(bytes, ledger.activeFaultColumnCount);
    number::append(bytes, ledger.activeThrustFaultColumnCount);
    number::append(bytes, ledger.activeNormalFaultColumnCount);
    number::append(bytes, ledger.activeStrikeSlipFaultColumnCount);
    number::append(bytes, ledger.activeVolcanicColumnCount);
    number::append(bytes, ledger.convectionSubstepCount);
    number::append(bytes, ledger.crustalDeformationSubstepCount);
    number::append(bytes, ledger.pressureSolverIterations);
    number::appendBinary64(bytes, ledger.coarseSurfaceReliefMeters);
    number::appendBinary64(bytes, ledger.crustalSurfaceReliefMeters);
    number::appendBinary64(bytes, ledger.uncondensedVolatileVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.delaminatedCrustVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.delaminatedCrustMassKilograms);
    number::appendBinary64(bytes, ledger.thermallyAblatedCrustVolumeCubicMeters);
    number::appendBinary64(bytes, ledger.thermallyAblatedCrustMassKilograms);
}

[[nodiscard]] simulation::crustalTectonics::TectonicsLedger takeLedger(std::span<const std::byte>& cursor,
                                                                       bool hasExtendedFields) noexcept {
    simulation::crustalTectonics::TectonicsLedger ledger{};
    ledger.totalSpeciesMassRelativeError = number::takeBinary64(cursor);
    ledger.advectionEnergyResidualJoules = number::takeBinary64(cursor);
    ledger.viscousDissipationEnergyJoules = number::takeBinary64(cursor);
    ledger.pressureVolumeWorkJoules = number::takeBinary64(cursor);
    ledger.netInternalEnergyChangeJoules = number::takeBinary64(cursor);
    ledger.balanceResidualJoules = number::takeBinary64(cursor);
    ledger.convectiveHeatTransportWatts = number::takeBinary64(cursor);
    ledger.eruptedVolcanicMassKilograms = number::takeBinary64(cursor);
    ledger.emergedSurfaceFluidVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.netVolcanicRadialVolumeDeltaCubicMeters = number::takeBinary64(cursor);
    ledger.emplacedSurfaceFluidVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.surfaceFluidVolumeConservationRelativeError = number::takeBinary64(cursor);
    ledger.exsolvedVolatileVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.condensedVolatileVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.petrologicDifferentiatedMassKilograms = number::takeBinary64(cursor);
    ledger.petrologicMetamorphosedMassKilograms = number::takeBinary64(cursor);
    ledger.crustalPlatenessMetric = number::takeBinary64(cursor);
    ledger.crustalRigidInteriorAreaFraction = number::takeBinary64(cursor);
    ledger.peakMountainToRiftReliefMeters = number::takeBinary64(cursor);
    ledger.maximumConvectiveVelocityMetersPerSecond = number::takeBinary64(cursor);
    ledger.maximumDivergenceRelativeResidual = number::takeBinary64(cursor);
    ledger.clippedConvectionMassKilograms = number::takeBinary64(cursor);
    ledger.clippedCrustalVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.clippedVolcanicVolumeCubicMeters = number::takeBinary64(cursor);
    ledger.viscosityBelowFloorCellCount = number::take<std::uint64_t>(cursor);
    ledger.viscosityInteriorCellCount = number::take<std::uint64_t>(cursor);
    ledger.viscosityAboveCeilingCellCount = number::take<std::uint64_t>(cursor);
    ledger.hydrostaticPressureClampCount = number::take<std::uint64_t>(cursor);
    ledger.hydrostaticGravityClampCount = number::take<std::uint64_t>(cursor);
    ledger.activeFaultColumnCount = number::take<std::uint32_t>(cursor);
    ledger.activeThrustFaultColumnCount = number::take<std::uint32_t>(cursor);
    ledger.activeNormalFaultColumnCount = number::take<std::uint32_t>(cursor);
    ledger.activeStrikeSlipFaultColumnCount = number::take<std::uint32_t>(cursor);
    ledger.activeVolcanicColumnCount = number::take<std::uint32_t>(cursor);
    ledger.convectionSubstepCount = number::take<std::uint32_t>(cursor);
    ledger.crustalDeformationSubstepCount = number::take<std::uint32_t>(cursor);
    ledger.pressureSolverIterations = number::take<std::uint32_t>(cursor);
    if (hasExtendedFields) {
        ledger.coarseSurfaceReliefMeters = number::takeBinary64(cursor);
        ledger.crustalSurfaceReliefMeters = number::takeBinary64(cursor);
        ledger.uncondensedVolatileVolumeCubicMeters = number::takeBinary64(cursor);
        ledger.delaminatedCrustVolumeCubicMeters = number::takeBinary64(cursor);
        ledger.delaminatedCrustMassKilograms = number::takeBinary64(cursor);
        ledger.thermallyAblatedCrustVolumeCubicMeters = number::takeBinary64(cursor);
        ledger.thermallyAblatedCrustMassKilograms = number::takeBinary64(cursor);
    }
    return ledger;
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encodeTectonicSurfaceState(
    const simulation::crustalTectonics::TectonicSurfaceState& surfaceState) try {
    const std::size_t totalBytes = tectonicSurfaceHeaderBytes +
                                   surfaceState.columns.size() * columnDiagnosticRecordBytes +
                                   tectonicsLedgerRecordBytes;
    if (totalBytes > maximumArchiveBytes) {
        return std::unexpected("Tectonic surface state continuation exceeds maximum archive size");
    }

    std::vector<std::byte> bytes;
    bytes.reserve(totalBytes);
    number::append(bytes, tectonicSurfaceRecordSignature);
    number::append(bytes, surfaceState.revision);
    number::append(bytes, static_cast<std::uint32_t>(surfaceState.columns.size()));

    for (const auto& column : surfaceState.columns) {
        if (!isValidColumnDiagnostic(column)) {
            return std::unexpected("Invalid non-finite tectonic column diagnostic record");
        }
        number::append(bytes, static_cast<std::uint8_t>(column.faultRegime));
        number::appendBinary64(bytes, column.faultDipRadians);
        number::appendVector(bytes, column.faultStrikeDirectionUnit);
        number::appendBinary64(bytes, column.horizontalDivergencePerSecond);
        number::appendBinary64(bytes, column.shearStrainRatePerSecond);
        number::appendBinary64(bytes, column.deviatoricStressPascals);
        number::appendBinary64(bytes, column.yieldStressPascals);
        number::appendBinary64(bytes, column.brittleDuctileTransitionDepthMeters);
        number::appendBinary64(bytes, column.volcanicEruptionRateMetersPerSecond);
        number::appendBinary64(bytes, column.convectiveHeatFluxWattsPerSquareMeter);
    }

    appendLedger(bytes, surfaceState.ledger);
    return bytes;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

std::expected<simulation::crustalTectonics::TectonicSurfaceState, std::string> decodeTectonicSurfaceState(
    std::span<const std::byte> bytes, std::uint32_t expectedColumnCount) try {
    if (bytes.size() < tectonicSurfaceHeaderBytes) {
        return std::unexpected("Truncated tectonic surface continuation header");
    }
    auto cursor = bytes;
    if (number::take<std::uint32_t>(cursor) != tectonicSurfaceRecordSignature) {
        return std::unexpected("Unknown tectonic surface continuation signature");
    }
    simulation::crustalTectonics::TectonicSurfaceState surfaceState{};
    surfaceState.revision = number::take<std::uint64_t>(cursor);
    const std::uint32_t columnCount = number::take<std::uint32_t>(cursor);
    if (columnCount != expectedColumnCount) {
        return std::unexpected("Archived tectonic surface dimensions do not match restored Voronoi sphere grid");
    }

    const std::size_t columnPayloadBytes = static_cast<std::size_t>(columnCount) * columnDiagnosticRecordBytes;
    const std::size_t legacyPayloadBytes = columnPayloadBytes + legacyTectonicsLedgerRecordBytes;
    const std::size_t extendedPayloadBytes = columnPayloadBytes + tectonicsLedgerRecordBytes;
    if (cursor.size() != legacyPayloadBytes && cursor.size() != extendedPayloadBytes) {
        return std::unexpected("Archived tectonic surface continuation length does not match column count");
    }
    const bool hasExtendedLedger = (cursor.size() == extendedPayloadBytes);

    surfaceState.columns.resize(columnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        auto& column = surfaceState.columns[columnIndex];
        const std::uint8_t regimeByte = number::take<std::uint8_t>(cursor);
        if (regimeByte > 3U) {
            return std::unexpected("Archived tectonic column diagnostic contains invalid fault regime");
        }
        column.faultRegime = static_cast<simulation::crustalTectonics::FaultRegime>(regimeByte);
        column.faultDipRadians = number::takeBinary64(cursor);
        column.faultStrikeDirectionUnit = number::takeVector(cursor);
        column.horizontalDivergencePerSecond = number::takeBinary64(cursor);
        column.shearStrainRatePerSecond = number::takeBinary64(cursor);
        column.deviatoricStressPascals = number::takeBinary64(cursor);
        column.yieldStressPascals = number::takeBinary64(cursor);
        column.brittleDuctileTransitionDepthMeters = number::takeBinary64(cursor);
        column.volcanicEruptionRateMetersPerSecond = number::takeBinary64(cursor);
        column.convectiveHeatFluxWattsPerSquareMeter = number::takeBinary64(cursor);
        if (!isValidColumnDiagnostic(column)) {
            return std::unexpected("Archived tectonic column diagnostic contains non-finite values");
        }
    }

    surfaceState.ledger = takeLedger(cursor, hasExtendedLedger);
    return surfaceState;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
