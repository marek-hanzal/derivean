// Cohesive parallel conservative aeolian wind transport & eolian weathering solver (533 lines): evaluates Shao & Lu
// (2000) / Kok et al. (2012) planetary saltation capacity, gates subaerial exposure against exact hypsometric ocean
// sea level, drives CFL-substepped zero-scatter symmetric Voronoi silicate (basalt + felsic) & surface-skin enthalpy
// transfers off crustal Airy relief above a consolidated bedrock floor while leaving dense metallic iron lag immobile,
// guarantees exact constituent/energy conservation and 1T == NT parity, and exports subaerial crater abrasion
// diffusivity for downstream ImpactCraterCatalog relaxation.
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAeolian {
namespace {

struct EdgeAeolianTransfer {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double crustInternalEnergyJoules = 0.0;
};

struct ColumnAeolianWorkspace {
    std::vector<double> cellErodibilityFactor;
    std::vector<double> cellSolidCompetence;
    std::vector<double> cellSubaerialExposure;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<EdgeAeolianTransfer> edgeTransfers;
    std::vector<double> chunkMaximumFluxRatePerSecond;
    std::vector<double> chunkSubaerialSolidAngleSteradians;
    std::vector<double> chunkTotalSolidAngleSteradians;
    std::vector<double> chunkTransportedMassKilograms;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount,
                std::size_t edgeChunkCount) {
        if (cellErodibilityFactor.size() != cellCount) {
            cellErodibilityFactor.resize(cellCount);
            cellSolidCompetence.resize(cellCount);
            cellSubaerialExposure.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram.resize(cellCount);
        }
        if (edgeRawSignedMassKilograms.size() != edgeCount) {
            edgeRawSignedMassKilograms.resize(edgeCount);
            edgeTransfers.resize(edgeCount);
        }
        if (chunkMaximumFluxRatePerSecond.size() != cellChunkCount) {
            chunkMaximumFluxRatePerSecond.resize(cellChunkCount);
            chunkSubaerialSolidAngleSteradians.resize(cellChunkCount);
            chunkTotalSolidAngleSteradians.resize(cellChunkCount);
        }
        if (chunkTransportedMassKilograms.size() != edgeChunkCount) {
            chunkTransportedMassKilograms.resize(edgeChunkCount);
        }
    }
};

} // namespace

std::expected<ColumnAeolianStepSummary, std::string> evolveColumnAeolian(planetColumns::PlanetColumns& columns,
                                                                         const time::PhysicalInterval& interval,
                                                                         std::stop_token cancellation,
                                                                         core::WorkQueue* workQueue) {
    ColumnAeolianStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column aeolian evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column aeolian evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column aeolian evolution cancelled");
    }
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double meanSurfaceTemperature =
        planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                                                     referenceEarthSurfaceTemperatureKelvin, workQueue);
    const double midpointSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    const PlanetaryAeolianRegime regime =
        evaluatePlanetaryAeolianRegime(columns, midpointSeconds, meanSurfaceTemperature);

    summary.surfaceAirDensityKilogramsPerCubicMeter = regime.surfaceAirDensityKilogramsPerCubicMeter;
    summary.optimalGrainDiameterMeters = regime.optimalGrainDiameterMeters;
    summary.saltationThresholdFrictionVelocityMetersPerSecond = regime.thresholdFrictionVelocityMetersPerSecond;
    summary.characteristicWindFrictionVelocityMetersPerSecond =
        regime.characteristicWindFrictionVelocityMetersPerSecond;
    summary.saltationMassFluxKilogramsPerMeterSecond = regime.saltationMassFluxKilogramsPerMeterSecond;
    summary.macroTopographicDiffusivitySquareMetersPerSecond = regime.macroTopographicDiffusivitySquareMetersPerSecond;
    summary.craterAbrasionDiffusivitySquareMetersPerSecond = regime.craterAbrasionDiffusivitySquareMetersPerSecond;
    if (!(regime.craterAbrasionDiffusivitySquareMetersPerSecond > 0.0) &&
        !(regime.macroTopographicDiffusivitySquareMetersPerSecond > 0.0)) {
        return summary;
    }

    double seaLevelElevationMeters = computeHydrostaticSeaLevelElevationMeters(columns, workQueue);
    const bool hasCondensedSurfaceWater = std::isfinite(columns.atmosphere.condensedSurfaceWaterMassKilograms) &&
                                          columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.0;
    const double localSubaerialMacroDiffusivity = regime.macroTopographicDiffusivitySquareMetersPerSecond;

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);

    thread_local ColumnAeolianWorkspace threadLocalWorkspace{};
    ColumnAeolianWorkspace* const workspacePointer = &threadLocalWorkspace;
    ColumnAeolianWorkspace& workspace = *workspacePointer;
    workspace.resize(cellCount, edgeCount, cellChunkCount, edgeChunkCount);

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreasPointer = grid.cellInverseAreasPerSquareMeter.data();

    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double inverseBasaltDensity = 1.0 / basaltDensity;
    constexpr double inverseFelsicDensity = 1.0 / felsicDensity;
    constexpr double inverseIronDensity = 1.0 / ironDensity;
    constexpr double basaltBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;
    constexpr double felsicBuoyancyFactor = (mantleDensity - felsicDensity) / mantleDensity;

    // Evaluates per-column solid competence, subaerial ocean-freeboard exposure, silicate-only regolith armoring,
    // unburied impact-gardened regolith factor, nonnegative elevation sensitivity d(elevation)/d(silicateMass) > 0,
    // and (before substep 0) explicit diffusion stability rate and global subaerial solid-angle totals.
    const auto refreshCellAeolianSurfaceProperties = [&](bool computeStabilityAndSolidAngleMetrics) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localMaximumRate = 0.0;
                world::CompensatedSum localSubaerialSolidAngle{};
                world::CompensatedSum localTotalSolidAngle{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto columnIndex = static_cast<std::uint32_t>(cellIndex);
                    const double subaerialExposure = computeSubaerialShorelineExposureFactor(
                        columns.elevationMeters[columnIndex], seaLevelElevationMeters);
                    const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex);
                    workspace.cellSubaerialExposure[columnIndex] = subaerialExposure;
                    workspace.cellSolidCompetence[columnIndex] = competence;
                    if (computeStabilityAndSolidAngleMetrics) {
                        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                        world::accumulate(localSubaerialSolidAngle, solidAngle * subaerialExposure);
                        world::accumulate(localTotalSolidAngle, solidAngle);
                    }

                    if (!(competence > 0.0) || !(subaerialExposure > 0.0)) {
                        workspace.cellErodibilityFactor[columnIndex] = 0.0;
                        continue;
                    }

                    const double basaltMass = columns.basaltMassKilograms[columnIndex];
                    const double felsicMass = columns.felsicMassKilograms[columnIndex];
                    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
                    const double silicateMass = basaltMass + felsicMass;
                    if (!(silicateMass > 0.0)) {
                        workspace.cellErodibilityFactor[columnIndex] = 0.0;
                        continue;
                    }
                    const double silicateVolume = basaltMass * inverseBasaltDensity + felsicMass * inverseFelsicDensity;
                    if (!(silicateVolume > 0.0)) {
                        workspace.cellErodibilityFactor[columnIndex] = 0.0;
                        continue;
                    }
                    const double totalCrustVolume = silicateVolume + surfaceIronMass * inverseIronDensity;
                    const double silicateExposureFraction =
                        totalCrustVolume > 0.0 ? std::clamp(silicateVolume / totalCrustVolume, 0.0, 1.0) : 0.0;
                    const double damageBoost =
                        aeolianBrittleDamageErodibilityGain * std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
                    const double regolithFactor =
                        hasImpactFluence
                            ? crustalImpacts::computeVertexGardenedRegolithStrength(columns.impactCraters, columnIndex)
                            : 0.0;
                    const double erodibility =
                        competence * subaerialExposure * silicateExposureFraction *
                        (1.0 + damageBoost + aeolianRegolithFluenceErodibilityGain * regolithFactor);
                    workspace.cellErodibilityFactor[columnIndex] = erodibility;

                    if (!computeStabilityAndSolidAngleMetrics || !(localSubaerialMacroDiffusivity > 0.0) ||
                        !(erodibility > 0.0)) {
                        continue;
                    }

                    // Strictly positive Airy elevation sensitivity d(elevation)/d(silicateMass) > 0 guarantees
                    // parabolic diffusion stability across all metallic iron fractions because dense iron lag remains
                    // immobile.
                    const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                    const double basaltSilicateFraction = std::clamp(basaltMass / silicateMass, 0.0, 1.0);
                    const double felsicSilicateFraction = std::max(0.0, 1.0 - basaltSilicateFraction);
                    const double elevationSensitivityMetersPerKilogram =
                        (basaltSilicateFraction * (basaltBuoyancyFactor * inverseBasaltDensity) +
                         felsicSilicateFraction * (felsicBuoyancyFactor * inverseFelsicDensity)) /
                        cellArea;
                    if (!(elevationSensitivityMetersPerKilogram > 0.0)) {
                        workspace.cellErodibilityFactor[columnIndex] = 0.0;
                        continue;
                    }
                    const double silicateDensity = silicateMass / silicateVolume;

                    double geometricConductanceSum = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
                        geometricConductanceSum += edgeMetricsPointer[edgeIndex].edgeLengthOverCenterDistance;
                    }
                    const double elevationDiffusionRatePerSecond =
                        localSubaerialMacroDiffusivity * erodibility * silicateDensity *
                        elevationSensitivityMetersPerKilogram * geometricConductanceSum;
                    const double volumetricDiffusionRatePerSecond =
                        (localSubaerialMacroDiffusivity * erodibility * geometricConductanceSum) / cellArea;
                    localMaximumRate = std::max(
                        localMaximumRate, std::max(elevationDiffusionRatePerSecond, volumetricDiffusionRatePerSecond));
                }
                if (computeStabilityAndSolidAngleMetrics) {
                    workspace.chunkMaximumFluxRatePerSecond[chunkIndex] = localMaximumRate;
                    workspace.chunkSubaerialSolidAngleSteradians[chunkIndex] =
                        world::combined(localSubaerialSolidAngle);
                    workspace.chunkTotalSolidAngleSteradians[chunkIndex] = world::combined(localTotalSolidAngle);
                }
            });
    };

    refreshCellAeolianSurfaceProperties(true);

    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkTotalSolidAngleSteradians);
    const double subaerialSolidAngle =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubaerialSolidAngleSteradians);
    const double subaerialSolidAngleFraction =
        totalSolidAngle > 0.0 ? std::clamp(subaerialSolidAngle / totalSolidAngle, 0.0, 1.0) : 0.0;
    summary.craterAbrasionDiffusivitySquareMetersPerSecond =
        regime.craterAbrasionDiffusivitySquareMetersPerSecond * subaerialSolidAngleFraction;
    summary.macroTopographicDiffusivitySquareMetersPerSecond =
        regime.macroTopographicDiffusivitySquareMetersPerSecond * subaerialSolidAngleFraction;

    if (!(localSubaerialMacroDiffusivity > 0.0) || !(subaerialSolidAngleFraction > 0.0) || edgeCount == 0U) {
        return summary;
    }

    double maximumFluxRatePerSecond = 0.0;
    for (const double chunkRate : workspace.chunkMaximumFluxRatePerSecond) {
        maximumFluxRatePerSecond = std::max(maximumFluxRatePerSecond, chunkRate);
    }
    if (!(maximumFluxRatePerSecond > 0.0)) {
        return summary;
    }

    const double rawSubsteps = std::ceil((maximumFluxRatePerSecond * durationSeconds) / aeolianExplicitStabilityNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumAeolianSubstepCount)));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);

    world::CompensatedSum totalTransportedMassSum{};
    std::uint32_t executedSubsteps = 0U;
    for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column aeolian evolution cancelled");
        }
        if (substepIndex > 0U) {
            if (hasCondensedSurfaceWater) {
                seaLevelElevationMeters = computeHydrostaticSeaLevelElevationMeters(columns, workQueue);
            }
            refreshCellAeolianSurfaceProperties(false);
        }

        // 1. Raw downslope aeolian silicate mass flux across each subaerial Voronoi edge (+ = first -> second).
        //    Driving potential uses crustal Airy relief bounded by actual surface elevation drop so sand never flows
        //    uphill against gravity and deep-mantle Pratt thermal swells cannot strip uniform basalt crust.
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& metrics = edgeMetricsPointer[edgeIndex];
                    const std::uint32_t first = metrics.firstCellIndex;
                    const std::uint32_t second = metrics.secondCellIndex;
                    const double surfaceElevationDifference =
                        columns.elevationMeters[first] - columns.elevationMeters[second];
                    if (!(std::abs(surfaceElevationDifference) > 1.0e-3)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const bool firstIsDonor = surfaceElevationDifference > 0.0;
                    const std::uint32_t donor = firstIsDonor ? first : second;
                    const std::uint32_t receiver = firstIsDonor ? second : first;
                    const double receiverSubaerial = workspace.cellSubaerialExposure[receiver];
                    if (!(workspace.cellSolidCompetence[donor] > 0.0) ||
                        !(workspace.cellSolidCompetence[receiver] > 0.0) ||
                        !(workspace.cellSubaerialExposure[donor] > 0.0) || !(receiverSubaerial > 0.0) ||
                        !(workspace.cellErodibilityFactor[donor] > 0.0)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const double donorBasaltMass = columns.basaltMassKilograms[donor];
                    const double donorFelsicMass = columns.felsicMassKilograms[donor];
                    const double donorSilicateMass = donorBasaltMass + donorFelsicMass;
                    if (!(donorSilicateMass > 0.0)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const double donorSilicateVolume =
                        donorBasaltMass * inverseBasaltDensity + donorFelsicMass * inverseFelsicDensity;
                    if (!(donorSilicateVolume > 0.0)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const double donorInverseArea = hasInverseAreas
                                                        ? inverseAreasPointer[donor]
                                                        : (1.0 / std::max(grid.cellAreasSquareMeters[donor], 1.0));
                    const double receiverInverseArea =
                        hasInverseAreas ? inverseAreasPointer[receiver]
                                        : (1.0 / std::max(grid.cellAreasSquareMeters[receiver], 1.0));
                    const double donorCrustalElevationMeters =
                        (basaltBuoyancyFactor * donorBasaltMass * inverseBasaltDensity +
                         felsicBuoyancyFactor * donorFelsicMass * inverseFelsicDensity) *
                        donorInverseArea;
                    const double receiverCrustalElevationMeters =
                        (basaltBuoyancyFactor * columns.basaltMassKilograms[receiver] * inverseBasaltDensity +
                         felsicBuoyancyFactor * columns.felsicMassKilograms[receiver] * inverseFelsicDensity) *
                        receiverInverseArea;
                    const double crustalElevationDropMeters =
                        donorCrustalElevationMeters - receiverCrustalElevationMeters;
                    const double drivingElevationDropMeters =
                        std::min(std::abs(surfaceElevationDifference), std::max(0.0, crustalElevationDropMeters));
                    if (!(drivingElevationDropMeters > 1.0e-3)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const double donorSilicateDensity = donorSilicateMass / donorSilicateVolume;
                    const double effectiveDiffusivity =
                        localSubaerialMacroDiffusivity * workspace.cellErodibilityFactor[donor] * receiverSubaerial;
                    const double rawMass = effectiveDiffusivity * drivingElevationDropMeters *
                                           metrics.edgeLengthOverCenterDistance * substepDurationSeconds *
                                           donorSilicateDensity;
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = firstIsDonor ? rawMass : -rawMass;
                }
            });

        // 2. Per-cell donor silicate positivity limiter (respecting consolidated bedrock floor) and surface-skin
        //    specific enthalpy clamped safely above donor CMB internal energy floor.
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double outgoingSilicateMass = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  workspace.edgeRawSignedMassKilograms[edgeIndex];
                        if (signedMass > 0.0) {
                            outgoingSilicateMass += signedMass;
                        }
                    }
                    const double basaltMass = columns.basaltMassKilograms[cellIndex];
                    const double felsicMass = columns.felsicMassKilograms[cellIndex];
                    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
                    const double silicateMass = basaltMass + felsicMass;
                    const double silicateVolume = basaltMass * inverseBasaltDensity + felsicMass * inverseFelsicDensity;
                    const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double silicateThicknessMeters = silicateVolume / cellArea;
                    const double erodibleThicknessFraction =
                        silicateThicknessMeters > minimumErodibleSilicateCrustThicknessMeters
                            ? std::clamp((silicateThicknessMeters - minimumErodibleSilicateCrustThicknessMeters) /
                                             silicateThicknessMeters,
                                         0.0, 1.0)
                            : 0.0;
                    const double erodibleSilicateMass = silicateMass * erodibleThicknessFraction;
                    const double maximumDonorMass =
                        std::min(maximumAeolianDonorCrustFractionPerSubstep * silicateMass, 0.5 * erodibleSilicateMass);
                    const double massLimiter = outgoingSilicateMass > maximumDonorMass && outgoingSilicateMass > 0.0
                                                   ? (maximumDonorMass / outgoingSilicateMass)
                                                   : (maximumDonorMass > 0.0 ? 1.0 : 0.0);
                    workspace.cellDonorLimiter[cellIndex] = massLimiter;

                    double donorSurfaceSpecificEnthalpy = 0.0;
                    if (outgoingSilicateMass > 0.0 && massLimiter > 0.0 && silicateMass > 0.0) {
                        const double transferredFelsicFraction = std::clamp(felsicMass / silicateMass, 0.0, 1.0);
                        const double rawSurfaceSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                            columns.surfaceTemperatureKelvin[cellIndex], transferredFelsicFraction, 0.0);
                        const double limitedOutgoingSilicateMass = outgoingSilicateMass * massLimiter;
                        const double remainingSilicateFraction =
                            std::clamp(1.0 - (limitedOutgoingSilicateMass / silicateMass), 0.0, 1.0);
                        const double remainingCrustMass =
                            std::max(0.0, silicateMass * remainingSilicateFraction + surfaceIronMass);
                        const double remainingFelsicFraction =
                            remainingCrustMass > 0.0
                                ? std::clamp((felsicMass * remainingSilicateFraction) / remainingCrustMass, 0.0, 1.0)
                                : 0.0;
                        const double remainingIronFraction =
                            remainingCrustMass > 0.0 ? std::clamp(surfaceIronMass / remainingCrustMass, 0.0, 1.0) : 0.0;
                        const auto remainingPhase =
                            planetColumns::computeCrustPhaseProperties(remainingFelsicFraction, remainingIronFraction);
                        const double minimumRetainedEnergyJoules = remainingCrustMass *
                                                                   remainingPhase.specificHeatJoulesPerKilogramKelvin *
                                                                   material::cosmicMicrowaveBackgroundTemperatureKelvin;
                        const double availableWithdrawalEnergyJoules =
                            std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] - minimumRetainedEnergyJoules);
                        const double maximumSpecificEnthalpy =
                            limitedOutgoingSilicateMass > 0.0
                                ? ((0.95 * availableWithdrawalEnergyJoules) / limitedOutgoingSilicateMass)
                                : 0.0;
                        donorSurfaceSpecificEnthalpy =
                            std::clamp(rawSurfaceSpecificEnthalpy, 0.0, maximumSpecificEnthalpy);
                    }
                    workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram[cellIndex] =
                        donorSurfaceSpecificEnthalpy;
                }
            });

        // 3. Finalize signed silicate constituent & surface-skin enthalpy transfers per edge (+ = first -> second).
        //    Dense metallic iron lag remains strictly immobile (surfaceIron change == 0).
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                world::CompensatedSum chunkMass{};
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const double rawSignedMass = workspace.edgeRawSignedMassKilograms[edgeIndex];
                    if (rawSignedMass == 0.0) {
                        workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                        continue;
                    }
                    const auto& metrics = edgeMetricsPointer[edgeIndex];
                    const bool firstIsDonor = rawSignedMass > 0.0;
                    const std::uint32_t donor = firstIsDonor ? metrics.firstCellIndex : metrics.secondCellIndex;
                    const double donorBasaltMass = columns.basaltMassKilograms[donor];
                    const double donorFelsicMass = columns.felsicMassKilograms[donor];
                    const double donorSilicateMass = donorBasaltMass + donorFelsicMass;
                    const double donorLimiter = workspace.cellDonorLimiter[donor];
                    if (!(donorSilicateMass > 0.0) || !(donorLimiter > 0.0)) {
                        workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                        continue;
                    }
                    const double limitedMass = std::abs(rawSignedMass) * donorLimiter;
                    const double transferFraction = std::clamp(limitedMass / donorSilicateMass, 0.0, 1.0);
                    const double sign = firstIsDonor ? 1.0 : -1.0;
                    const double movedBasalt = donorBasaltMass * transferFraction;
                    const double movedFelsic = donorFelsicMass * transferFraction;
                    const double movedSilicate = movedBasalt + movedFelsic;
                    const double movedEnergy =
                        movedSilicate * workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram[donor];
                    workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{
                        .basaltMassKilograms = sign * movedBasalt,
                        .felsicMassKilograms = sign * movedFelsic,
                        .crustInternalEnergyJoules = sign * movedEnergy,
                    };
                    world::accumulate(chunkMass, movedSilicate);
                }
                workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkMass);
            });

        const double substepTransportedMass =
            planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms);
        if (!(substepTransportedMass > 0.0)) {
            break;
        }
        world::accumulate(totalTransportedMassSum, substepTransportedMass);
        ++executedSubsteps;

        // 4. Zero-scatter parallel cell gather guaranteeing bitwise 1T == NT parity, exact antisymmetric zero-sum
        //    conservation of silicate mass & crustal internal energy, and exact crustal enthalpy inversion.
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double deltaBasalt = 0.0;
                    double deltaFelsic = 0.0;
                    double deltaEnergy = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double outwardSign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        const auto& transfer = workspace.edgeTransfers[edgeIndex];
                        deltaBasalt -= outwardSign * transfer.basaltMassKilograms;
                        deltaFelsic -= outwardSign * transfer.felsicMassKilograms;
                        deltaEnergy -= outwardSign * transfer.crustInternalEnergyJoules;
                    }
                    if (deltaBasalt == 0.0 && deltaFelsic == 0.0 && deltaEnergy == 0.0) {
                        continue;
                    }
                    columns.basaltMassKilograms[cellIndex] =
                        std::max(0.0, columns.basaltMassKilograms[cellIndex] + deltaBasalt);
                    columns.felsicMassKilograms[cellIndex] =
                        std::max(0.0, columns.felsicMassKilograms[cellIndex] + deltaFelsic);
                    columns.crustInternalEnergyJoules[cellIndex] =
                        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaEnergy);
                    const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                    columns.felsicMassKilograms[cellIndex] +
                                                    columns.surfaceIronMassKilograms[cellIndex];
                    if (updatedCrustMass > 0.0) {
                        const double felsicFraction =
                            std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                        const double ironFraction =
                            std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                        const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                        const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
                            columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phase);
                        columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
                        columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
                    }
                }
            });

        planetColumns::computeColumnIsostasy(columns, workQueue);
    }

    summary.transportSubsteps = executedSubsteps;
    summary.transportedCrustMassKilograms = world::combined(totalTransportedMassSum);
    return summary;
}

} // namespace derivean::simulation::columnAeolian
