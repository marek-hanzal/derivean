#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceBolides {
namespace detail {

std::vector<ActiveBallisticEjectaVoxel> buildSurvivingMeteoriteDepositedBoulders(
    const ActiveIncomingBolide& bolide, double planetRadiusMeters, double ambientKelvin,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, std::size_t bolideEntryBatchIndex) {
    std::vector<ActiveBallisticEjectaVoxel> boulders;
    const double projectileDensityKilogramsPerCubicMeter =
        std::max(bolide.forecast.projectileDensityKilogramsPerCubicMeter, 500.0);
    const double projectileVolumeCubicMeters =
        bolide.forecast.predictedAccretedVolumeCubicMeters > 0.0
            ? bolide.forecast.predictedAccretedVolumeCubicMeters
            : (bolide.forecast.projectileMassKilograms / projectileDensityKilogramsPerCubicMeter);
    if (!std::isfinite(projectileVolumeCubicMeters) || !(projectileVolumeCubicMeters > 0.0)) {
        return boulders;
    }

    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const glm::dvec3 impactNormalUnit = glm::normalize(glm::dvec3{bolide.forecast.impactDirectionUnit.coordinateX,
                                                                  bolide.forecast.impactDirectionUnit.coordinateY,
                                                                  bolide.forecast.impactDirectionUnit.coordinateZ});
    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(impactNormalUnit, safeRadiusMeters);
    glm::dvec2 impactChartMeters{0.0, 0.0};
    if (!projectDirectionToPatchChartMeters(chartAnchor.east, chartAnchor.up, chartAnchor.south, impactNormalUnit,
                                            safeRadiusMeters, impactChartMeters)) {
        return boulders;
    }

    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(bolide.forecast));
    const double specificHeatJoulesPerKilogramKelvin =
        bolide.forecast.isMetallicIron ? speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin
                                       : speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
    const double safeAmbientKelvin = std::max(ambientKelvin, 120.0);
    const double landingTemperatureKelvin = std::max(safeAmbientKelvin, bolide.surfaceTemperatureKelvin);
    const double surfaceImpactSpeedMetersPerSecond =
        bolide.forecast.atmosphericEntryEvaluated ? std::max(bolide.forecast.surfaceImpactSpeedMetersPerSecond, 0.0)
                                                  : std::max(bolide.forecast.impactSpeedMetersPerSecond, 0.0);
    const double incomingVelocityLength = glm::length(bolide.impactVelocityWorldMetersPerSecond);
    const glm::dvec3 surfaceImpactVelocityWorldMetersPerSecond =
        (std::isfinite(incomingVelocityLength) && incomingVelocityLength > 1.0e-6)
            ? ((bolide.impactVelocityWorldMetersPerSecond / incomingVelocityLength) * surfaceImpactSpeedMetersPerSecond)
            : (-impactNormalUnit * surfaceImpactSpeedMetersPerSecond);

    const double rawDiameterMeters =
        std::max(bolide.forecast.projectileDiameterMeters, localBolideVoxelMinimumEdgeMeters);
    const int baseSpanCells =
        std::clamp<int>(static_cast<int>(std::ceil(rawDiameterMeters * depositedVoxelCellsPerMeter)), 1, 4);
    const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    const double singleFootprintAreaSquareMeters =
        static_cast<double>(baseSpanCells * baseSpanCells) * cellAreaSquareMeters;
    constexpr double maximumSingleBoulderHeightMeters = 4.0;
    const int tileSideCount =
        (projectileVolumeCubicMeters / singleFootprintAreaSquareMeters) > maximumSingleBoulderHeightMeters
            ? std::clamp<int>(static_cast<int>(std::ceil(
                                  std::sqrt(projectileVolumeCubicMeters /
                                            (singleFootprintAreaSquareMeters * maximumSingleBoulderHeightMeters)))),
                              1, 8)
            : 1;
    const int spanCells = tileSideCount > 1 ? 4 : baseSpanCells;
    const double tileFootprintAreaSquareMeters = static_cast<double>(spanCells * spanCells) * cellAreaSquareMeters;
    const double totalFootprintAreaSquareMeters =
        static_cast<double>(tileSideCount * tileSideCount) * tileFootprintAreaSquareMeters;
    const double cellAddedHeightMeters = std::min(projectileVolumeCubicMeters / totalFootprintAreaSquareMeters,
                                                  static_cast<double>(maximumDepositedColumnHeightMeters));
    const double pieceVolumeCubicMeters = cellAddedHeightMeters * tileFootprintAreaSquareMeters;
    const float voxelEdgeMeters = static_cast<float>(static_cast<double>(spanCells) * depositedVoxelCellSizeMeters);
    const double coolingCoefficient = ballisticVoxels::computeFixedSkinVoxelRadiativeCoolingCoefficient(
        voxelEdgeMeters, meteoriteProfile.radiativeEmissivity, projectileDensityKilogramsPerCubicMeter,
        specificHeatJoulesPerKilogramKelvin);

    const int totalCellsPerSide = tileSideCount * spanCells;
    const std::int32_t originCellX = static_cast<std::int32_t>(std::floor(
        impactChartMeters.x * depositedVoxelCellsPerMeter - 0.5 * static_cast<double>(totalCellsPerSide) + 0.5));
    const std::int32_t originCellY = static_cast<std::int32_t>(std::floor(
        impactChartMeters.y * depositedVoxelCellsPerMeter - 0.5 * static_cast<double>(totalCellsPerSide) + 0.5));

    std::array<float, 16U> cellDeltas{};
    for (int slot = 0; slot < spanCells * spanCells; ++slot) {
        cellDeltas[static_cast<std::size_t>(slot)] = static_cast<float>(cellAddedHeightMeters);
    }

    boulders.reserve(static_cast<std::size_t>(tileSideCount) * static_cast<std::size_t>(tileSideCount));
    for (int tileY = 0; tileY < tileSideCount; ++tileY) {
        for (int tileX = 0; tileX < tileSideCount; ++tileX) {
            const std::int32_t baseCellX = originCellX + tileX * spanCells;
            const std::int32_t baseCellY = originCellY + tileY * spanCells;
            const glm::dvec2 tileCenterMeters =
                computeDepositedVoxelFootprintCenterMeters(baseCellX, baseCellY, static_cast<std::uint8_t>(spanCells));
            const glm::dvec3 tileDirectionUnit = computeChartPointUnitDirection(
                chartAnchor.east, chartAnchor.up, chartAnchor.south, tileCenterMeters, safeRadiusMeters);
            const glm::dvec3 tileWorldPositionMeters =
                tileDirectionUnit * (safeRadiusMeters + bolide.groundElevationMeters + 0.5 * cellAddedHeightMeters);
            boulders.push_back(ActiveBallisticEjectaVoxel{
                .launchTimestamp = bolide.forecast.impactTimestamp,
                .sourceImpactTimestamp = bolide.forecast.impactTimestamp,
                .launchWorldPositionMeters = tileWorldPositionMeters,
                .targetWorldPositionMeters = tileWorldPositionMeters,
                .worldPositionMeters = tileWorldPositionMeters,
                .worldVelocityMetersPerSecond = surfaceImpactVelocityWorldMetersPerSecond,
                .chartUpUnit = chartAnchor.up,
                .chartEastUnit = chartAnchor.east,
                .chartSouthUnit = chartAnchor.south,
                .voxelGridOrientation = bolide.voxelGridOrientation,
                .voxelEdgeMeters = voxelEdgeMeters,
                .densityKilogramsPerCubicMeter = static_cast<float>(projectileDensityKilogramsPerCubicMeter),
                .specificHeatJoulesPerKilogramKelvin = static_cast<float>(specificHeatJoulesPerKilogramKelvin),
                .radiativeEmissivity = meteoriteProfile.radiativeEmissivity,
                .initialTemperatureKelvin = static_cast<float>(landingTemperatureKelvin),
                .temperatureKelvin = static_cast<float>(landingTemperatureKelvin),
                .ambientTemperatureKelvin = static_cast<float>(safeAmbientKelvin),
                .radiativeCoolingRateCoefficient = coolingCoefficient,
                .matteAlbedoRgb = meteoriteProfile.matteAlbedoRgb,
                .flightDurationSeconds = 0.0,
                .maximumLifetimeSeconds = 0.0,
                .targetBaseCellX = baseCellX,
                .targetBaseCellY = baseCellY,
                .targetSpanCells = static_cast<std::uint8_t>(spanCells),
                .targetCellAddedHeightMeters = cellDeltas,
                .physicalVolumeCubicMeters = pieceVolumeCubicMeters,
                .materialSeed = static_cast<std::uint32_t>(
                    (bolide.forecast.eventIdentifier ^ static_cast<std::uint64_t>(tileY * 8 + tileX)) & 0xFFFFFFFFULL),
                .pendingLocalCauseBatchIndex = bolideEntryBatchIndex,
                .settled = true,
                .isMacroStreamEvent = bolide.forecast.isMacroStreamEvent,
            });
        }
    }
    return boulders;
}

void applyCommittedBolideHistoryBindings(LiveBolideCraterLedger* mutableLedger,
                                         std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                         LiveSurfaceBolideStepOutcome& outcome,
                                         const simulation::history::CommittedEventBatchResult& committedBatch) {
    const auto resolveIdentifier = [&](std::size_t batchIndex) noexcept -> std::uint64_t {
        return batchIndex < committedBatch.assignedEventIdentifiers.size()
                   ? committedBatch.assignedEventIdentifiers[batchIndex]
                   : simulation::history::invalidHistoryEventIdentifier;
    };
    for (const LiveBolideHistoryBinding& binding : outcome.pendingHistoryBindings) {
        const std::uint64_t assignedIdentifier = resolveIdentifier(binding.batchEntryIndex);
        const std::uint64_t causeIdentifier =
            binding.causeBatchEntryIndex != simulation::history::noLocalCauseEventIndex
                ? resolveIdentifier(binding.causeBatchEntryIndex)
                : simulation::history::invalidHistoryEventIdentifier;
        if (binding.targetKind == LiveBolideHistoryBindingTargetKind::ImpactEventRecord) {
            if (binding.targetIndex < outcome.newlyImpactedEvents.size()) {
                outcome.newlyImpactedEvents[binding.targetIndex].bolideHistoryEventIdentifier = assignedIdentifier;
            }
        } else if (binding.targetKind == LiveBolideHistoryBindingTargetKind::CraterEdit) {
            if (mutableLedger != nullptr && binding.targetIndex < mutableLedger->craters.size()) {
                auto& committedCrater = mutableLedger->craters[binding.targetIndex];
                committedCrater.historyEventIdentifier = assignedIdentifier;
                committedCrater.causeEventIdentifier = causeIdentifier;
            }
            if (binding.newlyImpactedCraterIndex < outcome.newlyImpactedCraters.size()) {
                outcome.newlyImpactedCraters[binding.newlyImpactedCraterIndex].historyEventIdentifier =
                    assignedIdentifier;
                outcome.newlyImpactedCraters[binding.newlyImpactedCraterIndex].causeEventIdentifier = causeIdentifier;
            }
            if (binding.newlyImpactedEventIndex < outcome.newlyImpactedEvents.size() &&
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit.has_value()) {
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit->historyEventIdentifier =
                    assignedIdentifier;
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit->causeEventIdentifier =
                    causeIdentifier;
            }
        } else if (binding.targetKind == LiveBolideHistoryBindingTargetKind::DepositedPatch) {
            if (mutableLedger != nullptr && binding.targetIndex < mutableLedger->depositedVoxelPatches.size()) {
                auto& committedPatch = mutableLedger->depositedVoxelPatches[binding.targetIndex];
                if (committedPatch.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                    committedPatch.historyEventIdentifier = assignedIdentifier;
                }
                if (committedPatch.causeEventIdentifier == simulation::history::invalidHistoryEventIdentifier &&
                    causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    committedPatch.causeEventIdentifier = causeIdentifier;
                }
            }
        }
    }
    for (ActiveBallisticEjectaVoxel& ejecta : ejectaVoxels) {
        if (ejecta.pendingLocalCauseBatchIndex != simulation::history::noLocalCauseEventIndex) {
            const std::uint64_t resolvedCause = resolveIdentifier(ejecta.pendingLocalCauseBatchIndex);
            if (resolvedCause != simulation::history::invalidHistoryEventIdentifier) {
                ejecta.causeHistoryEventIdentifier = resolvedCause;
            }
            ejecta.pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
        }
    }
}

} // namespace detail

void bindCommittedLiveSurfaceBolideHistoryIdentifiers(
    LiveSurfaceBolideSystem& system, LiveSurfaceBolideStepOutcome& outcome,
    const simulation::history::CommittedEventBatchResult& committedBatch) {
    if (system.craterLedger && !outcome.pendingHistoryBindings.empty()) {
        auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
        detail::applyCommittedBolideHistoryBindings(updatedLedger.get(), system.ejectaVoxels, outcome, committedBatch);
        system.craterLedger = std::move(updatedLedger);
    } else {
        detail::applyCommittedBolideHistoryBindings(nullptr, system.ejectaVoxels, outcome, committedBatch);
    }
}

} // namespace derivean::engine::surfaceBolides
