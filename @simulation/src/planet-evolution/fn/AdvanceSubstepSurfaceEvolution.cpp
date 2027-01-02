#include "planet-evolution/fn/AdvanceSubstepSurfaceEvolution.hpp"

#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-biosphere/fn/EvolveColumnBiosphere.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-hydrosphere/fn/ClearHydrosphereClimateContext.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace derivean::simulation::planetEvolution::detail {
namespace {

struct QuasiStaticBedrockRefreshContext {
    const QuasiStaticBedrockSnapshot* snapshot = nullptr;
    double retentionFactor = 0.0;
};

void refreshBedrockElevationFromQuasiStaticContext(planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue,
                                                   const void* rawContext) {
    const auto* context = static_cast<const QuasiStaticBedrockRefreshContext*>(rawContext);
    if (context != nullptr && context->snapshot != nullptr) {
        refreshQuasiStaticBedrockElevation(columns, *context->snapshot, context->retentionFactor, workQueue);
    } else {
        planetColumns::refreshColumnIsostasyPreservingFlexure(columns, workQueue);
    }
}

void captureMarineSeaIceAreaCoverSnapshot(const planetColumns::PlanetColumns& columns,
                                          std::vector<double>& marineSeaIceFractionSnapshot) {
    const std::size_t cellCount = columns.columnCount();
    marineSeaIceFractionSnapshot.assign(cellCount, -1.0);
    if (columns.waterMassKilograms.size() != cellCount || columns.surfaceIceMassKilograms.size() != cellCount ||
        columns.surfaceIceFraction.size() != cellCount) {
        return;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0 && columns.surfaceIceMassKilograms[cellIndex] > 0.0) {
            marineSeaIceFractionSnapshot[cellIndex] = columns.surfaceIceFraction[cellIndex];
        }
    }
}

void restoreMarineSeaIceAreaCoverAfterPoreWaterExchange(planetColumns::PlanetColumns& columns,
                                                        const std::vector<double>& marineSeaIceFractionSnapshot) {
    const std::size_t cellCount = columns.columnCount();
    if (marineSeaIceFractionSnapshot.size() != cellCount || columns.waterMassKilograms.size() != cellCount ||
        columns.surfaceIceMassKilograms.size() != cellCount || columns.surfaceIceFraction.size() != cellCount) {
        return;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double priorAreaCoverFraction = marineSeaIceFractionSnapshot[cellIndex];
        if (priorAreaCoverFraction > 0.0 && columns.waterMassKilograms[cellIndex] > 0.0 &&
            columns.surfaceIceMassKilograms[cellIndex] > 0.0) {
            columns.surfaceIceFraction[cellIndex] = std::clamp(priorAreaCoverFraction, 1.0e-12, 1.0);
        }
    }
}

} // namespace

std::expected<void, std::string> advanceSubstepSurfaceEvolutionInto(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const columnAtmosphere::VolcanicAtmosphereForcing& volcanicForcing, const PlanetStepInputs& inputs,
    PlanetStepResult& resultInOut, SubstepSurfaceEvolutionOutput& output,
    columnHydrosphere::HydrosphereErosionClimateContext& erosionClimateContext,
    columnClimate::StepClimateTransferCache* stepClimateCache, const QuasiStaticBedrockSnapshot* quasiStaticBedrock,
    double quasiStaticBedrockRetentionFactor) {
    resetSubstepSurfaceEvolutionOutput(output);
    columnHydrosphere::resetHydrosphereErosionClimateContext(erosionClimateContext);
    const double halfSubstepSeaIceDurationSeconds = 0.5 * substepInterval.durationSeconds.toDouble();
    const QuasiStaticBedrockRefreshContext quasiStaticRefreshContext{
        .snapshot = quasiStaticBedrock,
        .retentionFactor = quasiStaticBedrockRetentionFactor,
    };
    const planetColumns::BedrockElevationRefreshHook quasiStaticRefreshHook{
        .refreshFunction = &refreshBedrockElevationFromQuasiStaticContext,
        .context = &quasiStaticRefreshContext,
    };
    const planetColumns::BedrockElevationRefreshHook* activeBedrockRefreshHook =
        quasiStaticBedrock != nullptr ? &quasiStaticRefreshHook : nullptr;

    // Engine 4: Coupled volatile & atmosphere evolution refreshing surface pressure, density, albedo, and water.
    // Re-level existing spatial oceans onto post-tectonics, post-flexure topography first with
    // applyCoupledWaterLoadIsostasy = false (preSurfaceFlexure already applied true submarine (rho_m - rho_w) * g
    // restoring stiffness) so ocean Bond albedo, trench depths, and marine carbonate placement strictly match the
    // updated coastline without 1.435x Airy amplification.
    double substepWeatheredCarbonDioxideMassKilograms = 0.0;
    const bool atmospherePathActive = hasActiveAtmospherePath(columns);
    scratchMemory::ScopedPooledVector<double> marineSeaIceFractionScratch(
        quasiStaticBedrock != nullptr ? columns.columnCount() : 0U);
    auto& marineSeaIceFractionSnapshot = marineSeaIceFractionScratch.get();
    if (atmospherePathActive) {
        if (auto releveled = columnHydrosphere::relevelHydrostaticSurfaceBasins(columns, inputs.cancellation,
                                                                                inputs.workQueue, false);
            !releveled) {
            return std::unexpected("Column hydrosphere (pre-atmosphere): " + releveled.error());
        }
        if (quasiStaticBedrock != nullptr) {
            captureMarineSeaIceAreaCoverSnapshot(columns, marineSeaIceFractionSnapshot);
        }
        auto atmosphereStep = columnAtmosphere::evolveColumnAtmosphere(columns, substepInterval, volcanicForcing,
                                                                       inputs.cancellation, inputs.workQueue);
        if (!atmosphereStep) {
            return std::unexpected("Column atmosphere: " + atmosphereStep.error());
        }
        if (quasiStaticBedrock != nullptr) {
            restoreMarineSeaIceAreaCoverAfterPoreWaterExchange(columns, marineSeaIceFractionSnapshot);
        }
        substepWeatheredCarbonDioxideMassKilograms = atmosphereStep->weatheredCarbonDioxideMassKilograms;
        accumulateAtmosphereSummary(resultInOut.atmosphere, *atmosphereStep);
        planetColumns::invokeBedrockElevationRefresh(columns, inputs.workQueue, activeBedrockRefreshHook);
    }

    // Engine 4b (Slice H1): Spatial hydrologic P-E weather cycle & Fill-Spill-Merge disconnected basins so condensed
    // oceans/lakes populate authoritative columns.waterMassKilograms BEFORE biosphere, surface erosion & aeolian.
    // On airless/non-atmospheric runs, preSurfaceFlexure just ran with no intervening ocean re-leveling or climate
    // sea-level change, so disable coupled local Airy water-load amplification; on atmospheric runs, trenches are
    // already hydrostatically filled by Engine 4 re-leveling (exact fixed point), while genuine sea-level and
    // continental-ice GIA changes retain coupled Airy loading.
    const bool needHydrosphereClimateContext =
        inputs.enableSurfaceErosion ||
        (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0);
    const bool applyCoupledWaterLoadIsostasy = atmospherePathActive && (quasiStaticBedrock == nullptr);
    auto preAeolianHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
        columns, substepInterval, inputs.cancellation, inputs.workQueue, true,
        needHydrosphereClimateContext ? &erosionClimateContext : nullptr, &output.substepOceanBasalHeatFlux,
        stepClimateCache, halfSubstepSeaIceDurationSeconds, applyCoupledWaterLoadIsostasy);
    if (!preAeolianHydrosphere) {
        return std::unexpected("Column hydrosphere: " + preAeolianHydrosphere.error());
    }
    accumulateHydrosphereSummary(resultInOut.hydrosphere, *preAeolianHydrosphere);
    if (quasiStaticBedrock != nullptr) {
        captureMarineSeaIceAreaCoverSnapshot(columns, marineSeaIceFractionSnapshot);
    }

    // Engine 4c (Slices B0-B1): Global O2-C_org-O3 biogeochemistry, pedogenic soil, continuous terrestrial flora & O3.
    if (columns.parameters.enableBiosphere && columns.parameters.enableAtmosphere) {
        const columnBiosphere::BiosphereStepForcing biosphereForcing{
            .volcanicMagmaMassKilograms = volcanicForcing.ridgeBasaltEmplacedKilograms +
                                          volcanicForcing.decompressionMeltEmplacedKilograms +
                                          volcanicForcing.arcFelsicProducedKilograms,
            .subductedBasaltRecycledKilograms = volcanicForcing.subductedBasaltRecycledKilograms,
            .weatheredCarbonDioxideMassKilograms = substepWeatheredCarbonDioxideMassKilograms,
            .climateContext = erosionClimateContext.valid ? &erosionClimateContext : nullptr,
        };
        auto biosphereStep = columnBiosphere::evolveColumnBiosphere(columns, substepInterval, biosphereForcing,
                                                                    inputs.cancellation, inputs.workQueue);
        if (!biosphereStep) {
            return std::unexpected("Column biosphere: " + biosphereStep.error());
        }
        accumulateBiosphereSummary(resultInOut.biosphere, *biosphereStep);
    }

    // Engine 4d (Slice D3): Conservative deep-time fluvial stream-power incision/deposition & coastal wave abrasion.
    double substepErosionTransportedMassKilograms = 0.0;
    if (inputs.enableSurfaceErosion) {
        auto erosion = columnErosion::evolveColumnSurfaceErosion(columns, substepInterval, erosionClimateContext,
                                                                 inputs.cancellation, inputs.workQueue,
                                                                 &output.erosionResurfacing, activeBedrockRefreshHook);
        if (!erosion) {
            return std::unexpected("Column surface erosion: " + erosion.error());
        }
        accumulateErosionSummary(resultInOut.erosion, *erosion);
        substepErosionTransportedMassKilograms = erosion->transportedCrustMassKilograms;
    }

    // Engine 3b (Slice A2): Physical aeolian wind transport & eolian crater abrasion reading fresh post-atmosphere &
    // post-biosphere surface pressure, air density, albedo, ocean water state, and refreshed flexed elevation.
    double substepAeolianTransportedMassKilograms = 0.0;
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        auto aeolian =
            columnAeolian::evolveColumnAeolian(columns, substepInterval, inputs.cancellation, inputs.workQueue,
                                               erosionClimateContext.valid ? &erosionClimateContext : nullptr,
                                               &output.cellStepAeolianCraterExposure, activeBedrockRefreshHook);
        if (!aeolian) {
            return std::unexpected("Column aeolian: " + aeolian.error());
        }
        accumulateAeolianSummary(resultInOut.aeolian, *aeolian);
        output.aeolianCraterDiffusivitySquareMetersPerSecond = aeolian->craterAbrasionDiffusivitySquareMetersPerSecond;
        substepAeolianTransportedMassKilograms = aeolian->transportedCrustMassKilograms;
    } else {
        accumulateAeolianSummary(resultInOut.aeolian, columnAeolian::ColumnAeolianStepSummary{});
    }

    if (quasiStaticBedrock != nullptr) {
        restoreMarineSeaIceAreaCoverAfterPoreWaterExchange(columns, marineSeaIceFractionSnapshot);
    }
    output.surfaceTransportedCrustMassKilograms =
        substepAeolianTransportedMassKilograms + substepErosionTransportedMassKilograms;
    // Both evolveColumnSurfaceErosion and evolveColumnAeolian already invoke bedrock elevation refresh after every
    // transport pass that modifies crust mass; no redundant full-planet isostasy refresh is needed here.
    return {};
}

std::expected<SubstepSurfaceEvolutionOutput, std::string> advanceSubstepSurfaceEvolution(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const columnAtmosphere::VolcanicAtmosphereForcing& volcanicForcing, const PlanetStepInputs& inputs,
    PlanetStepResult& resultInOut, columnClimate::StepClimateTransferCache* stepClimateCache,
    const QuasiStaticBedrockSnapshot* quasiStaticBedrock, double quasiStaticBedrockRetentionFactor) {
    SubstepSurfaceEvolutionOutput output{};
    columnHydrosphere::HydrosphereErosionClimateContext erosionClimateContext{};
    auto status = advanceSubstepSurfaceEvolutionInto(columns, substepInterval, volcanicForcing, inputs, resultInOut,
                                                     output, erosionClimateContext, stepClimateCache,
                                                     quasiStaticBedrock, quasiStaticBedrockRetentionFactor);
    if (!status) {
        return std::unexpected(std::move(status.error()));
    }
    return output;
}

} // namespace derivean::simulation::planetEvolution::detail
