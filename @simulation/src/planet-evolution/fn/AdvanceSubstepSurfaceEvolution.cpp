#include "planet-evolution/fn/AdvanceSubstepSurfaceEvolution.hpp"

#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-biosphere/fn/EvolveColumnBiosphere.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include <utility>

namespace derivean::simulation::planetEvolution::detail {

std::expected<SubstepSurfaceEvolutionOutput, std::string> advanceSubstepSurfaceEvolution(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const columnAtmosphere::VolcanicAtmosphereForcing& volcanicForcing, const PlanetStepInputs& inputs,
    PlanetStepResult& resultInOut, columnClimate::StepClimateTransferCache* stepClimateCache,
    const QuasiStaticBedrockSnapshot* quasiStaticBedrock, double quasiStaticBedrockRetentionFactor) {
    SubstepSurfaceEvolutionOutput output{};
    const double halfSubstepSeaIceDurationSeconds = 0.5 * substepInterval.durationSeconds.toDouble();

    // Engine 4: Coupled volatile & atmosphere evolution refreshing surface pressure, density, albedo, and water.
    double substepWeatheredCarbonDioxideMassKilograms = 0.0;
    if (hasActiveAtmospherePath(columns)) {
        auto atmosphereStep = columnAtmosphere::evolveColumnAtmosphere(columns, substepInterval, volcanicForcing,
                                                                       inputs.cancellation, inputs.workQueue);
        if (!atmosphereStep) {
            return std::unexpected("Column atmosphere: " + atmosphereStep.error());
        }
        substepWeatheredCarbonDioxideMassKilograms = atmosphereStep->weatheredCarbonDioxideMassKilograms;
        accumulateAtmosphereSummary(resultInOut.atmosphere, *atmosphereStep);
        if (quasiStaticBedrock != nullptr) {
            refreshQuasiStaticBedrockElevation(columns, *quasiStaticBedrock, quasiStaticBedrockRetentionFactor,
                                               inputs.workQueue);
        } else {
            planetColumns::computeColumnIsostasy(columns, inputs.workQueue);
        }
    }

    // Engine 4b (Slice H1): Spatial hydrologic P-E weather cycle & Fill-Spill-Merge disconnected basins so condensed
    // oceans/lakes populate authoritative columns.waterMassKilograms BEFORE biosphere, surface erosion & aeolian.
    const bool needHydrosphereClimateContext =
        inputs.enableSurfaceErosion || (columns.parameters.enableBiosphere && columns.parameters.enableAtmosphere);
    columnHydrosphere::HydrosphereErosionClimateContext erosionClimateContext{};
    auto preAeolianHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
        columns, substepInterval, inputs.cancellation, inputs.workQueue, true,
        needHydrosphereClimateContext ? &erosionClimateContext : nullptr, &output.substepOceanBasalHeatFlux,
        stepClimateCache, halfSubstepSeaIceDurationSeconds);
    if (!preAeolianHydrosphere) {
        return std::unexpected("Column hydrosphere: " + preAeolianHydrosphere.error());
    }
    accumulateHydrosphereSummary(resultInOut.hydrosphere, *preAeolianHydrosphere);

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
                                                                 &output.erosionResurfacing);
        if (!erosion) {
            return std::unexpected("Column surface erosion: " + erosion.error());
        }
        accumulateErosionSummary(resultInOut.erosion, *erosion);
        substepErosionTransportedMassKilograms = erosion->transportedCrustMassKilograms;
    }

    // Engine 3b (Slice A2): Physical aeolian wind transport & eolian crater abrasion reading fresh post-atmosphere &
    // post-biosphere surface pressure, air density, albedo, ocean water state, and refreshed isostatic elevation.
    double substepAeolianTransportedMassKilograms = 0.0;
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        auto aeolian =
            columnAeolian::evolveColumnAeolian(columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!aeolian) {
            return std::unexpected("Column aeolian: " + aeolian.error());
        }
        accumulateAeolianSummary(resultInOut.aeolian, *aeolian);
        output.aeolianCraterDiffusivitySquareMetersPerSecond = aeolian->craterAbrasionDiffusivitySquareMetersPerSecond;
        substepAeolianTransportedMassKilograms = aeolian->transportedCrustMassKilograms;
    } else {
        accumulateAeolianSummary(resultInOut.aeolian, columnAeolian::ColumnAeolianStepSummary{});
    }

    output.surfaceTransportedCrustMassKilograms =
        substepAeolianTransportedMassKilograms + substepErosionTransportedMassKilograms;
    if (quasiStaticBedrock != nullptr && output.surfaceTransportedCrustMassKilograms > 0.0) {
        refreshQuasiStaticBedrockElevation(columns, *quasiStaticBedrock, quasiStaticBedrockRetentionFactor,
                                           inputs.workQueue);
    }
    return output;
}

} // namespace derivean::simulation::planetEvolution::detail
