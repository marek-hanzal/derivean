#include "column-erosion/fn/PrepareFluvialDrainageAndErodibility.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/BuildFluvialSpillRoutingGraph.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

bool prepareFluvialDrainageAndErodibility(const planetColumns::PlanetColumns& columns,
                                          const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                          const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
                                          std::size_t cellChunkSize, ColumnErosionWorkspace& workspace,
                                          core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;
    const double gravityScale = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) /
                                referenceSurfaceGravityMetersPerSecondSquared;
    const double carbonDioxidePartialPressure =
        columns.parameters.enableAtmosphere ? columns.atmosphere.carbonDioxidePartialPressurePascals : 0.0;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

    // 1. Evaluate unloaded bedrock elevation, effective hydraulic surface, Budyko net runoff surplus, and erodibility.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasRunoff = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double waterMass = columns.waterMassKilograms[cellIndex];
                const bool isSubmerged = waterMass > 0.0;
                const double waterDepth = isSubmerged ? (waterMass / (cellArea * waterDensity)) : 0.0;
                workspace.unloadedBedrockElevationMeters[cellIndex] =
                    columns.elevationMeters[cellIndex] + waterLoadFactor * waterDepth;
                workspace.effectiveSurfaceElevationMeters[cellIndex] = columns.elevationMeters[cellIndex] + waterDepth;
                resetColumnErosionTransferCell(workspace, cellIndex);

                double netRunoff = 0.0;
                double effectiveErodibility = 0.0;
                double criticalStreamPowerThreshold = fluvialCriticalStreamPowerThreshold;
                double surfaceLithologyMultiplier = 0.0;
                if (!isSubmerged && climateContext.subBoilingMask[cellIndex] != 0U) {
                    const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex);
                    const double unfrozenFactor = math::evaluateSmoothStep(fluvialFrozenRunoffLowerTemperatureKelvin,
                                                                           fluvialFrozenRunoffUpperTemperatureKelvin,
                                                                           columns.surfaceTemperatureKelvin[cellIndex]);
                    if (competence > 0.0 && unfrozenFactor > 0.0) {
                        const double vegetationBiomassDensity =
                            columns.parameters.enableBiosphere
                                ? columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(
                                      columns, cellIndex)
                                : 0.0;
                        const columnBiosphere::ColumnVegetationTraits vegetationTraits =
                            vegetationBiomassDensity > 0.0
                                ? columnBiosphere::evaluateColumnVegetationTraits(vegetationBiomassDensity)
                                : columnBiosphere::ColumnVegetationTraits{};
                        const double grossPrecipitation =
                            std::max(0.0, climateContext.grossPrecipitationMetersPerSecond[cellIndex]);
                        const double potentialEvaporation =
                            std::max(0.0, climateContext.potentialEvaporationMetersPerSecond[cellIndex]);
                        if (grossPrecipitation > 0.0) {
                            const double aridityIndex = std::clamp(
                                potentialEvaporation /
                                    std::max(grossPrecipitation,
                                             columnHydrosphere::budykoAridityDenominatorFloorMetersPerSecond),
                                0.0, columnHydrosphere::maximumBudykoAridityIndex);
                            const double evaporativeIndex = columnHydrosphere::evaluateBudykoEvaporativeIndex(
                                aridityIndex, vegetationTraits.canopyCoverFraction);
                            netRunoff = grossPrecipitation * (1.0 - evaporativeIndex) * unfrozenFactor;
                        }
                        const auto geometry = evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
                        if (geometry.erodibleSilicateMassKilograms > 0.0 && geometry.silicateExposureFraction > 0.0) {
                            const double damage = std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0);
                            const double regolith = hasImpactFluence
                                                        ? crustalImpacts::computeVertexGardenedRegolithStrength(
                                                              columns.impactCraters, cellIndex)
                                                        : 0.0;
                            const double lithologyFactor = evaluateColumnLithologyErodibilityMultiplier(
                                columns, cellIndex, cellArea, netRunoff, carbonDioxidePartialPressure);
                            surfaceLithologyMultiplier = lithologyFactor;
                            const double structuralFactor = 1.0 + fluvialBrittleDamageErodibilityGain * damage +
                                                            fluvialRegolithErodibilityGain * regolith;
                            const double effectiveKeelMeters =
                                planetColumns::computeColumnLithosphereGeometry(columns, cellIndex)
                                    .effectiveSubMohoKeelThicknessMeters;
                            const double keelRatio =
                                std::clamp(effectiveKeelMeters / fluvialCratonicKeelResistanceScaleMeters, 0.0, 1.0);
                            const double keelResistanceDenominator =
                                1.0 + fluvialCratonicKeelResistanceGain * keelRatio;
                            effectiveErodibility = (fluvialReferenceErodibilityMetersPerSecond * gravityScale *
                                                    competence * unfrozenFactor * geometry.silicateExposureFraction *
                                                    structuralFactor * lithologyFactor) /
                                                   keelResistanceDenominator;
                            if (vegetationBiomassDensity > 0.0) {
                                effectiveErodibility *= evaluateFluvialVegetationErodibilityAttenuation(
                                    vegetationTraits.canopyCoverFraction, vegetationTraits.rootCohesionFraction);
                                criticalStreamPowerThreshold *= evaluateFluvialRootCohesionThresholdMultiplier(
                                    vegetationTraits.rootCohesionFraction);
                            }
                        }
                    }
                }
                workspace.runoffDischargeCubicMetersPerSecond[cellIndex] = cellArea * netRunoff;
                workspace.fluvialEffectiveErodibilityMetersPerSecond[cellIndex] = effectiveErodibility;
                workspace.fluvialCriticalStreamPowerThresholds[cellIndex] = criticalStreamPowerThreshold;
                workspace.fluvialSurfaceLithologyMultiplier[cellIndex] = surfaceLithologyMultiplier;
                if (netRunoff > 0.0) {
                    localHasRunoff = 1U;
                }
            }
            workspace.chunkActiveFlags[chunkIndex] = localHasRunoff;
        });

    bool anyActiveRunoff = false;
    for (const std::uint8_t flag : workspace.chunkActiveFlags) {
        if (flag != 0U) {
            anyActiveRunoff = true;
            break;
        }
    }
    if (!anyActiveRunoff) {
        return false;
    }

    buildFluvialSpillRoutingGraph(columns, compactGeometry, workspace.effectiveSurfaceElevationMeters, cellChunkSize,
                                  workspace, workQueue);
    return true;
}

} // namespace derivean::simulation::columnErosion::detail
