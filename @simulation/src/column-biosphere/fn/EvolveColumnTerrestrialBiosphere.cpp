// Cohesive terrestrial soil pedogenesis and flora biomass evolution pass (~286 lines): advances per-column Heimsath
// soil and equilibrium vegetation with cell-index-order-invariant proportional atmospheric CO2 conservation clamping.
#include "column-biosphere/fn/EvolveColumnTerrestrialBiosphere.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/fn/OxidizeOrBuryDestroyedVegetationCarbon.hpp"
#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-biosphere/fn/InternalTerrestrialBiosphereHelpers.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnBiosphere::detail {
namespace {

struct FloraTotalsChunk {
    double positiveGrowthCarbon = 0.0;
    double negativeDiebackCarbon = 0.0;
};

struct FinalTerrestrialChunk {
    double vegetationCarbon = 0.0;
    double landSolidAngle = 0.0;
    double weightedSoilThickness = 0.0;
    double weightedBiomassDensity = 0.0;
    double vegetatedLandSolidAngle = 0.0;
};

} // namespace

TerrestrialEvolutionOutput evolveColumnTerrestrialSoilAndFlora(
    planetColumns::PlanetColumns& columns, const columnHydrosphere::HydrosphereErosionClimateContext* climate,
    double durationYears, core::WorkQueue* workQueue) {
    TerrestrialEvolutionOutput output{};
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const auto& atmosphere = columns.atmosphere;
    const double carbonDioxidePascals = std::max(0.0, atmosphere.carbonDioxidePartialPressurePascals);
    const double ozoneDobsonUnits = std::max(0.0, atmosphere.ozoneColumnDobsonUnits);
    const double oxygenMoleFraction =
        atmosphere.surfacePressurePascals > 0.0
            ? std::clamp(atmosphere.oxygenPartialPressurePascals / atmosphere.surfacePressurePascals, 0.0, 1.0)
            : 0.0;
    const std::uint32_t localSubsteps = durationYears > 1'000.0 ? 4U : 1U;
    const double substepYears = durationYears / static_cast<double>(localSubsteps);
    const double submergedRetention =
        durationYears >= 1.0e5 ? 0.0 : std::exp(-std::min(durationYears * submergedSoilConversionRatePerYear, 80.0));

    std::vector<double> candidateVegetationMass(cellCount, 0.0);
    planetColumns::DeterministicChunkBuffer<FloraTotalsChunk> deltaBuffer(chunkCount);
    FloraTotalsChunk* deltaChunks = deltaBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum positiveSum{};
            world::CompensatedSum negativeSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const double temperatureKelvin = columns.surfaceTemperatureKelvin[index];
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    temperatureKelvin, columns.surfaceLiquidFraction[index], columns.lithosphereThicknessMeters[index]);
                const bool isSubmerged = columns.waterMassKilograms[index] > 0.0;
                const bool isHotOrMolten = temperatureKelvin > terrestrialSterilizationTemperatureKelvin ||
                                           surfaceAccessibleLiquidFraction > moltenCrustCutoffLiquidFraction;
                const double oldVegetationMass = std::max(0.0, columns.vegetationCarbonMassKilograms[index]);
                double soilThicknessMeters = std::max(0.0, columns.soilRegolithMassKilograms[index]) /
                                             (area * soilRegolithDensityKilogramsPerCubicMeter);
                double biomassDensity = oldVegetationMass / area;

                if (isHotOrMolten) {
                    columns.soilRegolithMassKilograms[index] = 0.0;
                    planetColumns::clampColumnSiliciclasticSubPartition(columns, index);
                    biomassDensity = 0.0;
                } else if (isSubmerged) {
                    const double currentSoil = std::max(0.0, columns.soilRegolithMassKilograms[index]);
                    const double remainingSoil = currentSoil * submergedRetention;
                    columns.soilRegolithMassKilograms[index] = remainingSoil;
                    columns.fineSiliciclasticMassKilograms[index] += std::max(0.0, currentSoil - remainingSoil);
                    planetColumns::clampColumnSiliciclasticSubPartition(columns, index);
                    biomassDensity *= std::exp(-std::min(durationYears / terrestrialDiebackTurnoverYears, 80.0));
                } else {
                    double grossPrecipitation = 0.0;
                    double cryosphereFraction = 0.0;
                    bool isSubBoiling = false;
                    const double aridity = readTerrestrialColumnClimate(climate, index, grossPrecipitation,
                                                                        cryosphereFraction, isSubBoiling);
                    const double weatheringFactor =
                        isSubBoiling ? evaluatePedogenicWeatheringFactor(temperatureKelvin, grossPrecipitation,
                                                                         carbonDioxidePascals, cryosphereFraction)
                                     : 0.0;
                    const double growthRelaxation =
                        1.0 - std::exp(-std::min(substepYears / terrestrialBiomassTurnoverYears, 80.0));
                    const double diebackRelaxation =
                        1.0 - std::exp(-std::min(substepYears / terrestrialDiebackTurnoverYears, 80.0));
                    for (std::uint32_t substep = 0U; substep < localSubsteps; ++substep) {
                        const double targetBiomass =
                            isSubBoiling ? evaluateEquilibriumTerrestrialBiomassDensityKilogramsPerSquareMeter(
                                               temperatureKelvin, surfaceAccessibleLiquidFraction, grossPrecipitation,
                                               aridity, carbonDioxidePascals, ozoneDobsonUnits, oxygenMoleFraction,
                                               soilThicknessMeters, cryosphereFraction, false)
                                         : 0.0;
                        const double relaxation =
                            targetBiomass >= biomassDensity ? growthRelaxation : diebackRelaxation;
                        biomassDensity = std::max(0.0, biomassDensity + (targetBiomass - biomassDensity) * relaxation);
                        soilThicknessMeters = advancePedogenicSoilThicknessMeters(soilThicknessMeters, biomassDensity,
                                                                                  weatheringFactor, substepYears);
                    }
                    applyColumnSoilMassChange(columns, index,
                                              soilThicknessMeters * area * soilRegolithDensityKilogramsPerCubicMeter);
                }

                const double candidateMass = biomassDensity > 1.0e-15 ? (biomassDensity * area) : 0.0;
                candidateVegetationMass[index] = candidateMass;
                const double deltaMass = candidateMass - oldVegetationMass;
                if (deltaMass > 0.0) {
                    world::accumulate(positiveSum, deltaMass);
                } else if (deltaMass < 0.0) {
                    world::accumulate(negativeSum, -deltaMass);
                }
            }
            deltaChunks[chunkIndex] = FloraTotalsChunk{
                .positiveGrowthCarbon = world::combined(positiveSum),
                .negativeDiebackCarbon = world::combined(negativeSum),
            };
        });

    world::CompensatedSum totalPositiveGrowth{};
    world::CompensatedSum totalNegativeDieback{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalPositiveGrowth, deltaChunks[chunkIndex].positiveGrowthCarbon);
        world::accumulate(totalNegativeDieback, deltaChunks[chunkIndex].negativeDiebackCarbon);
    }
    const double positiveGrowth = world::combined(totalPositiveGrowth);
    const double negativeDieback = world::combined(totalNegativeDieback);
    constexpr double carbonFraction = atmosphereState::carbonMassFractionOfCarbonDioxide;
    const double availableAtmosphericCarbonDioxide =
        std::max(0.0, columns.atmosphere.atmosphericCarbonDioxideMassKilograms);
    const double maximumCarbonFromAtmosphere = availableAtmosphericCarbonDioxide * carbonFraction;
    const double positiveScale =
        (positiveGrowth > 0.0 && (positiveGrowth - negativeDieback) > maximumCarbonFromAtmosphere)
            ? std::clamp(((maximumCarbonFromAtmosphere + negativeDieback) / positiveGrowth) * (1.0 - 1.0e-12), 0.0, 1.0)
            : 1.0;

    planetColumns::DeterministicChunkBuffer<FinalTerrestrialChunk> finalBuffer(chunkCount);
    FinalTerrestrialChunk* finalChunks = finalBuffer.data();
    planetColumns::DeterministicChunkBuffer<double> netCarbonBuffer(chunkCount, 0.0);
    double* netCarbonChunks = netCarbonBuffer.data();
    planetColumns::DeterministicChunkBuffer<double> appliedGrowthBuffer(chunkCount, 0.0);
    double* appliedGrowthChunks = appliedGrowthBuffer.data();

    const auto accumulateFinalSummaryForCell =
        [&](std::size_t index, double newMass, world::CompensatedSum& totalVegetationCarbonSum,
            world::CompensatedSum& landSolidAngleSum, world::CompensatedSum& weightedSoilSum,
            world::CompensatedSum& weightedBiomassSum, world::CompensatedSum& vegetatedLandSum) noexcept {
            world::accumulate(totalVegetationCarbonSum, newMass);
            if (!(columns.waterMassKilograms[index] > 0.0)) {
                const double solidAngle = grid.cellSolidAnglesSteradians[index];
                const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const double biomassDensity = newMass / area;
                world::accumulate(landSolidAngleSum, solidAngle);
                world::accumulate(weightedSoilSum, solidAngle * (columns.soilRegolithMassKilograms[index] /
                                                                 (area * soilRegolithDensityKilogramsPerCubicMeter)));
                world::accumulate(weightedBiomassSum, solidAngle * biomassDensity);
                if (biomassDensity >= 0.05) {
                    world::accumulate(vegetatedLandSum, solidAngle);
                }
            }
        };

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum netDeltaSum{}, appliedGrowthSum{}, totalVegetationCarbonSum{}, landSolidAngleSum{},
                weightedSoilSum{}, weightedBiomassSum{}, vegetatedLandSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double oldMass = columns.vegetationCarbonMassKilograms[index];
                const double candidate = candidateVegetationMass[index];
                const double newMass =
                    (candidate > oldMass) ? (oldMass + positiveScale * (candidate - oldMass)) : candidate;
                const double deltaMass = newMass - oldMass;
                const double appliedGrowth = deltaMass > 0.0 ? deltaMass : 0.0;
                candidateVegetationMass[index] = appliedGrowth;
                columns.vegetationCarbonMassKilograms[index] = newMass;
                world::accumulate(netDeltaSum, deltaMass);
                world::accumulate(appliedGrowthSum, appliedGrowth);
                accumulateFinalSummaryForCell(index, newMass, totalVegetationCarbonSum, landSolidAngleSum,
                                              weightedSoilSum, weightedBiomassSum, vegetatedLandSum);
            }
            netCarbonChunks[chunkIndex] = world::combined(netDeltaSum);
            appliedGrowthChunks[chunkIndex] = world::combined(appliedGrowthSum);
            finalChunks[chunkIndex] = FinalTerrestrialChunk{
                .vegetationCarbon = world::combined(totalVegetationCarbonSum),
                .landSolidAngle = world::combined(landSolidAngleSum),
                .weightedSoilThickness = world::combined(weightedSoilSum),
                .weightedBiomassDensity = world::combined(weightedBiomassSum),
                .vegetatedLandSolidAngle = world::combined(vegetatedLandSum),
            };
        });

    double committedNetCarbon =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(netCarbonChunks, chunkCount));
    if (committedNetCarbon > maximumCarbonFromAtmosphere) {
        // Deterministic proportional scaling across all demanding columns (independent of Voronoi cell index order)
        // whenever floating-point cancellation causes net carbon demand to exceed available atmospheric CO2.
        const double totalAppliedGrowth =
            planetColumns::sumDeterministicChunkTotals(std::span<const double>(appliedGrowthChunks, chunkCount));
        if (totalAppliedGrowth > 0.0) {
            const double excessCarbon = committedNetCarbon - maximumCarbonFromAtmosphere;
            const double trimFraction = std::clamp((excessCarbon / totalAppliedGrowth) * (1.0 + 1.0e-12), 0.0, 1.0);
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum trimmedSum{}, totalVegetationCarbonSum{}, landSolidAngleSum{},
                        weightedSoilSum{}, weightedBiomassSum{}, vegetatedLandSum{};
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        const double appliedGrowth = candidateVegetationMass[index];
                        if (appliedGrowth > 0.0) {
                            const double trim =
                                std::min(columns.vegetationCarbonMassKilograms[index], appliedGrowth * trimFraction);
                            columns.vegetationCarbonMassKilograms[index] -= trim;
                            world::accumulate(trimmedSum, trim);
                        }
                        accumulateFinalSummaryForCell(index, columns.vegetationCarbonMassKilograms[index],
                                                      totalVegetationCarbonSum, landSolidAngleSum, weightedSoilSum,
                                                      weightedBiomassSum, vegetatedLandSum);
                    }
                    netCarbonChunks[chunkIndex] = world::combined(trimmedSum);
                    finalChunks[chunkIndex] = FinalTerrestrialChunk{
                        .vegetationCarbon = world::combined(totalVegetationCarbonSum),
                        .landSolidAngle = world::combined(landSolidAngleSum),
                        .weightedSoilThickness = world::combined(weightedSoilSum),
                        .weightedBiomassDensity = world::combined(weightedBiomassSum),
                        .vegetatedLandSolidAngle = world::combined(vegetatedLandSum),
                    };
                });
            const double totalTrimmedCarbon =
                planetColumns::sumDeterministicChunkTotals(std::span<const double>(netCarbonChunks, chunkCount));
            committedNetCarbon -= totalTrimmedCarbon;
        }
    }

    if (committedNetCarbon > 0.0) {
        const double drawnCarbonDioxide = committedNetCarbon / carbonFraction;
        const double actualDrawnCarbonDioxide = std::min(drawnCarbonDioxide, availableAtmosphericCarbonDioxide);
        const double fundedCarbon = actualDrawnCarbonDioxide * carbonFraction;
        columns.atmosphere.atmosphericCarbonDioxideMassKilograms =
            std::max(0.0, availableAtmosphericCarbonDioxide - actualDrawnCarbonDioxide);
        columns.atmosphere.atmosphericOxygenMassKilograms += std::max(0.0, actualDrawnCarbonDioxide - fundedCarbon);
    } else if (committedNetCarbon < 0.0) {
        static_cast<void>(
            atmosphereState::oxidizeOrBuryDestroyedVegetationCarbon(columns.atmosphere, -committedNetCarbon));
    }

    world::CompensatedSum totalVegetationCarbon{}, totalLand{}, totalSoil{}, totalBiomass{}, totalVegetated{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalVegetationCarbon, finalChunks[chunkIndex].vegetationCarbon);
        world::accumulate(totalLand, finalChunks[chunkIndex].landSolidAngle);
        world::accumulate(totalSoil, finalChunks[chunkIndex].weightedSoilThickness);
        world::accumulate(totalBiomass, finalChunks[chunkIndex].weightedBiomassDensity);
        world::accumulate(totalVegetated, finalChunks[chunkIndex].vegetatedLandSolidAngle);
    }
    output.finalSpatialVegetationCarbonMassKilograms = std::max(0.0, world::combined(totalVegetationCarbon));
    const double landSolidAngle = world::combined(totalLand);
    if (landSolidAngle > 0.0) {
        output.meanLandSoilThicknessMeters = world::combined(totalSoil) / landSolidAngle;
        output.meanLandBiomassCarbonDensityKilogramsPerSquareMeter = world::combined(totalBiomass) / landSolidAngle;
        output.vegetatedLandFraction = std::clamp(world::combined(totalVegetated) / landSolidAngle, 0.0, 1.0);
    }
    return output;
}

} // namespace derivean::simulation::columnBiosphere::detail
