// Cohesive grounded continental ice sheet solver (468 lines): Vialov (1958) / Cuffey & Paterson (2010) bed-slope
// plastic and Arrhenius Glen n = 3 Shallow Ice Approximation equilibrium thickness, Bassis & Walker (2012)
// marine-margin calving boundary, Hock (2003) degree-day melt, exact eustatic ocean withdrawal/return, and local
// Feistel & Wagner (2006) fusion latent-heat exchange.
#include "column-hydrosphere/fn/EvaluateColumnContinentalIce.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

struct ContinentalIceScanTotals {
    double desiredGrowthMass = 0.0;
    double desiredMeltMass = 0.0;
    double availableOceanLiquidMass = 0.0;
};

struct ContinentalIceWorkspace {
    std::vector<double> desiredDeltaIceMass;
    std::vector<double> localFusionEnergyJoules;
};

[[nodiscard]] double computeContinentalIceEquilibriumThicknessMeters(
    double snowfallMassBalanceMetersPerSecond, double glacierFraction, double surfaceTemperatureKelvin,
    double gravityMetersPerSecondSquared, double planetRadiusMeters, double localDownhillBedSlope,
    double interiorHalfWidthScale, double marineCalvingRetentionFraction) noexcept {
    if (!(snowfallMassBalanceMetersPerSecond > 0.0) || !(glacierFraction > 0.0) ||
        !(marineCalvingRetentionFraction > 0.0) || surfaceTemperatureKelvin >= seaIceFreezingOnsetTemperatureKelvin) {
        return 0.0;
    }
    // Exact Vialov (1958) / Cuffey & Paterson (2010, Table 3.4 Eq. 3.35 & Ch. 8 Eq. 8.3, 8.35) bed-slope-coupled
    // plastic yield ceiling with Arrhenius temperature-dependent Glen n = 3 creep parameter A(T) and temperate-vs-cold
    // basal shear yield stress tau_y(T):
    //   rho_i * g * H * (S + H / (2 * L)) = tau_y(T)
    //   -> H_plastic = sqrt((L * S)^2 + 2 * tau_y(T) * L / (rho_i * g)) - L * S,
    // reducing identically to Vialov sqrt(2 * tau_y * L / (rho_i * g)) on flat cold polar cratons (S = 0, T <= 253 K)
    // and to alpine tau_y / (rho_i * g * S) on steep warm mountain slopes, bounded by Glen n = 3 SIA dome height.
    const double baseHalfWidthMeters =
        std::clamp(continentalIceHalfWidthPlanetRadiusFraction * std::max(planetRadiusMeters, 1.0),
                   continentalIceMinimumHalfWidthMeters, continentalIceMaximumHalfWidthMeters);
    const double halfWidthMeters = baseHalfWidthMeters * std::clamp(interiorHalfWidthScale, 0.05, 1.0);
    const double clampedIceTemperatureKelvin = std::clamp(surfaceTemperatureKelvin, 180.0, 273.15);
    constexpr double universalGasConstantJoulesPerMoleKelvin = 8.314462618;
    const double activationEnergyJoulesPerMole =
        clampedIceTemperatureKelvin > continentalIceGlenReferenceTemperatureKelvin
            ? continentalIceGlenWarmActivationEnergyJoulesPerMole
            : continentalIceGlenColdActivationEnergyJoulesPerMole;
    const double glenFlowRatePerPascalCubedSecond =
        continentalIceGlenReferenceFlowRatePerPascalCubedSecond *
        std::exp(-(activationEnergyJoulesPerMole / universalGasConstantJoulesPerMoleKelvin) *
                 ((1.0 / clampedIceTemperatureKelvin) - (1.0 / continentalIceGlenReferenceTemperatureKelvin)));
    const double temperateSlidingFraction = math::evaluateSmoothStep(253.15, 268.15, clampedIceTemperatureKelvin);
    const double effectiveBasalYieldStressPascals =
        continentalIceBasalYieldShearStressPascals * (1.0 - 0.65 * temperateSlidingFraction);
    const double iceSpecificWeightNewtonsPerCubicMeter =
        seaIceDensityKilogramsPerCubicMeter * std::max(gravityMetersPerSecondSquared, 0.1);
    const double flatVialovHeightSquared =
        (2.0 * effectiveBasalYieldStressPascals * halfWidthMeters) / iceSpecificWeightNewtonsPerCubicMeter;
    const double slopeScaleHeightMeters = halfWidthMeters * std::max(0.0, localDownhillBedSlope);
    const double plasticHeightMeters =
        std::sqrt(slopeScaleHeightMeters * slopeScaleHeightMeters + flatVialovHeightSquared) - slopeScaleHeightMeters;
    const double halfWidthFourth = halfWidthMeters * halfWidthMeters * halfWidthMeters * halfWidthMeters;
    const double specificWeightCubed = iceSpecificWeightNewtonsPerCubicMeter * iceSpecificWeightNewtonsPerCubicMeter *
                                       iceSpecificWeightNewtonsPerCubicMeter;
    const double shallowIceApproximationHeightEighthPower =
        (5.0 * snowfallMassBalanceMetersPerSecond * halfWidthFourth) /
        (glenFlowRatePerPascalCubedSecond * specificWeightCubed);
    const double shallowIceApproximationHeightMeters =
        shallowIceApproximationHeightEighthPower > 0.0
            ? std::sqrt(std::sqrt(std::sqrt(shallowIceApproximationHeightEighthPower)))
            : 0.0;
    return std::clamp(glacierFraction, 0.0, 1.0) * std::clamp(marineCalvingRetentionFraction, 0.0, 1.0) *
           std::min(plasticHeightMeters, shallowIceApproximationHeightMeters);
}

[[nodiscard]] double computeLocalMaximumDownhillBedSlope(const planetColumns::PlanetColumns& columns,
                                                         std::size_t columnIndex) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    const double selfElevation = columns.elevationMeters[columnIndex];
    const bool hasIncidentEdges = grid.cellIncidentEdgeIndices.size() == cellCount && !grid.edges.empty();
    const double fallbackCellSpacingMeters = std::sqrt(std::max(grid.cellAreasSquareMeters[columnIndex], 1.0));
    double maximumSlope = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        double spacingMeters = fallbackCellSpacingMeters;
        if (hasIncidentEdges) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
            if (edgeIndex < grid.edges.size()) {
                const auto& edge = grid.edges[edgeIndex];
                neighborIndex = (edge.firstCellIndex == columnIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                if (edge.centerDistanceMeters > 0.0) {
                    spacingMeters = edge.centerDistanceMeters;
                }
            }
        }
        if (neighborIndex < cellCount) {
            const double dropMeters = selfElevation - columns.elevationMeters[neighborIndex];
            if (dropMeters > 0.0) {
                maximumSlope = std::max(maximumSlope, dropMeters / spacingMeters);
            }
        }
    }
    return maximumSlope;
}

// Evaluates both unbuttressed marine-margin calving retention (Vialov 1958 H(L)=0; Cuffey & Paterson 2010 Ch. 10;
// Bassis & Walker 2012) and contiguous glaciated ice-sheet interior scale fraction (distance to nearest warm land
// ablation or open-ocean calving margin; Vialov 1958 / Cuffey & Paterson 2010 Ch. 8):
// - Deep interior cold ice-sheet columns surrounded by cold glaciated neighbors or sea-ice-buttressed polar ocean
//   retain full continental dome half-width L_max (~510 km -> ~3 km Antarctic/Greenland domes).
// - Marginal columns bordering warm snow-free ablation land have reduced effective half-width to the ablation margin,
//   and unbuttressed shorelines facing open liquid ocean calve smoothly to 0.0.
struct ContinentalIceMarginFactors {
    double marineCalvingRetention = 1.0;
    double interiorHalfWidthScale = 1.0;
};

[[nodiscard]] ContinentalIceMarginFactors computeContinentalIceMarginFactors(
    const planetColumns::PlanetColumns& columns, const HydrosphereErosionClimateContext& climateContext,
    std::size_t columnIndex) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    if (neighborCount == 0U) {
        return {};
    }
    double marineNeighborCount = 0.0;
    double coldGlaciatedNeighborWeightSum = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= cellCount) {
            continue;
        }
        if (columns.waterMassKilograms[neighborIndex] > 0.0) {
            // Thin (~1-5 m) floating sea ice cannot structurally buttress a multi-hundred-meter grounded marine ice
            // cliff (Bassis & Walker 2012; Vialov 1958 margin boundary H(L) = 0), so any ocean-bordering shoreline
            // column calves cleanly at the marine margin while interior land columns build full 2-3.5 km ice domes.
            marineNeighborCount += 1.0;
        } else if (climateContext.subBoilingMask[neighborIndex] != 0U) {
            const double neighborGlacier =
                std::clamp(static_cast<double>(climateContext.equilibriumGlacierFraction[neighborIndex]), 0.0, 1.0);
            coldGlaciatedNeighborWeightSum += neighborGlacier;
        }
    }
    const double inverseNeighborCount = 1.0 / static_cast<double>(neighborCount);
    const double marineShorelineShare = marineNeighborCount * inverseNeighborCount;
    // Vialov (1958) cell-averaged parabolic marine margin retention modulated smoothly over [0.0, 0.67] shoreline
    // exposure so resolution refinement preserves coastal ice shelves/peninsulas without collapsing 100% of coastal
    // cells to zero (previously smoothstep(0, 0.15, >= 1/6) == 1.0 unconditionally).
    const double marineCalvingRetention =
        marineNeighborCount > 0.0
            ? std::clamp(1.0 - math::evaluateSmoothStep(0.0, 0.67, marineShorelineShare), 0.0, 1.0)
            : 1.0;
    const double coldNeighborShare = std::clamp(coldGlaciatedNeighborWeightSum * inverseNeighborCount, 0.0, 1.0);
    // Isolated single alpine peak (coldNeighborShare == 0) gets narrow mountain-glacier scale (0.05 * L_max ~ 25 km);
    // contiguous interior polar ice sheets (coldNeighborShare -> 1) reach full L_max (~510 km).
    const double interiorHalfWidthScale = 0.05 + 0.95 * coldNeighborShare * coldNeighborShare;
    return {.marineCalvingRetention = marineCalvingRetention, .interiorHalfWidthScale = interiorHalfWidthScale};
}

[[nodiscard]] double computeContinentalIceAblationRateMetersPerSecond(
    double surfaceTemperatureKelvin, double grossPrecipitationMetersPerSecond,
    double potentialEvaporationMetersPerSecond) noexcept {
    const double snowfallFraction =
        1.0 - math::evaluateSmoothStep(cryosphereSnowfallTransitionLowerKelvin, cryosphereSnowfallTransitionUpperKelvin,
                                       surfaceTemperatureKelvin);
    const double snowfallRate = std::max(0.0, grossPrecipitationMetersPerSecond) * snowfallFraction;
    const double meltExcessKelvin = std::max(0.0, surfaceTemperatureKelvin - cryosphereAnnualMeltOnsetKelvin);
    const double meltRate = cryosphereDegreeDayMeltRateMetersPerSecondKelvin * meltExcessKelvin *
                            math::evaluateSmoothStep(cryosphereAnnualMeltRampLowerKelvin,
                                                     cryosphereAnnualMeltRampUpperKelvin, surfaceTemperatureKelvin);
    const double totalAblationRate = std::max(0.0, potentialEvaporationMetersPerSecond) + meltRate +
                                     cryosphereMechanicalAblationFloorMetersPerSecond;
    return std::max(totalAblationRate - snowfallRate, continentalIceMinimumCreepRetreatRateMetersPerSecond);
}

[[nodiscard]] double computeContinentalIceCoverFraction(double iceThicknessMeters) noexcept {
    if (!(iceThicknessMeters > 0.0)) {
        return 0.0;
    }
    return std::clamp(iceThicknessMeters / (iceThicknessMeters + continentalIceCoverScaleThicknessMeters), 1.0e-12,
                      1.0);
}

} // namespace

ContinentalIceStepResult evaluateColumnContinentalIceSheets(planetColumns::PlanetColumns& columns,
                                                            const HydrosphereErosionClimateContext& climateContext,
                                                            double durationSeconds, core::WorkQueue* workQueue,
                                                            std::vector<double>* returnedMeltwaterPerColumnOut) {
    ContinentalIceStepResult result{};
    const std::uint32_t cellCount = columns.columnCount();
    if (returnedMeltwaterPerColumnOut != nullptr) {
        returnedMeltwaterPerColumnOut->assign(cellCount, 0.0);
    }
    if (!columns.grid || cellCount == 0U || !climateContext.valid || !(durationSeconds > 0.0) ||
        !std::isfinite(durationSeconds) || climateContext.subBoilingMask.size() != cellCount ||
        climateContext.grossPrecipitationMetersPerSecond.size() != cellCount ||
        climateContext.potentialEvaporationMetersPerSecond.size() != cellCount ||
        climateContext.equilibriumGlacierFraction.size() != cellCount ||
        climateContext.snowfallMassBalanceMetersPerSecond.size() != cellCount) {
        return result;
    }

    const auto& grid = *columns.grid;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double planetRadius = std::max(grid.planetRadiusMeters, 1.0);
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double iceToWaterDensityRatio = seaIceDensityKilogramsPerCubicMeter / waterDensity;
    constexpr double waterToIceDensityRatio = waterDensity / seaIceDensityKilogramsPerCubicMeter;

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    thread_local ContinentalIceWorkspace threadLocalWorkspace{};
    ContinentalIceWorkspace* const workspacePointer = &threadLocalWorkspace;
    workspacePointer->desiredDeltaIceMass.assign(cellCount, 0.0);
    double* const desiredDeltaIceMass = workspacePointer->desiredDeltaIceMass.data();
    planetColumns::DeterministicChunkBuffer<ContinentalIceScanTotals> chunkScanBuffer(chunkCount);
    ContinentalIceScanTotals* chunkScans = chunkScanBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum growthSum{};
            world::CompensatedSum meltSum{};
            world::CompensatedSum availableLiquidSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double waterMass = columns.waterMassKilograms[columnIndex];
                if (waterMass > 0.0) {
                    const double seaIceMass = std::clamp(columns.surfaceIceMassKilograms[columnIndex], 0.0, waterMass);
                    const double liquidMass = std::max(0.0, waterMass - seaIceMass);
                    world::accumulate(availableLiquidSum, liquidMass);
                    continue;
                }
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 0.0);
                if (!(area > 0.0)) {
                    continue;
                }
                const double priorIceMass = std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const bool moltenOrBoiling =
                    climateContext.subBoilingMask[columnIndex] == 0U ||
                    planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[columnIndex],
                                                                       columns.surfaceLiquidFraction[columnIndex],
                                                                       columns.lithosphereThicknessMeters[columnIndex]);
                const double currentThickness = priorIceMass / (area * seaIceDensityKilogramsPerCubicMeter);
                double equilibriumThickness = 0.0;
                if (!moltenOrBoiling) {
                    const double localDownhillBedSlope = computeLocalMaximumDownhillBedSlope(columns, columnIndex);
                    const ContinentalIceMarginFactors marginFactors =
                        computeContinentalIceMarginFactors(columns, climateContext, columnIndex);
                    equilibriumThickness = computeContinentalIceEquilibriumThicknessMeters(
                        climateContext.snowfallMassBalanceMetersPerSecond[columnIndex],
                        static_cast<double>(climateContext.equilibriumGlacierFraction[columnIndex]),
                        columns.surfaceTemperatureKelvin[columnIndex], gravity, planetRadius, localDownhillBedSlope,
                        marginFactors.interiorHalfWidthScale, marginFactors.marineCalvingRetention);
                }

                double deltaMass = 0.0;
                if (equilibriumThickness > currentThickness && !moltenOrBoiling) {
                    const double accumulationRate = climateContext.snowfallMassBalanceMetersPerSecond[columnIndex];
                    const double characteristicWaterEquivalent =
                        std::max(equilibriumThickness * iceToWaterDensityRatio, 1.0);
                    const double relaxationFraction =
                        -std::expm1(-(accumulationRate * durationSeconds) / characteristicWaterEquivalent);
                    const double growthThickness = (equilibriumThickness - currentThickness) * relaxationFraction;
                    deltaMass = std::max(0.0, growthThickness * area * seaIceDensityKilogramsPerCubicMeter);
                    if (deltaMass > 0.0) {
                        world::accumulate(growthSum, deltaMass);
                    }
                } else if (currentThickness > equilibriumThickness && priorIceMass > 0.0) {
                    const double ablationRate =
                        moltenOrBoiling ? (currentThickness * iceToWaterDensityRatio / durationSeconds)
                                        : computeContinentalIceAblationRateMetersPerSecond(
                                              columns.surfaceTemperatureKelvin[columnIndex],
                                              climateContext.grossPrecipitationMetersPerSecond[columnIndex],
                                              climateContext.potentialEvaporationMetersPerSecond[columnIndex]);
                    const double meltThickness = std::min(currentThickness - equilibriumThickness,
                                                          ablationRate * durationSeconds * waterToIceDensityRatio);
                    double meltMass = std::min(
                        priorIceMass, std::max(0.0, meltThickness * area * seaIceDensityKilogramsPerCubicMeter));
                    if (columns.parameters.enableAtmosphere && meltMass > 0.0) {
                        const auto capacity = columnAtmosphere::computeColumnCrustThermalCapacity(columns, columnIndex);
                        const double availableWithdrawal =
                            columnAtmosphere::computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex,
                                                                                          capacity);
                        meltMass = std::min(meltMass, availableWithdrawal / waterLatentHeatOfFusionJoulesPerKilogram);
                    }
                    deltaMass = -meltMass;
                    if (meltMass > 0.0) {
                        world::accumulate(meltSum, meltMass);
                    }
                }
                desiredDeltaIceMass[columnIndex] = deltaMass;
            }
            chunkScans[chunkIndex] = ContinentalIceScanTotals{
                .desiredGrowthMass = world::combined(growthSum),
                .desiredMeltMass = world::combined(meltSum),
                .availableOceanLiquidMass = world::combined(availableLiquidSum),
            };
        });

    world::CompensatedSum totalGrowthSum{};
    world::CompensatedSum totalMeltSum{};
    world::CompensatedSum totalAvailableLiquidSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalGrowthSum, chunkScans[chunkIndex].desiredGrowthMass);
        world::accumulate(totalMeltSum, chunkScans[chunkIndex].desiredMeltMass);
        world::accumulate(totalAvailableLiquidSum, chunkScans[chunkIndex].availableOceanLiquidMass);
    }
    const double rawGrowthMass = world::combined(totalGrowthSum);
    const double rawMeltMass = world::combined(totalMeltSum);
    const double availableOceanLiquid = world::combined(totalAvailableLiquidSum);

    // Enforce global H2O and volatile-energy caps before committing continental ice growth.
    double growthScale = 1.0;
    if (rawGrowthMass > 0.0) {
        const double maximumOceanSupply = 0.90 * availableOceanLiquid;
        const double maximumWaterAllowedGrowth = rawMeltMass + maximumOceanSupply;
        if (rawGrowthMass > maximumWaterAllowedGrowth) {
            growthScale = std::min(growthScale, std::clamp(maximumWaterAllowedGrowth / rawGrowthMass, 0.0, 1.0));
        }
        if (columns.parameters.enableAtmosphere) {
            const double availableVolatileEnergy =
                std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
            const double maximumEnergyAllowedGrowth =
                rawMeltMass + (availableVolatileEnergy / waterLatentHeatOfFusionJoulesPerKilogram);
            if (rawGrowthMass > maximumEnergyAllowedGrowth) {
                growthScale = std::min(growthScale, std::clamp(maximumEnergyAllowedGrowth / rawGrowthMass, 0.0, 1.0));
            }
        }
    }

    workspacePointer->localFusionEnergyJoules.assign(cellCount, 0.0);
    double* const localFusionEnergyJoules = workspacePointer->localFusionEnergyJoules.data();
    planetColumns::DeterministicChunkBuffer<double> chunkAccumulatedBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkMeltedBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkTotalIceBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumThicknessBuffer(chunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum accumulatedSum{};
            world::CompensatedSum meltedSum{};
            world::CompensatedSum totalIceSum{};
            double localMaximumThickness = 0.0;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (columns.waterMassKilograms[columnIndex] > 0.0) {
                    continue;
                }
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                double deltaMass = desiredDeltaIceMass[columnIndex];
                if (deltaMass > 0.0) {
                    deltaMass *= growthScale;
                }
                const double priorIce = std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const double nextIce = std::max(0.0, priorIce + deltaMass);
                const double actualDelta = nextIce - priorIce;
                if (std::abs(actualDelta) > 0.0) {
                    columns.surfaceIceMassKilograms[columnIndex] = nextIce;
                    const double nextThickness = nextIce / (area * seaIceDensityKilogramsPerCubicMeter);
                    columns.surfaceIceFraction[columnIndex] =
                        nextIce > 0.0 ? std::max(1.0e-12, computeContinentalIceCoverFraction(nextThickness)) : 0.0;
                    localFusionEnergyJoules[columnIndex] = actualDelta * waterLatentHeatOfFusionJoulesPerKilogram;
                    if (actualDelta > 0.0) {
                        world::accumulate(accumulatedSum, actualDelta);
                    } else {
                        const double meltedAmount = -actualDelta;
                        world::accumulate(meltedSum, meltedAmount);
                        if (returnedMeltwaterPerColumnOut != nullptr) {
                            (*returnedMeltwaterPerColumnOut)[columnIndex] = meltedAmount;
                        }
                    }
                }
                if (nextIce > 0.0) {
                    world::accumulate(totalIceSum, nextIce);
                    localMaximumThickness =
                        std::max(localMaximumThickness, nextIce / (area * seaIceDensityKilogramsPerCubicMeter));
                }
            }
            chunkAccumulatedBuffer[chunkIndex] = world::combined(accumulatedSum);
            chunkMeltedBuffer[chunkIndex] = world::combined(meltedSum);
            chunkTotalIceBuffer[chunkIndex] = world::combined(totalIceSum);
            chunkMaximumThicknessBuffer[chunkIndex] = localMaximumThickness;
        });

    result.accumulatedIceMassKilograms = planetColumns::sumDeterministicChunkTotals(chunkAccumulatedBuffer.span());
    result.meltedIceMassKilograms = planetColumns::sumDeterministicChunkTotals(chunkMeltedBuffer.span());
    result.totalContinentalIceMassKilograms = planetColumns::sumDeterministicChunkTotals(chunkTotalIceBuffer.span());
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        result.maximumContinentalIceThicknessMeters =
            std::max(result.maximumContinentalIceThicknessMeters, chunkMaximumThicknessBuffer[chunkIndex]);
    }
    result.anyIceMassChanged = (result.accumulatedIceMassKilograms > 0.0) || (result.meltedIceMassKilograms > 0.0);
    if (!result.anyIceMassChanged) {
        return result;
    }

    // Apply exact local fusion latent heat strictly inside growing/melting continental columns.
    if (columns.parameters.enableAtmosphere) {
        const double appliedEnergy = columnAtmosphere::transferLocalColumnCrustThermalEnergy(
            columns, workspacePointer->localFusionEnergyJoules, workQueue);
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        result.fusionLatentEnergyIntoCrustJoules = appliedEnergy;
    }

    // Close exact planetary H2O conservation between oceans and continental ice sheets:
    // - If net ice grew (accumulated > melted), withdraw exact net difference from liquid oceans and consume all
    //   concurrent meltwater internally (zero double-return).
    // - If net ice shrank (melted > accumulated), withdraw 0 from oceans and scale returned meltwater per column so
    //   its sum equals the exact net meltwater release.
    const double netOceanWithdrawal = result.accumulatedIceMassKilograms - result.meltedIceMassKilograms;
    if (netOceanWithdrawal > 0.0 && availableOceanLiquid > 0.0) {
        if (returnedMeltwaterPerColumnOut != nullptr) {
            std::fill(returnedMeltwaterPerColumnOut->begin(), returnedMeltwaterPerColumnOut->end(), 0.0);
        }
        const double withdrawFraction = std::clamp(netOceanWithdrawal / availableOceanLiquid, 0.0, 1.0);
        planetColumns::DeterministicChunkBuffer<double> chunkWithdrawnBuffer(chunkCount, 0.0);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum withdrawnSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double waterMass = columns.waterMassKilograms[columnIndex];
                    if (!(waterMass > 0.0)) {
                        continue;
                    }
                    const double seaIceMass = std::clamp(columns.surfaceIceMassKilograms[columnIndex], 0.0, waterMass);
                    const double liquidMass = std::max(0.0, waterMass - seaIceMass);
                    if (!(liquidMass > 0.0)) {
                        continue;
                    }
                    const double removed = std::min(liquidMass, liquidMass * withdrawFraction);
                    columns.waterMassKilograms[columnIndex] = std::max(seaIceMass, waterMass - removed);
                    world::accumulate(withdrawnSum, waterMass - columns.waterMassKilograms[columnIndex]);
                }
                chunkWithdrawnBuffer[chunkIndex] = world::combined(withdrawnSum);
            });
        result.netWaterWithdrawnFromOceanKilograms =
            planetColumns::sumDeterministicChunkTotals(chunkWithdrawnBuffer.span());
    } else if (netOceanWithdrawal < 0.0) {
        result.netWaterWithdrawnFromOceanKilograms = netOceanWithdrawal;
        if (returnedMeltwaterPerColumnOut != nullptr && result.meltedIceMassKilograms > 0.0) {
            const double returnScale = std::clamp((-netOceanWithdrawal) / result.meltedIceMassKilograms, 0.0, 1.0);
            for (double& returnedMass : *returnedMeltwaterPerColumnOut) {
                returnedMass *= returnScale;
            }
        }
    } else if (returnedMeltwaterPerColumnOut != nullptr) {
        std::fill(returnedMeltwaterPerColumnOut->begin(), returnedMeltwaterPerColumnOut->end(), 0.0);
    }
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
