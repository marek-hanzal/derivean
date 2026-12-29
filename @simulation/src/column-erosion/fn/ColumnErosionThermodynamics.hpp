#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DepositSurficialStratigraphy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

struct ColumnSilicateErosionGeometry {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double silicateMassKilograms = 0.0;
    double totalCrustMassKilograms = 0.0;
    double silicateVolumeCubicMeters = 0.0;
    double silicateDensityKilogramsPerCubicMeter = 0.0;
    double felsicSilicateFraction = 0.0;
    double silicateExposureFraction = 0.0;
    double airyBuoyancyFactor = 0.0;
    double erodibleSilicateMassKilograms = 0.0;
};

[[nodiscard]] inline ColumnSilicateErosionGeometry evaluateColumnSilicateErosionGeometry(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double cellAreaSquareMeters) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity;
    constexpr double felsicBuoyancy =
        (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity;

    ColumnSilicateErosionGeometry geometry{};
    geometry.basaltMassKilograms = columns.basaltMassKilograms[cellIndex];
    geometry.felsicMassKilograms = columns.felsicMassKilograms[cellIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    geometry.silicateMassKilograms = geometry.basaltMassKilograms + geometry.felsicMassKilograms;
    geometry.totalCrustMassKilograms = geometry.silicateMassKilograms + surfaceIronMass;
    if (!(geometry.silicateMassKilograms > 0.0)) {
        return geometry;
    }

    const double basaltVolume = geometry.basaltMassKilograms * inverseBasaltDensity;
    const double felsicVolume = geometry.felsicMassKilograms * inverseFelsicDensity;
    geometry.silicateVolumeCubicMeters = basaltVolume + felsicVolume;
    if (!(geometry.silicateVolumeCubicMeters > 0.0)) {
        return geometry;
    }

    geometry.silicateDensityKilogramsPerCubicMeter =
        geometry.silicateMassKilograms / geometry.silicateVolumeCubicMeters;
    geometry.felsicSilicateFraction =
        std::clamp(geometry.felsicMassKilograms / geometry.silicateMassKilograms, 0.0, 1.0);
    const double totalCrustVolume = geometry.silicateVolumeCubicMeters + surfaceIronMass * inverseIronDensity;
    geometry.silicateExposureFraction =
        totalCrustVolume > 0.0 ? std::clamp(geometry.silicateVolumeCubicMeters / totalCrustVolume, 0.0, 1.0) : 0.0;
    geometry.airyBuoyancyFactor =
        (basaltBuoyancy * basaltVolume + felsicBuoyancy * felsicVolume) / geometry.silicateVolumeCubicMeters;

    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double silicateThicknessMeters = geometry.silicateVolumeCubicMeters / clampedArea;
    if (silicateThicknessMeters > minimumErodibleSilicateCrustThicknessMeters) {
        const double erodibleFraction = std::clamp(
            (silicateThicknessMeters - minimumErodibleSilicateCrustThicknessMeters) / silicateThicknessMeters, 0.0,
            1.0);
        geometry.erodibleSilicateMassKilograms = geometry.silicateMassKilograms * erodibleFraction;
    }
    return geometry;
}

[[nodiscard]] inline float computeFreshSedimentInitialPorosityFraction(double coarsePerArea, double finePerArea,
                                                                       double carbonateCarbonDioxidePerArea,
                                                                       double solidThicknessMeters = 0.0) noexcept {
    const double carbonateRock =
        carbonateCarbonDioxidePerArea * columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double total = coarsePerArea + finePerArea + carbonateRock;
    double surfacePorosity = columnStratigraphy::coarseClasticInitialPorosityFraction;
    double decayPerMeter = columnStratigraphy::coarseClasticCompactionDecayPerMeter;
    if (total > 0.0) {
        surfacePorosity = (coarsePerArea * columnStratigraphy::coarseClasticInitialPorosityFraction +
                           finePerArea * columnStratigraphy::fineClasticInitialPorosityFraction +
                           carbonateRock * columnStratigraphy::carbonateInitialPorosityFraction) /
                          total;
        decayPerMeter = (coarsePerArea * columnStratigraphy::coarseClasticCompactionDecayPerMeter +
                         finePerArea * columnStratigraphy::fineClasticCompactionDecayPerMeter +
                         carbonateRock * columnStratigraphy::carbonateCompactionDecayPerMeter) /
                        total;
    }
    if (solidThicknessMeters > 0.0) {
        return columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(surfacePorosity, decayPerMeter,
                                                                                    solidThicknessMeters);
    }
    return static_cast<float>(std::clamp(
        surfacePorosity, 0.0, static_cast<double>(columnStratigraphy::maximumStratigraphicPorosityFraction)));
}

// Commits strictly conserved silicate mass, crustal internal energy, rock-cycle lithology provenance, and pore fluid &
// solute exchange directly through authoritative ColumnStratigraphy, then refreshes derived 2D aggregates and
// invertible crustal thermodynamics.
[[nodiscard]] inline planetColumns::SurfaceFluidAndSoluteExchange commitColumnErosionAndLithologyDeltas(
    planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double deltaBasaltKilograms,
    double deltaFelsicKilograms, double deltaCrustEnergyJoules, double deltaCoarseKilograms, double deltaFineKilograms,
    double deltaCarbonateKilograms, double depositedFreshSedimentKilograms, double erodedRockDepthMeters,
    double addedGlacialErosionDepthMeters = 0.0, double deltaSoilKilograms = 0.0,
    const planetColumns::AmbientSurfaceSoluteRatios& ambientSoluteRatios = {}) noexcept {
    planetColumns::SurfaceFluidAndSoluteExchange exchange{};
    if (deltaBasaltKilograms == 0.0 && deltaFelsicKilograms == 0.0 && deltaCrustEnergyJoules == 0.0 &&
        deltaCoarseKilograms == 0.0 && deltaFineKilograms == 0.0 && deltaCarbonateKilograms == 0.0 &&
        depositedFreshSedimentKilograms == 0.0 && erodedRockDepthMeters == 0.0 &&
        addedGlacialErosionDepthMeters == 0.0 && deltaSoilKilograms == 0.0) {
        return exchange;
    }

    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double inverseArea = 1.0 / cellArea;
    const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];

    const double removedBasaltPerArea = std::max(0.0, -deltaBasaltKilograms) * inverseArea;
    const double removedFelsicPerArea = std::max(0.0, -deltaFelsicKilograms) * inverseArea;
    const double removedCoarsePerArea = std::max(0.0, -deltaCoarseKilograms) * inverseArea;
    const double removedFinePerArea = std::max(0.0, -deltaFineKilograms) * inverseArea;
    const double removedCarbonatePerArea = std::max(0.0, -deltaCarbonateKilograms) * inverseArea;
    if (removedBasaltPerArea > 0.0 || removedFelsicPerArea > 0.0 || removedCoarsePerArea > 0.0 ||
        removedFinePerArea > 0.0 || removedCarbonatePerArea > 0.0) {
        const auto removal = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
            columns.stratigraphy, cellIndex, removedBasaltPerArea, removedFelsicPerArea, removedCoarsePerArea,
            removedFinePerArea, removedCarbonatePerArea, 0.0, 0.0, erodedRockDepthMeters > 0.0);
        if (removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
            exchange.surfaceRunoffWaterMassKilograms +=
                planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                    columns, cellIndex, removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea);
        }
        exchange.dissolvedCarbonateSoluteMassKilograms +=
            removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
        exchange.dissolvedSilicaSoluteMassKilograms +=
            removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
        exchange.dissolvedHaliteSaltMassKilograms +=
            removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea;
    }

    const double addedBasaltPerArea = std::max(0.0, deltaBasaltKilograms) * inverseArea;
    const double addedFelsicPerArea = std::max(0.0, deltaFelsicKilograms) * inverseArea;
    const double addedCoarsePerArea = std::max(0.0, deltaCoarseKilograms) * inverseArea;
    const double addedFinePerArea = std::max(0.0, deltaFineKilograms) * inverseArea;
    const double addedCarbonatePerArea = std::max(0.0, deltaCarbonateKilograms) * inverseArea;
    const double depositSolidThicknessMeters =
        addedBasaltPerArea / columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter +
        addedFelsicPerArea / columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter +
        (addedCarbonatePerArea * columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass) /
            columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
    const float initialPorosity = computeFreshSedimentInitialPorosityFraction(
        addedCoarsePerArea, addedFinePerArea, addedCarbonatePerArea, depositSolidThicknessMeters);
    exchange.add(planetColumns::depositSurficialClasticsAndCarbonateIntoColumn(
        columns, cellIndex, cellArea, inverseArea, addedBasaltPerArea, addedFelsicPerArea, addedCoarsePerArea,
        addedFinePerArea, addedCarbonatePerArea, initialPorosity, true, ambientSoluteRatios));

    columns.crustInternalEnergyJoules[cellIndex] =
        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaCrustEnergyJoules);
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);

    const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                    columns.surfaceIronMassKilograms[cellIndex];
    if (updatedCrustMass > 0.0) {
        const double felsicFraction = std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
        const double ironFraction =
            std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
        const auto phaseProperties = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
        const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
            columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phaseProperties);
        columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
    }

    if (deltaSoilKilograms != 0.0 && cellIndex < columns.soilRegolithMassKilograms.size()) {
        const double maximumSoil =
            std::max(0.0, (columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex]) -
                              (columns.coarseSiliciclasticMassKilograms[cellIndex] +
                               columns.fineSiliciclasticMassKilograms[cellIndex]));
        columns.soilRegolithMassKilograms[cellIndex] =
            std::clamp(columns.soilRegolithMassKilograms[cellIndex] + deltaSoilKilograms, 0.0, maximumSoil);
    }
    planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, previousCarbonate);
    planetColumns::erodeColumnVolcanicEdifices(columns, cellIndex, erodedRockDepthMeters);
    if (addedGlacialErosionDepthMeters > 0.0) {
        columns.glacialErosionDepthMeters[cellIndex] =
            std::min(planetColumns::maximumGlacialErosionDepthMeters,
                     columns.glacialErosionDepthMeters[cellIndex] + addedGlacialErosionDepthMeters);
    }
    return exchange;
}

[[nodiscard]] inline double computeDepositedSedimentVolumeCubicMeters(double coarseKilograms, double fineKilograms,
                                                                      double carbonateCarbonDioxideKilograms,
                                                                      double soilKilograms = 0.0) noexcept {
    const double coarseVolumeCubicMeters =
        std::max(0.0, coarseKilograms) / planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
    const double fineVolumeCubicMeters =
        std::max(0.0, fineKilograms) / planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
    const double carbonateVolumeCubicMeters =
        planetColumns::computeStoichiometricCarbonateMassKilograms(carbonateCarbonDioxideKilograms) /
        planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
    const double soilVolumeCubicMeters =
        std::max(0.0, soilKilograms) / planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    return coarseVolumeCubicMeters + fineVolumeCubicMeters + carbonateVolumeCubicMeters + soilVolumeCubicMeters;
}

template <typename CellGatherCallback>
inline void dispatchParallelErosionGatherWithRunoff(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                                    core::WorkQueue* workQueue,
                                                    CellGatherCallback&& cellGatherCallback) {
    const std::size_t cellCount = columns.columnCount();
    const auto ambientSoluteRatios = planetColumns::computeAmbientSurfaceSoluteRatios(columns, workQueue);
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
        cellChunkCount);
    auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                localExchange.accumulate(cellGatherCallback(static_cast<std::uint32_t>(index), ambientSoluteRatios));
            }
            chunkSurfacePointer[chunkIndex] = localExchange.combined();
        });
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges.span()));
}

} // namespace derivean::simulation::columnErosion::detail
