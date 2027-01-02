#include "column-tectonics/fn/EvaluateMetallicDiapirSegregation.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/PreserveMarineSeaIcePoreFluidReturn.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {
namespace {

// Two-layer Rayleigh-Taylor instability growth prefactor C_RT for a dense low-viscosity metallic layer sinking into a
// higher-viscosity silicate substrate (Chandrasekhar 1961; Whitehead & Luther 1975; Monteux et al. 2009; Turcotte &
// Schubert 2014 §6.13).
constexpr double rayleighTaylorMetallicDiapirGrowthCoefficient = 0.20;
// Intact vs. damaged solid lithospheric resistance multiplier relative to convecting upper-mantle channel viscosity
// (Golabek et al. 2009: fractured/yielding shear channels reduce effective diapir resistance by ~10x toward
// asthenospheric viscosity).
constexpr double fracturedDiapirSubstrateViscosityFactor = 0.25;
constexpr double intactDiapirSubstrateViscosityExcessFactor = 2.25;

[[nodiscard]] double computeDiapirSubstrateEffectiveViscosityPascalSeconds(double mantleTemperatureKelvin,
                                                                           double surfaceLiquidFraction,
                                                                           double brittleDamage) noexcept {
    const double upperMantleViscosityPascalSeconds =
        columnMantle::computeEffectiveChannelViscosityPascalSeconds(mantleTemperatureKelvin);
    const double clampedDamage = std::clamp(brittleDamage, 0.0, 1.0);
    const double solidSubstrateViscosityPascalSeconds =
        upperMantleViscosityPascalSeconds *
        (fracturedDiapirSubstrateViscosityFactor + intactDiapirSubstrateViscosityExcessFactor * (1.0 - clampedDamage));
    const double liquidViscosityPascalSeconds = thermodynamics::forsteriteEquationOfState.liquidViscosityPascalSeconds;
    const double meltMobility = std::clamp(rheology::smoothMeltMobilityFactor(surfaceLiquidFraction), 0.0, 1.0);
    if (meltMobility <= 0.0) {
        return solidSubstrateViscosityPascalSeconds;
    }
    if (meltMobility >= 1.0) {
        return liquidViscosityPascalSeconds;
    }
    const double logViscosity = (1.0 - meltMobility) * std::log(std::max(solidSubstrateViscosityPascalSeconds, 1.0)) +
                                meltMobility * std::log(std::max(liquidViscosityPascalSeconds, 1.0e-6));
    return std::max(liquidViscosityPascalSeconds, std::exp(logViscosity));
}

} // namespace

double computeCriticalSupportedSurfaceIronThicknessMeters(double surfaceGravityMetersPerSecondSquared,
                                                          double surfaceLiquidFraction, double brittleDamage) noexcept {
    constexpr double densityContrastKilogramsPerCubicMeter =
        planetColumns::referenceIronDensityKilogramsPerCubicMeter -
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double gravityMetersPerSecondSquared = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double meltMobility = std::clamp(rheology::smoothMeltMobilityFactor(surfaceLiquidFraction), 0.0, 1.0);
    const double solidCompetence = std::clamp(1.0 - meltMobility, 0.0, 1.0);
    const double damageStrengthRetention =
        std::clamp(1.0 - damageYieldWeakeningFraction * std::clamp(brittleDamage, 0.0, 1.0), 0.15, 1.0);
    const double effectiveSupportStressPascals =
        tectonicEffectiveYieldCohesionPascals * damageStrengthRetention * solidCompetence;
    return effectiveSupportStressPascals / (densityContrastKilogramsPerCubicMeter * gravityMetersPerSecondSquared);
}

double computeColumnMetallicDiapirSegregationThicknessMeters(double surfaceIronThicknessMeters,
                                                             double surfaceGravityMetersPerSecondSquared,
                                                             double mantleTemperatureKelvin,
                                                             double surfaceLiquidFraction, double brittleDamage,
                                                             double durationSeconds) noexcept {
    if (!(surfaceIronThicknessMeters > 0.0) || !(durationSeconds > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double criticalThicknessMeters = computeCriticalSupportedSurfaceIronThicknessMeters(
        surfaceGravityMetersPerSecondSquared, surfaceLiquidFraction, brittleDamage);
    if (!(surfaceIronThicknessMeters > criticalThicknessMeters)) {
        return 0.0;
    }
    constexpr double densityContrastKilogramsPerCubicMeter =
        planetColumns::referenceIronDensityKilogramsPerCubicMeter -
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double excessThicknessMeters = surfaceIronThicknessMeters - criticalThicknessMeters;
    const double effectiveViscosityPascalSeconds = computeDiapirSubstrateEffectiveViscosityPascalSeconds(
        mantleTemperatureKelvin, surfaceLiquidFraction, brittleDamage);
    const double rateCoefficientPerMeterSecond =
        rayleighTaylorMetallicDiapirGrowthCoefficient *
        (densityContrastKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared) /
        std::max(effectiveViscosityPascalSeconds, 1.0e-6);
    const double dimensionlessGrowth = rateCoefficientPerMeterSecond * excessThicknessMeters * durationSeconds;
    const double remainingExcessMeters = excessThicknessMeters / (1.0 + dimensionlessGrowth);
    return std::clamp(excessThicknessMeters - remainingExcessMeters, 0.0, excessThicknessMeters);
}

MetallicDiapirSegregationSummary evolveColumnMetallicDiapirSegregation(planetColumns::PlanetColumns& columns,
                                                                       double durationSeconds,
                                                                       core::WorkQueue* workQueue) {
    MetallicDiapirSegregationSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U || !(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return summary;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const double* surfaceIronPointer = columns.surfaceIronMassKilograms.data();
    bool hasAnySurfaceIron = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (surfaceIronPointer[cellIndex] > 0.0) {
            hasAnySurfaceIron = true;
            break;
        }
    }
    if (!hasAnySurfaceIron) {
        return summary;
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    constexpr double ironDensityKilogramsPerCubicMeter = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    const double gravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const auto& cellAreas = columns.grid->cellAreasSquareMeters;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSegregatedIronMass(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSegregatedIronEnergy(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchange(
        chunkCount);
    planetColumns::DeterministicChunkBuffer<std::uint32_t> chunkActiveColumnCount(chunkCount, 0U);

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localIronMass{};
            world::CompensatedSum localIronEnergy{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            std::uint32_t localActiveCount = 0U;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double currentIronMassKilograms = columns.surfaceIronMassKilograms[columnIndex];
                if (!(currentIronMassKilograms > 0.0)) {
                    continue;
                }
                const double cellAreaSquareMeters = std::max(cellAreas[columnIndex], 1.0);
                const double inverseCellArea = 1.0 / cellAreaSquareMeters;
                const double currentIronThicknessMeters =
                    (currentIronMassKilograms * inverseCellArea) / ironDensityKilogramsPerCubicMeter;
                const double sunkThicknessMeters = computeColumnMetallicDiapirSegregationThicknessMeters(
                    currentIronThicknessMeters, gravityMetersPerSecondSquared,
                    columns.mantleTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex],
                    columns.brittleDamage[columnIndex], durationSeconds);
                if (!(sunkThicknessMeters > 0.0)) {
                    continue;
                }
                const double requestedIronPerArea = std::min(sunkThicknessMeters * ironDensityKilogramsPerCubicMeter,
                                                             currentIronMassKilograms * inverseCellArea);
                const double preRemovalCrustMassKilograms = columns.basaltMassKilograms[columnIndex] +
                                                            columns.felsicMassKilograms[columnIndex] +
                                                            currentIronMassKilograms;
                const double preRemovalCrustEnergyJoules = columns.crustInternalEnergyJoules[columnIndex];
                const double priorFlexuralMassPerArea =
                    planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(
                        columns, static_cast<std::uint32_t>(columnIndex), inverseCellArea);

                const auto removal = columnStratigraphy::removeBasalSurfaceIronFromColumnStratigraphy(
                    columns.stratigraphy, columnIndex, requestedIronPerArea);
                const double removedIronMassKilograms =
                    removal.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
                const double liberatedFluidMassKilograms =
                    removal.removedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
                if (!(removedIronMassKilograms > 0.0)) {
                    continue;
                }

                const double transferredEnergyJoules =
                    planetColumns::computeConservativeCrustMetallicIronTransferEnergyJoules(
                        columns.crustTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex],
                        preRemovalCrustMassKilograms, preRemovalCrustEnergyJoules, removedIronMassKilograms);
                const double updatedCrustEnergyJoules =
                    std::max(0.0, preRemovalCrustEnergyJoules - transferredEnergyJoules);
                const double actualRemovedEnergyJoules = preRemovalCrustEnergyJoules - updatedCrustEnergyJoules;
                columns.crustInternalEnergyJoules[columnIndex] = updatedCrustEnergyJoules;

                const double runoff = liberatedFluidMassKilograms > 0.0
                                          ? detail::returnLiberatedPoreFluidOrAtmosphereRunoffPreservingMarineSeaIce(
                                                columns, columnIndex, liberatedFluidMassKilograms)
                                          : 0.0;
                localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                    .surfaceRunoffWaterMassKilograms = runoff,
                    .dissolvedCarbonateSoluteMassKilograms =
                        removal.removedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters,
                    .dissolvedSilicaSoluteMassKilograms =
                        removal.removedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters,
                    .dissolvedHaliteSaltMassKilograms =
                        removal.removedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters,
                });

                planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
                const double updatedFlexuralMassPerArea =
                    planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(
                        columns, static_cast<std::uint32_t>(columnIndex), inverseCellArea);
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    std::max(0.0, columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] -
                                      std::max(0.0, priorFlexuralMassPerArea - updatedFlexuralMassPerArea));
                planetColumns::refreshColumnCrustThermalStateAfterIronRemoval(columns, columnIndex);
                columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] =
                    computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns,
                                                                         static_cast<std::uint32_t>(columnIndex));

                world::accumulate(localIronMass, removedIronMassKilograms);
                world::accumulate(localIronEnergy, actualRemovedEnergyJoules);
                ++localActiveCount;
            }
            chunkSegregatedIronMass[chunkIndex] = world::combined(localIronMass);
            chunkSegregatedIronEnergy[chunkIndex] = world::combined(localIronEnergy);
            chunkSurfaceExchange[chunkIndex] = localExchange.combined();
            chunkActiveColumnCount[chunkIndex] = localActiveCount;
        });

    const double totalSegregatedIronMassKilograms =
        planetColumns::sumDeterministicChunkTotals(chunkSegregatedIronMass.span());
    const double totalSegregatedIronEnergyJoules =
        planetColumns::sumDeterministicChunkTotals(chunkSegregatedIronEnergy.span());
    std::uint32_t totalActiveColumns = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        totalActiveColumns += chunkActiveColumnCount[chunkIndex];
    }
    if (totalSegregatedIronMassKilograms > 0.0 || totalSegregatedIronEnergyJoules > 0.0) {
        planetColumns::depositMetallicIronIntoCoreReservoir(columns, totalSegregatedIronMassKilograms,
                                                            totalSegregatedIronEnergyJoules, true);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchange.span()));

    summary.segregatedCoreIronMassKilograms = totalSegregatedIronMassKilograms;
    summary.segregatedCoreIronEnergyJoules = totalSegregatedIronEnergyJoules;
    summary.activeSegregatingColumnCount = totalActiveColumns;
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnTectonics
