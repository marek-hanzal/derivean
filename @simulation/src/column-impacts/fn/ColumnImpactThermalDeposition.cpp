#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>

namespace derivean::simulation::columnImpacts {
namespace {

void depositWeightedColumnShockHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                    double transientCraterDiameterMeters, double totalThermalEnergyJoules,
                                    std::span<const std::uint32_t> targetCells, std::span<const double> targetWeights,
                                    double totalWeightSum) noexcept {
    if (!(totalThermalEnergyJoules > 0.0)) {
        return;
    }
    if (targetCells.empty() || !(totalWeightSum > 0.0)) {
        depositShockHeatConservativelyOnCell(columns, hostCell, totalThermalEnergyJoules,
                                             transientCraterDiameterMeters);
        return;
    }
    double remainingHeat = totalThermalEnergyJoules;
    const std::size_t lastIndex = targetCells.size() - 1U;
    for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
        const std::uint32_t cellIndex = targetCells[slot];
        const double share = targetWeights[slot] / totalWeightSum;
        const double heatShare =
            (slot == lastIndex) ? remainingHeat : std::min(remainingHeat, totalThermalEnergyJoules * share);
        remainingHeat -= heatShare;
        depositShockHeatConservativelyOnCell(columns, cellIndex, heatShare, transientCraterDiameterMeters);
    }
}

} // namespace

void refreshColumnThermalStateAfterImpact(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                          double crustShockHeatAddedJoules,
                                          double mantleShockHeatAddedJoules) noexcept {
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    const double totalCrustMass = basaltMass + felsicMass + surfaceIronMass;
    if (totalCrustMass > 0.0) {
        const double felsicFraction = std::clamp(felsicMass / totalCrustMass, 0.0, 1.0);
        const double ironFraction = std::clamp(surfaceIronMass / totalCrustMass, 0.0, 1.0);
        const double specificEnthalpy = std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] / totalCrustMass);
        const auto inverted =
            planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[cellIndex] = std::max(inverted.temperatureKelvin, 1.0);
        columns.surfaceLiquidFraction[cellIndex] = inverted.liquidFraction;
        // C-infinity smooth Costa et al. (2009) melt-mobility blend raises surface skin temperature continuously
        // toward crustal melt temperature only from surface-accessible melt (thin/hot lid) or fresh shock-generated
        // crustal melt (fraction of previously solid crust melted by this impact or direct shock-heated skin melt),
        // so tiny distal shock heat never flashes pre-existing deep lower-crustal partial melt beneath a cool thick
        // continental lithosphere onto the surface while giant crust-melting impacts still flash and sterilize it.
        if (crustShockHeatAddedJoules > 0.0) {
            const double currentSkin = columns.surfaceTemperatureKelvin[cellIndex];
            double effectiveSkinMeltFraction = inverted.liquidFraction;
            if (!planetColumns::isCrustMeltSurfaceAccessible(currentSkin,
                                                             columns.lithosphereThicknessMeters[cellIndex])) {
                const double shockSpecificEnthalpyDelta = crustShockHeatAddedJoules / totalCrustMass;
                const double preShockSpecificEnthalpy = std::max(0.0, specificEnthalpy - shockSpecificEnthalpyDelta);
                const double preShockLiquidFraction =
                    planetColumns::invertCrustSpecificEnthalpy(preShockSpecificEnthalpy, felsicFraction, ironFraction)
                        .liquidFraction;
                const double newlyMeltedSolidFraction = std::clamp((inverted.liquidFraction - preShockLiquidFraction) /
                                                                       std::max(1.0 - preShockLiquidFraction, 1.0e-6),
                                                                   0.0, 1.0);
                const double skinBaseEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                    std::max(currentSkin, 1.0), felsicFraction, ironFraction);
                const double shockHeatedSkinMeltFraction =
                    planetColumns::invertCrustSpecificEnthalpy(skinBaseEnthalpy + shockSpecificEnthalpyDelta,
                                                               felsicFraction, ironFraction)
                        .liquidFraction;
                effectiveSkinMeltFraction = std::max(newlyMeltedSolidFraction, shockHeatedSkinMeltFraction);
            }
            const double meltMobility = rheology::smoothMeltMobilityFactor(effectiveSkinMeltFraction);
            const double targetSkin =
                currentSkin + meltMobility * std::max(0.0, columns.crustTemperatureKelvin[cellIndex] - currentSkin);
            columns.surfaceTemperatureKelvin[cellIndex] = std::max(currentSkin, targetSkin);
        }
        const double surfaceAccessibleMeltFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
            columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex],
            columns.lithosphereThicknessMeters[cellIndex]);
        if (columns.surfaceTemperatureKelvin[cellIndex] > columnBiosphere::terrestrialSterilizationTemperatureKelvin ||
            surfaceAccessibleMeltFraction > columnBiosphere::moltenCrustCutoffLiquidFraction) {
            columns.soilRegolithMassKilograms[cellIndex] = 0.0;
            if (surfaceAccessibleMeltFraction > columnBiosphere::moltenCrustCutoffLiquidFraction) {
                columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
            }
            static_cast<void>(detail::oxidizeOrBuryColumnDestroyedVegetationCarbon(columns, cellIndex, true));
        }
    }
    if (mantleShockHeatAddedJoules > 0.0) {
        const double mantleMass = columns.mantleMassKilograms[cellIndex];
        if (mantleMass > 0.0) {
            columns.mantleTemperatureKelvin[cellIndex] = std::max(
                1.0,
                planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                    .temperatureKelvin);
        }
    }
}

double computeCrustShockHeatShare(const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                  double transientCraterDiameterMeters) noexcept {
    const double crustThicknessMeters =
        planetColumns::computeColumnCrustBulkProperties(columns, cellIndex).totalThicknessMeters;
    if (!(crustThicknessMeters > 0.0)) {
        return 0.0;
    }
    const double cavityDepthMeters =
        std::max(transientCraterDiameterMeters / (2.0 * std::numbers::sqrt2), crustThicknessMeters);
    return std::clamp(crustThicknessMeters / cavityDepthMeters, minimumThroughCrustShockHeatFraction, 1.0);
}

void depositShockHeatConservativelyOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                          double shockThermalEnergyJoules,
                                          double transientCraterDiameterMeters) noexcept {
    if (!(shockThermalEnergyJoules > 0.0)) {
        return;
    }
    const double crustShare = computeCrustShockHeatShare(columns, cellIndex, transientCraterDiameterMeters);
    const double crustHeatJoules = shockThermalEnergyJoules * crustShare;
    const double mantleHeatJoules = shockThermalEnergyJoules - crustHeatJoules;
    columns.crustInternalEnergyJoules[cellIndex] += crustHeatJoules;
    columns.mantleInternalEnergyJoules[cellIndex] += mantleHeatJoules;
    refreshColumnThermalStateAfterImpact(columns, cellIndex, crustHeatJoules, mantleHeatJoules);
}

void depositAccretedProjectileMassOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                         const ProjectileMaterialComposition& projectileMaterial, double massKilograms,
                                         double incomingEnthalpyJoules) noexcept {
    if (!(massKilograms > 0.0) && !(incomingEnthalpyJoules > 0.0)) {
        return;
    }
    const double ironMass = massKilograms * projectileMaterial.ironMassFraction;
    const double silicateMass = massKilograms - ironMass;
    columns.surfaceIronMassKilograms[cellIndex] += ironMass;
    columns.basaltMassKilograms[cellIndex] += silicateMass;
    columns.crustInternalEnergyJoules[cellIndex] += incomingEnthalpyJoules;
    refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
}

void depositResolvedBasinShockHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                   const crustalImpacts::BolideImpactSurfaceResponse& response,
                                   double shockThermalEnergyJoules, const ColumnImpactApplicationWorkspace& workspace,
                                   double meltWeightSum) noexcept {
    depositWeightedColumnShockHeat(columns, hostCell, response.transientCraterDiameterMeters, shockThermalEnergyJoules,
                                   workspace.meltCells, workspace.meltWeights, meltWeightSum);
}

void depositResolvedBasinFallbackHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                      const crustalImpacts::BolideImpactSurfaceResponse& response,
                                      double fallbackThermalEnergyJoules,
                                      const ColumnImpactApplicationWorkspace& workspace,
                                      double accretionWeightSum) noexcept {
    depositWeightedColumnShockHeat(columns, hostCell, response.transientCraterDiameterMeters,
                                   fallbackThermalEnergyJoules, workspace.accretionCells, workspace.accretionWeights,
                                   accretionWeightSum);
}

} // namespace derivean::simulation::columnImpacts
