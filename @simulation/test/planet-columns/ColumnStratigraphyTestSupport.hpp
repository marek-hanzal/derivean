#pragma once

#include "SimulationTestSupport.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test::columnStratigraphySuite {

template <typename ElementType>
[[nodiscard]] inline bool vectorsBitwiseEqual(const std::vector<ElementType>& left,
                                              const std::vector<ElementType>& right) noexcept {
    return left.size() == right.size() &&
           (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(ElementType)) == 0);
}

[[nodiscard]] inline bool stratigraphyLayersBitwiseEqual(const columnStratigraphy::ColumnStratigraphyState& left,
                                                         const columnStratigraphy::ColumnStratigraphyState& right,
                                                         bool checkExposedSurface = true) noexcept {
    if (left.columnCount != right.columnCount || !vectorsBitwiseEqual(left.activeUnitCount, right.activeUnitCount) ||
        !vectorsBitwiseEqual(left.erosionHiatusPending, right.erosionHiatusPending)) {
        return false;
    }
    const std::uint32_t maximumActive = std::max(columnStratigraphy::computeMaximumActiveUnitCount(left),
                                                 columnStratigraphy::computeMaximumActiveUnitCount(right));
    if (left.layers.size() < maximumActive || right.layers.size() < maximumActive) {
        return false;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < maximumActive; ++layerIndex) {
        const auto& leftLayer = left.layers[layerIndex];
        const auto& rightLayer = right.layers[layerIndex];
        if (!vectorsBitwiseEqual(leftLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.coarseClasticMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.fineClasticMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.fineClasticMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.evaporiteMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.evaporiteMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.surfaceIronMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.poreFluidMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.poreFluidMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedCarbonateSoluteFraction,
                                 rightLayer.dissolvedCarbonateSoluteFraction) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedSilicaAndIronSoluteFraction,
                                 rightLayer.dissolvedSilicaAndIronSoluteFraction) ||
            !vectorsBitwiseEqual(leftLayer.dissolvedHaliteSaltsSoluteFraction,
                                 rightLayer.dissolvedHaliteSaltsSoluteFraction) ||
            !vectorsBitwiseEqual(leftLayer.porosityFraction, rightLayer.porosityFraction) ||
            !vectorsBitwiseEqual(leftLayer.cementationFraction, rightLayer.cementationFraction) ||
            !vectorsBitwiseEqual(leftLayer.brittleDamageFraction, rightLayer.brittleDamageFraction) ||
            !vectorsBitwiseEqual(leftLayer.basalUnconformitySharpness, rightLayer.basalUnconformitySharpness)) {
            return false;
        }
    }
    if (!checkExposedSurface) {
        return true;
    }
    return vectorsBitwiseEqual(left.exposedSurface.exposedThicknessMeters,
                               right.exposedSurface.exposedThicknessMeters) &&
           vectorsBitwiseEqual(left.exposedSurface.exposedCarbonateFraction,
                               right.exposedSurface.exposedCarbonateFraction);
}

inline void setUniformCoolCrustState(planetColumns::PlanetColumns& columns, double basaltThicknessMeters,
                                     double felsicThicknessMeters, double temperatureKelvin,
                                     double lithosphereThicknessMeters) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        const double basaltMass = basaltThicknessMeters * basaltDensity * cellArea;
        const double felsicMass = felsicThicknessMeters * felsicDensity * cellArea;
        const double totalCrustMass = basaltMass + felsicMass;
        const double felsicFraction = totalCrustMass > 0.0 ? (felsicMass / totalCrustMass) : 0.0;
        columns.basaltMassKilograms[columnIndex] = basaltMass;
        columns.felsicMassKilograms[columnIndex] = felsicMass;
        columns.coarseSiliciclasticMassKilograms[columnIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[columnIndex] = 0.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = 0.0;
        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] = 0.0;
        columns.evaporiteThicknessMeters[columnIndex] = 0.0;
        columns.surfaceIronMassKilograms[columnIndex] = 0.0;
        columns.crustalPoreFluidMassKilograms[columnIndex] = 0.0;
        columns.crustTemperatureKelvin[columnIndex] = temperatureKelvin;
        columns.surfaceTemperatureKelvin[columnIndex] = temperatureKelvin;
        columns.crustInternalEnergyJoules[columnIndex] =
            totalCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(temperatureKelvin, felsicFraction);
        columns.surfaceLiquidFraction[columnIndex] =
            planetColumns::crustLiquidFractionFromTemperature(temperatureKelvin, felsicFraction);
        columns.lithosphereThicknessMeters[columnIndex] = lithosphereThicknessMeters;
        columns.cratonicKeelThicknessMeters[columnIndex] = 0.0;
        columns.brittleDamage[columnIndex] = 0.0;
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = totalCrustMass / cellArea;
        columns.waterMassKilograms[columnIndex] = 0.0;
        columns.surfaceIceMassKilograms[columnIndex] = 0.0;
        columns.surfaceIceFraction[columnIndex] = 0.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);
}

inline void accumulateStratigraphicUnitConstituents(const columnStratigraphy::StratigraphicHorizonUnit& unit,
                                                    double scale, std::array<double, 8U>& totals) noexcept {
    totals[0U] += unit.maficSilicateMassPerAreaKilogramsPerSquareMeter * scale;
    totals[1U] += unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter * scale;
    totals[2U] += unit.coarseClasticMassPerAreaKilogramsPerSquareMeter * scale;
    totals[3U] += unit.fineClasticMassPerAreaKilogramsPerSquareMeter * scale;
    totals[4U] += unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * scale;
    totals[5U] += unit.evaporiteMassPerAreaKilogramsPerSquareMeter * scale;
    totals[6U] += unit.surfaceIronMassPerAreaKilogramsPerSquareMeter * scale;
    totals[7U] += unit.poreFluidMassPerAreaKilogramsPerSquareMeter * scale;
}

[[nodiscard]] inline crustalImpacts::PhysicalBolideImpactEvent makeChondriticBolideEvent(
    const core::Vector3Double& impactDirection, double impactorDiameterMeters) noexcept {
    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double projectileMass = species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) *
                                  std::pow(impactorDiameterMeters, 3);
    return crustalImpacts::PhysicalBolideImpactEvent{
        .impactTimeSeconds = 1.0e14,
        .impactDirectionUnit = impactDirection,
        .projectileMassKilograms = projectileMass,
        .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * projectileMass * 17'000.0 * 17'000.0,
    };
}

[[nodiscard]] inline double computeBolideLedgerEnergyInputDeltaJoules(
    const planetColumns::PlanetColumnBalance& beforeBalance,
    const planetColumns::PlanetColumnBalance& afterBalance) noexcept {
    return planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.incomingEnthalpyJoules,
                                                        beforeBalance.bolideLedger.incomingEnthalpyCompensationJoules,
                                                        afterBalance.bolideLedger.incomingEnthalpyJoules,
                                                        afterBalance.bolideLedger.incomingEnthalpyCompensationJoules) +
           planetColumns::computeCompensatedScalarDelta(
               beforeBalance.bolideLedger.atmosphericHeatingEnergyJoules,
               beforeBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules,
               afterBalance.bolideLedger.atmosphericHeatingEnergyJoules,
               afterBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules) +
           planetColumns::computeCompensatedScalarDelta(
               beforeBalance.bolideLedger.shockThermalEnergyJoules,
               beforeBalance.bolideLedger.shockThermalEnergyCompensationJoules,
               afterBalance.bolideLedger.shockThermalEnergyJoules,
               afterBalance.bolideLedger.shockThermalEnergyCompensationJoules) +
           planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.seismicEnergyJoules,
                                                        beforeBalance.bolideLedger.seismicEnergyCompensationJoules,
                                                        afterBalance.bolideLedger.seismicEnergyJoules,
                                                        afterBalance.bolideLedger.seismicEnergyCompensationJoules) +
           planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.ejectaWorkEnergyJoules,
                                                        beforeBalance.bolideLedger.ejectaWorkEnergyCompensationJoules,
                                                        afterBalance.bolideLedger.ejectaWorkEnergyJoules,
                                                        afterBalance.bolideLedger.ejectaWorkEnergyCompensationJoules);
}

struct StratigraphyBoundsSnapshot {
    double stepPeakCarbonateThicknessMeters = 0.0;
    double peakCarbonateThicknessMeters = 0.0;
    double peakElevationMeters = -1.0e9;
    double maximumEffectiveKeelExcessMeters = 0.0;
    double maximumRawKeelExcessMeters = 0.0;
    std::uint32_t peakActiveUnits = 0U;
};

inline void updateColumnStratigraphyPeakBounds(const planetColumns::PlanetColumns& state,
                                               StratigraphyBoundsSnapshot& bounds) noexcept {
    const auto& grid = *state.grid;
    bounds.stepPeakCarbonateThicknessMeters = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < state.columnCount(); ++columnIndex) {
        const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        const double carbonateThicknessMeters =
            (state.crustCarbonateCarbonDioxideMassKilograms[columnIndex] *
             columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass) /
            (cellArea * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter);
        bounds.stepPeakCarbonateThicknessMeters =
            std::max(bounds.stepPeakCarbonateThicknessMeters, carbonateThicknessMeters);
        bounds.peakCarbonateThicknessMeters = std::max(bounds.peakCarbonateThicknessMeters, carbonateThicknessMeters);
        bounds.peakElevationMeters = std::max(bounds.peakElevationMeters, state.elevationMeters[columnIndex]);
        bounds.peakActiveUnits = std::max(bounds.peakActiveUnits,
                                          static_cast<std::uint32_t>(state.stratigraphy.activeUnitCount[columnIndex]));
        const auto geometry = planetColumns::computeColumnLithosphereGeometry(state, columnIndex);
        if (geometry.effectiveSubMohoKeelThicknessMeters > 0.0) {
            const double effectiveExcess =
                (geometry.totalCrustThicknessMeters + geometry.effectiveSubMohoKeelThicknessMeters) -
                geometry.thermalLithosphereThicknessMeters;
            bounds.maximumEffectiveKeelExcessMeters =
                std::max(bounds.maximumEffectiveKeelExcessMeters, effectiveExcess);
        }
        if (state.cratonicKeelThicknessMeters[columnIndex] > 0.0) {
            const double rawExcessMeters =
                (state.crustalTotalThicknessMeters[columnIndex] + state.cratonicKeelThicknessMeters[columnIndex]) -
                state.lithosphereThicknessMeters[columnIndex];
            bounds.maximumRawKeelExcessMeters = std::max(bounds.maximumRawKeelExcessMeters, rawExcessMeters);
        }
    }
}

void runColumnStratigraphyCoreBalanceChecks(int& failures);
void runColumnStratigraphyAdvectionAndRoutingChecks(int& failures);
void runColumnStratigraphyIsostasyAndBlanketingChecks(int& failures);
void runColumnStratigraphyDecarbonationChecks(int& failures);
void runColumnStratigraphyMechanicsChecks(int& failures);
void runColumnConservationAuditChecks(int& failures);

} // namespace derivean::simulation::test::columnStratigraphySuite
