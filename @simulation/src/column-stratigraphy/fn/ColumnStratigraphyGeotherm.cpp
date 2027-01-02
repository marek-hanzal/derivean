#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "math/fn/Smoothstep.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

HorizonThermalProfileSample evaluateColumnHorizonThermalProfileWithUnits(
    const ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    std::array<StratigraphicHorizonUnit, maximumStratigraphicUnitsPerColumn>& unitsOut,
    std::array<HorizonPhysicalProperties, maximumStratigraphicUnitsPerColumn>& initialPropertiesOut,
    double mantleTemperatureKelvin, double lithosphereThicknessMeters, bool includeProvenanceFields) noexcept {
    HorizonThermalProfileSample sample{};
    if (columnIndex >= state.activeUnitCount.size()) {
        return sample;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]),
                                               static_cast<std::uint32_t>(state.layers.size()));
    sample.activeUnitCount = activeCount;
    if (activeCount == 0U) {
        sample.mohoTemperatureKelvin = std::max(surfaceTemperatureKelvin, crustTemperatureKelvin);
        return sample;
    }

    const double referenceTemperature = std::max(crustTemperatureKelvin, 300.0);
    std::array<double, maximumStratigraphicUnitsPerColumn> unitMass{};
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        StratigraphicHorizonUnit unit{};
        if (includeProvenanceFields) {
            unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        } else {
            const auto& layer = state.layers[unitIndex];
            unit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
                layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
                layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter =
                layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter =
                layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.evaporiteMassPerAreaKilogramsPerSquareMeter =
                layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.surfaceIronMassPerAreaKilogramsPerSquareMeter =
                layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.poreFluidMassPerAreaKilogramsPerSquareMeter =
                layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
                layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
                layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
                layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
            unit.porosityFraction = layer.porosityFraction[columnIndex];
            unit.cementationFraction = layer.cementationFraction[columnIndex];
        }
        const HorizonPhysicalProperties properties = evaluateHorizonPhysicalProperties(unit, referenceTemperature);
        unitsOut[unitIndex] = unit;
        initialPropertiesOut[unitIndex] = properties;
        sample.bulkThicknessMeters[unitIndex] = properties.bulkThicknessMeters;
        sample.thermalResistanceSquareMeterKelvinPerWatt[unitIndex] =
            properties.thermalResistanceSquareMeterKelvinPerWatt;
        unitMass[unitIndex] = properties.totalBulkMassPerAreaKilogramsPerSquareMeter;
        sample.totalThicknessMeters += properties.bulkThicknessMeters;
        sample.totalThermalResistanceSquareMeterKelvinPerWatt += properties.thermalResistanceSquareMeterKelvinPerWatt;
    }

    const double halfThickness = 0.5 * sample.totalThicknessMeters;
    double depthFromSurface = 0.0;
    double upperHalfResistance = 0.0;
    for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
        const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
        const double thickness = sample.bulkThicknessMeters[unitIndex];
        if (thickness > 0.0 && depthFromSurface < halfThickness) {
            const double halfFraction = std::clamp((halfThickness - depthFromSurface) / thickness, 0.0, 1.0);
            upperHalfResistance += sample.thermalResistanceSquareMeterKelvinPerWatt[unitIndex] * halfFraction;
        }
        depthFromSurface += thickness;
    }
    sample.upperHalfThermalResistanceSquareMeterKelvinPerWatt = upperHalfResistance;

    const double clampedSurfaceTemperature = std::max(surfaceTemperatureKelvin, 1.0);
    const double clampedCrustTemperature = std::max(crustTemperatureKelvin, clampedSurfaceTemperature);
    const bool useFullLithosphereGeotherm =
        lithosphereThicknessMeters > 0.0 && mantleTemperatureKelvin > clampedSurfaceTemperature;
    constexpr double mantleConductivity =
        thermodynamics::forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double subMohoMantleResistance =
        useFullLithosphereGeotherm
            ? (std::max(0.0, lithosphereThicknessMeters - sample.totalThicknessMeters) / mantleConductivity)
            : 0.0;
    const double totalLithosphereResistance =
        std::max(sample.totalThermalResistanceSquareMeterKelvinPerWatt + subMohoMantleResistance, 1.0);
    constexpr double minimumUpperHalfThermalResistance = 1.0e-12;
    const double upperFlux = upperHalfResistance > minimumUpperHalfThermalResistance
                                 ? ((clampedCrustTemperature - clampedSurfaceTemperature) / upperHalfResistance)
                                 : 0.0;
    const double lowerFlux = std::max(std::max(0.0, basalHeatFluxWattsPerSquareMeter), upperFlux);
    // Only blend horizons toward bulk crust melt temperature when the surface itself is hot/molten (> 800 K), never
    // when cool seafloor sediment sits above a thin young oceanic lithosphere.
    const double surfaceMoltenContactBlend = math::evaluateSmoothStep(800.0, 950.0, clampedSurfaceTemperature) *
                                             math::evaluateSmoothStep(0.0, 0.15, surfaceLiquidFraction);
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);

    const double lowerLithosphereResistance = std::max(totalLithosphereResistance - upperHalfResistance, 1.0);
    const double lowerLithosphereFlux =
        useFullLithosphereGeotherm ? ((mantleTemperatureKelvin - clampedCrustTemperature) / lowerLithosphereResistance)
                                   : lowerFlux;

    // Exact piecewise-linear 2-node conductive geotherm through (0, T_surface) -> (R_upper, T_crust) ->
    // (R_total_lithosphere, T_mantle): honors the authoritative 2-node crustal enthalpy state during transient cooling
    // (e.g., hot newly solidified Hadean crust over a thickening lid) while collapsing identically to the steady-state
    // linear lithosphere geotherm once T_crust reaches conductive equilibrium, and converging continuously to T_crust
    // as R_upper -> 0+ without any step discontinuity.
    const auto evaluateConductiveTemperature = [&](double cumulativeResistance) noexcept -> double {
        if (upperHalfResistance <= minimumUpperHalfThermalResistance) {
            return clampedCrustTemperature;
        }
        if (cumulativeResistance <= upperHalfResistance) {
            const double upperFraction = std::clamp(cumulativeResistance / upperHalfResistance, 0.0, 1.0);
            return clampedSurfaceTemperature + (clampedCrustTemperature - clampedSurfaceTemperature) * upperFraction;
        }
        const double lowerTemperature =
            clampedCrustTemperature + lowerLithosphereFlux * (cumulativeResistance - upperHalfResistance);
        return useFullLithosphereGeotherm
                   ? std::min(std::max(mantleTemperatureKelvin, clampedCrustTemperature), lowerTemperature)
                   : lowerTemperature;
    };

    double resistanceAbove = 0.0;
    double overburdenAbove = 0.0;
    for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
        const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
        const double resistance = sample.thermalResistanceSquareMeterKelvinPerWatt[unitIndex];
        const double mass = unitMass[unitIndex];
        const double topConductive = evaluateConductiveTemperature(resistanceAbove);
        const double midpointConductive = evaluateConductiveTemperature(resistanceAbove + 0.5 * resistance);
        const double baseConductive = evaluateConductiveTemperature(resistanceAbove + resistance);
        sample.topTemperatureKelvin[unitIndex] =
            topConductive + surfaceMoltenContactBlend * std::max(0.0, clampedCrustTemperature - topConductive);
        sample.midpointTemperatureKelvin[unitIndex] =
            midpointConductive +
            surfaceMoltenContactBlend * std::max(0.0, clampedCrustTemperature - midpointConductive);
        sample.baseTemperatureKelvin[unitIndex] =
            baseConductive + surfaceMoltenContactBlend * std::max(0.0, clampedCrustTemperature - baseConductive);
        sample.overburdenMassPerAreaKilogramsPerSquareMeter[unitIndex] = overburdenAbove + 0.5 * mass;
        sample.midpointPressurePascals[unitIndex] = gravity * (overburdenAbove + 0.5 * mass);
        resistanceAbove += resistance;
        overburdenAbove += mass;
    }
    sample.mohoTemperatureKelvin = evaluateConductiveTemperature(sample.totalThermalResistanceSquareMeterKelvinPerWatt);
    return sample;
}

} // namespace derivean::simulation::columnStratigraphy
