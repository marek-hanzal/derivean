#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

constexpr double gigaPascalToPascals = 1.0e9;

} // namespace

SingleColumnDecarbonationOutput evolveSingleColumnLayeredDecarbonationAndDehydration(
    ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double durationSeconds, double mantleTemperatureKelvin,
    double lithosphereThicknessMeters) noexcept {
    SingleColumnDecarbonationOutput output{};
    if (!(durationSeconds > 0.0)) {
        return output;
    }
    std::array<StratigraphicHorizonUnit, maximumStratigraphicUnitsPerColumn> gatheredUnits{};
    std::array<HorizonPhysicalProperties, maximumStratigraphicUnitsPerColumn> unusedInitialProperties{};
    const HorizonThermalProfileSample profile = evaluateColumnHorizonThermalProfileWithUnits(
        state, columnIndex, surfaceTemperatureKelvin, crustTemperatureKelvin, surfaceLiquidFraction,
        basalHeatFluxWattsPerSquareMeter, surfaceGravityMetersPerSecondSquared, gatheredUnits, unusedInitialProperties,
        mantleTemperatureKelvin, lithosphereThicknessMeters);
    const std::uint32_t activeCount = profile.activeUnitCount;
    if (activeCount == 0U) {
        return output;
    }
    const double surfaceMoltenContactRamp =
        math::evaluateSmoothStep(800.0, 950.0, surfaceTemperatureKelvin) *
        math::evaluateSmoothStep(0.05, 0.25, surfaceLiquidFraction) *
        math::evaluateSmoothStep(localDecarbonationBaseTemperatureKelvin,
                                 localDecarbonationBaseTemperatureKelvin + localDecarbonationRampWidthKelvin,
                                 crustTemperatureKelvin);
    const double subsurfaceMeltActivity =
        math::evaluateSmoothStep(0.10, 0.30, surfaceLiquidFraction) *
        math::evaluateSmoothStep(localDecarbonationBaseTemperatureKelvin,
                                 localDecarbonationBaseTemperatureKelvin + localDecarbonationRampWidthKelvin,
                                 crustTemperatureKelvin);

    bool mutatedAnyHorizon = false;
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        StratigraphicHorizonUnit& unit = gatheredUnits[unitIndex];
        const bool hasCarbonate = unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0;
        const bool hasPoreFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0;
        if (!hasCarbonate && !hasPoreFluid) {
            continue;
        }

        const double topTemperature = profile.topTemperatureKelvin[unitIndex];
        const double horizonTemperature = profile.midpointTemperatureKelvin[unitIndex];
        const double baseTemperature = profile.baseTemperatureKelvin[unitIndex];
        const double pressureGigaPascals = profile.midpointPressurePascals[unitIndex] / gigaPascalToPascals;
        bool unitMutated = false;

        if (hasCarbonate) {
            const double pressureShift =
                std::min(localDecarbonationMaximumPressureShiftKelvin,
                         localDecarbonationPressureSlopeKelvinPerGigaPascal * std::max(0.0, pressureGigaPascals));
            const double onsetTemperature = localDecarbonationBaseTemperatureKelvin + pressureShift;
            const double solidThermalRamp =
                std::clamp((horizonTemperature - onsetTemperature) / localDecarbonationRampWidthKelvin, 0.0, 1.0);
            // Both solid burial metamorphism (Harker & Tuttle 1956; Kerrick & Connolly 2001) and basal magmatic contact
            // decarbonate the lower zone of a thick carbonate horizon once baseTemperature > T_decarb(P_u), even while
            // its exposed top sits under a cool ocean; thin cool seafloor veneers (baseTemperature << onset) remain
            // completely untouched.
            double basalSolidZoneRamp = 0.0;
            double basalMoltenZoneRamp = 0.0;
            if (baseTemperature > onsetTemperature) {
                const double horizonTemperatureSpan = std::max(baseTemperature - topTemperature, 1.0);
                const double heatedFraction =
                    std::clamp((baseTemperature - onsetTemperature) / horizonTemperatureSpan, 0.0, 1.0);
                const double meanHeatedExcessKelvin = 0.5 * (baseTemperature - onsetTemperature);
                basalSolidZoneRamp =
                    heatedFraction * std::clamp(meanHeatedExcessKelvin / localDecarbonationRampWidthKelvin, 0.0, 1.0);
                if (subsurfaceMeltActivity > 0.0) {
                    const double basalExcessRamp =
                        std::clamp((baseTemperature - onsetTemperature) / localDecarbonationRampWidthKelvin, 0.0, 1.0);
                    basalMoltenZoneRamp = subsurfaceMeltActivity * heatedFraction * basalExcessRamp;
                }
            }
            const double effectiveSolidThermalRamp = std::max(solidThermalRamp, basalSolidZoneRamp);
            const double effectiveMoltenRamp = std::max(surfaceMoltenContactRamp, basalMoltenZoneRamp);
            const double ratePerSecond = (effectiveSolidThermalRamp / localSolidThermalDecarbonationTimescaleSeconds) +
                                         (effectiveMoltenRamp / localMoltenContactDecarbonationTimescaleSeconds);
            if (ratePerSecond > 0.0) {
                const double releaseFraction = 1.0 - std::exp(-ratePerSecond * durationSeconds);
                const double removedCarbonate =
                    unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * releaseFraction;
                if (removedCarbonate > 0.0) {
                    unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                        std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter - removedCarbonate);
                    // Urey metamorphic decarbonation (CaCO3 + SiO2 -> CaSiO3 + CO2): return the bound CaO cation mass
                    // stoichiometrically into the horizon's host silicate matrix alongside gas CO2 release.
                    const double returnedCalciumOxide =
                        removedCarbonate * stoichiometricCarbonateCationMassPerCarbonDioxideMass;
                    unit.maficSilicateMassPerAreaKilogramsPerSquareMeter += returnedCalciumOxide;
                    output.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter += removedCarbonate;
                    output.returnedCalciumOxideSilicateMassPerAreaKilogramsPerSquareMeter += returnedCalciumOxide;
                    unitMutated = true;
                }
            }
        }

        if (hasPoreFluid) {
            const double initialFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
            double removedUnitFluid = 0.0;
            const double dehydrationRamp =
                math::evaluateSmoothStep(localPoreFluidDehydrationLowerTemperatureKelvin,
                                         localPoreFluidDehydrationUpperTemperatureKelvin, horizonTemperature);
            const double dehydrationRate = (dehydrationRamp / localPoreFluidDehydrationTimescaleSeconds) +
                                           (surfaceMoltenContactRamp / localMoltenContactDecarbonationTimescaleSeconds);
            if (dehydrationRate > 0.0) {
                const double releaseFraction = 1.0 - std::exp(-dehydrationRate * durationSeconds);
                const double removedFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter * releaseFraction;
                if (removedFluid > 0.0) {
                    unit.poreFluidMassPerAreaKilogramsPerSquareMeter =
                        std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter - removedFluid);
                    removedUnitFluid += removedFluid;
                    unitMutated = true;
                }
            }
            if (unitMutated && unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                const HorizonPhysicalProperties updatedProperties =
                    evaluateHorizonPhysicalProperties(unit, std::max(horizonTemperature, 300.0));
                if (unit.poreFluidMassPerAreaKilogramsPerSquareMeter >
                    updatedProperties.poreFluidCapacityPerAreaKilogramsPerSquareMeter) {
                    const double overflowFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter -
                                                 updatedProperties.poreFluidCapacityPerAreaKilogramsPerSquareMeter;
                    unit.poreFluidMassPerAreaKilogramsPerSquareMeter =
                        updatedProperties.poreFluidCapacityPerAreaKilogramsPerSquareMeter;
                    removedUnitFluid += overflowFluid;
                }
            }
            if (removedUnitFluid > 0.0) {
                output.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter += removedUnitFluid;
                const double soluteReleaseFraction =
                    (unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 && initialFluid > 0.0)
                        ? std::clamp(removedUnitFluid / initialFluid, 0.0, 1.0)
                        : 1.0;
                const double removedCarbSolute =
                    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                const double removedSilSolute =
                    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                const double removedSaltSolute =
                    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
                    std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter - removedCarbSolute);
                unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = std::max(
                    0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter - removedSilSolute);
                unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = std::max(
                    0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter - removedSaltSolute);
                output.dehydratedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter += removedCarbSolute;
                output.dehydratedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter += removedSilSolute;
                output.dehydratedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter += removedSaltSolute;
                syncStratigraphicUnitSoluteFractionsFromMasses(unit);
            }
        }

        if (unitMutated) {
            clampStratigraphicHorizonUnitInPlace(unit);
            writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
            mutatedAnyHorizon = true;
        }
    }

    if (mutatedAnyHorizon) {
        compactEmptyStratigraphicHorizons(state, columnIndex);
    }
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
