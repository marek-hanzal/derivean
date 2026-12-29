#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDiagenesisHelpers.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

constexpr double universalGasConstantJoulesPerMoleKelvin = 8.314462618;
constexpr double quartzCementationActivationEnergyJoulesPerMole = 55'000.0;
constexpr double quartzCementationReferenceTemperatureKelvin = 353.15;
constexpr double quartzCementationReferenceRatePerSecond = 1.0 / (1.0e7 * chronology::secondsPerJulianYear);
constexpr double metamorphicRecrystallizationOnsetTemperatureKelvin = 773.15;
constexpr double metamorphicRecrystallizationTimescaleSeconds = 2.0e6 * chronology::secondsPerJulianYear;

void computeLithologyCompactionParameters(const StratigraphicHorizonUnit& unit, double& initialPorosityOut,
                                          double& decayConstantPerMeterOut) noexcept {
    const auto breakdown = decomposeStratigraphicHorizonConstituents(unit);
    if (!(breakdown.totalSolidMassPerArea > 0.0)) {
        initialPorosityOut = 0.0;
        decayConstantPerMeterOut = crystallineCompactionDecayPerMeter;
        return;
    }
    const double crystalline = breakdown.crystallineMaficMassPerArea + breakdown.crystallineFelsicMassPerArea;
    const double currentPorosity = static_cast<double>(unit.porosityFraction);
    initialPorosityOut = (breakdown.coarseClasticMassPerArea * coarseClasticInitialPorosityFraction +
                          breakdown.fineClasticMassPerArea * fineClasticInitialPorosityFraction +
                          breakdown.carbonateRockMassPerArea * carbonateInitialPorosityFraction +
                          breakdown.evaporiteMassPerArea * evaporiteInitialPorosityFraction +
                          (crystalline + breakdown.surfaceIronMassPerArea) *
                              std::min(currentPorosity, static_cast<double>(extrusiveIgneousInitialPorosityFraction))) /
                         breakdown.totalSolidMassPerArea;
    decayConstantPerMeterOut = (breakdown.coarseClasticMassPerArea * coarseClasticCompactionDecayPerMeter +
                                breakdown.fineClasticMassPerArea * fineClasticCompactionDecayPerMeter +
                                breakdown.carbonateRockMassPerArea * carbonateCompactionDecayPerMeter +
                                breakdown.evaporiteMassPerArea * evaporiteCompactionDecayPerMeter +
                                (crystalline + breakdown.surfaceIronMassPerArea) * crystallineCompactionDecayPerMeter) /
                               breakdown.totalSolidMassPerArea;
}

} // namespace

SingleColumnDiagenesisOutput evolveSingleColumnStratigraphyDiagenesis(
    ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double durationSeconds, double mantleTemperatureKelvin,
    double lithosphereThicknessMeters, double precomputedCompactionRelaxation) noexcept {
    SingleColumnDiagenesisOutput output{};
    if (!(durationSeconds > 0.0)) {
        return output;
    }
    std::array<StratigraphicHorizonUnit, maximumStratigraphicUnitsPerColumn> gatheredUnits{};
    std::array<HorizonPhysicalProperties, maximumStratigraphicUnitsPerColumn> initialProperties{};
    const HorizonThermalProfileSample profile = evaluateColumnHorizonThermalProfileWithUnits(
        state, columnIndex, surfaceTemperatureKelvin, crustTemperatureKelvin, surfaceLiquidFraction,
        basalHeatFluxWattsPerSquareMeter, surfaceGravityMetersPerSecondSquared, gatheredUnits, initialProperties,
        mantleTemperatureKelvin, lithosphereThicknessMeters);
    const std::uint32_t activeCount = profile.activeUnitCount;
    if (activeCount == 0U) {
        return output;
    }
    const double compactionRelaxation =
        precomputedCompactionRelaxation >= 0.0
            ? precomputedCompactionRelaxation
            : (1.0 - std::exp(-durationSeconds / compactionMechanicalRelaxationTimescaleSeconds));

    // Walk bottom-up (Moho 0 -> surface activeUnitCount - 1) so compaction-expelled pore fluid and dissolved solutes
    // migrate upward through overlying pore space before emerging conservatively into planetary surface reservoirs.
    double risingPoreFluidPerArea = 0.0;
    double risingCarbonateSoluteMass = 0.0;
    double risingSilicaIronSoluteMass = 0.0;
    double risingHaliteSoluteMass = 0.0;

    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        StratigraphicHorizonUnit& unit = gatheredUnits[unitIndex];
        const HorizonPhysicalProperties& preProperties = initialProperties[unitIndex];
        const double horizonTemperature = std::max(profile.midpointTemperatureKelvin[unitIndex], 1.0);
        const double overburdenDepthMeters = profile.overburdenMassPerAreaKilogramsPerSquareMeter[unitIndex] /
                                             compactionReferenceOverburdenDensityKilogramsPerCubicMeter;

        // 1. Reactive cementation (Walderhaug 1996 Arrhenius + Steefel & Lasaga 1994 saturation-ratio acceleration):
        //    every kg/m^2 of depleted aqueous solute precipitates conservatively into its solid horizon constituent.
        const double cementation = std::clamp(static_cast<double>(unit.cementationFraction), 0.0, 1.0);
        const double soluteActivity =
            preProperties.poreFluidSaturationFraction * detail::computeReactiveSoluteSaturationActivity(unit);
        const double arrheniusExponent =
            std::clamp((-quartzCementationActivationEnergyJoulesPerMole / universalGasConstantJoulesPerMoleKelvin) *
                           ((1.0 / horizonTemperature) - (1.0 / quartzCementationReferenceTemperatureKelvin)),
                       -40.0, 20.0);
        const double cementationRate = quartzCementationReferenceRatePerSecond * std::exp(arrheniusExponent) *
                                       (1.0 + reactiveSoluteCementationAccelerationGain * soluteActivity);
        const double remainingUncemented = std::max(0.0, 1.0 - cementation);
        const double cementationAdvance = remainingUncemented * (1.0 - std::exp(-cementationRate * durationSeconds));
        double updatedCementation = std::clamp(cementation + cementationAdvance, 0.0, 1.0);
        const auto precipitation =
            detail::precipitateReactivePoreSolutesDuringCementation(unit, cementationAdvance, remainingUncemented);
        output.precipitatedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
            precipitation.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
        output.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter +=
            precipitation.silicaMassPerAreaKilogramsPerSquareMeter;
        output.precipitatedEvaporiteMassPerAreaKilogramsPerSquareMeter +=
            precipitation.evaporiteMassPerAreaKilogramsPerSquareMeter;
        const bool precipitatedAnySolid = precipitation.precipitatedAnySolid;

        // 2. Mechanical burial compaction (Sclater & Christie 1980) coupled with cementation pore occlusion.
        double initialPorosity = 0.0;
        double decayPerMeter = crystallineCompactionDecayPerMeter;
        computeLithologyCompactionParameters(unit, initialPorosity, decayPerMeter);
        const double equilibriumPorosity =
            std::clamp(initialPorosity * std::exp(-decayPerMeter * std::max(0.0, overburdenDepthMeters)) *
                           (1.0 - maximumCementationPorosityReductionFraction * updatedCementation),
                       0.0, static_cast<double>(maximumStratigraphicPorosityFraction));
        double updatedPorosity = static_cast<double>(unit.porosityFraction);
        if (updatedPorosity > equilibriumPorosity) {
            updatedPorosity =
                equilibriumPorosity + (updatedPorosity - equilibriumPorosity) * (1.0 - compactionRelaxation);
        }

        // 3. Greenschist-facies metamorphic recrystallization: shrinks clastic sub-partitions back to crystalline rock
        //    without changing total (mafic + felsic) silicate mass, closing residual porosity.
        if (horizonTemperature > metamorphicRecrystallizationOnsetTemperatureKelvin) {
            const double thermalDrive =
                std::clamp((horizonTemperature - metamorphicRecrystallizationOnsetTemperatureKelvin) / 150.0, 0.0, 4.0);
            const double survival =
                std::exp(-thermalDrive * durationSeconds / metamorphicRecrystallizationTimescaleSeconds);
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter *= survival;
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter *= survival;
            updatedPorosity *= survival;
            updatedCementation = 1.0 - (1.0 - updatedCementation) * survival;
        }

        if (updatedPorosity < 1.0e-5 && isPureCrystallineSilicateOrIronUnit(unit)) {
            updatedPorosity = 0.0;
        }
        unit.porosityFraction = static_cast<float>(
            std::clamp(updatedPorosity, 0.0, static_cast<double>(maximumStratigraphicPorosityFraction)));
        unit.cementationFraction = static_cast<float>(std::clamp(updatedCementation, 0.0, 1.0));

        // 4. Conservative upward pore-fluid & dissolved-solute dewatering expulsion against compacted pore capacity.
        const double solidVolume = precipitatedAnySolid
                                       ? evaluateHorizonMassAndThickness(unit).solidGrainVolumePerAreaMeters
                                       : preProperties.solidGrainVolumePerAreaMeters;
        const double postPorosity = std::clamp(static_cast<double>(unit.porosityFraction), 0.0,
                                               static_cast<double>(maximumStratigraphicPorosityFraction));
        const double postBaseBulkThickness =
            solidVolume > 0.0 ? (solidVolume / std::max(1.0 - postPorosity, 0.05)) : 0.0;
        const double poreCapacity =
            std::max(0.0, postBaseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
        const double currentFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        const double totalAvailableFluid = currentFluid + risingPoreFluidPerArea;
        const double totalCarbonateSolute =
            std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) + risingCarbonateSoluteMass;
        const double totalSilicaSolute =
            std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) +
            risingSilicaIronSoluteMass;
        const double totalHaliteSolute =
            std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) + risingHaliteSoluteMass;
        if (totalAvailableFluid > 0.0) {
            const double retainedFluid = std::min(totalAvailableFluid, poreCapacity);
            const double expelledFluid = std::max(0.0, totalAvailableFluid - retainedFluid);
            const double expelledFraction =
                retainedFluid > 0.0 ? std::clamp(expelledFluid / totalAvailableFluid, 0.0, 1.0) : 1.0;
            risingPoreFluidPerArea = expelledFluid;
            risingCarbonateSoluteMass = totalCarbonateSolute * expelledFraction;
            risingSilicaIronSoluteMass = totalSilicaSolute * expelledFraction;
            risingHaliteSoluteMass = totalHaliteSolute * expelledFraction;
            unit.poreFluidMassPerAreaKilogramsPerSquareMeter = retainedFluid;
            unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, totalCarbonateSolute - risingCarbonateSoluteMass);
            unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, totalSilicaSolute - risingSilicaIronSoluteMass);
            unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, totalHaliteSolute - risingHaliteSoluteMass);
        } else {
            risingPoreFluidPerArea = 0.0;
            risingCarbonateSoluteMass = totalCarbonateSolute;
            risingSilicaIronSoluteMass = totalSilicaSolute;
            risingHaliteSoluteMass = totalHaliteSolute;
            unit.poreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
            unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
            unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
            unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
        }
        syncStratigraphicUnitSoluteFractionsFromMasses(unit);
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }

    output.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter = risingPoreFluidPerArea;
    output.expelledCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = risingCarbonateSoluteMass;
    output.expelledSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = risingSilicaIronSoluteMass;
    output.expelledHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = risingHaliteSoluteMass;
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
