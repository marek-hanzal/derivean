// Cohesive single-column stratigraphic burial compaction, reactive-solute cementation, greenschist recrystallization,
// and upward pore-fluid dewatering kernel (275 lines).
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDiagenesisHelpers.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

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
        mantleTemperatureKelvin, lithosphereThicknessMeters, false);
    const std::uint32_t activeCount = profile.activeUnitCount;
    if (activeCount == 0U) {
        return output;
    }
    const double compactionRelaxation =
        precomputedCompactionRelaxation >= 0.0
            ? precomputedCompactionRelaxation
            : (-std::expm1(-durationSeconds / compactionMechanicalRelaxationTimescaleSeconds));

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

        const float initialPorosityFloat = unit.porosityFraction;
        const float initialCementationFloat = unit.cementationFraction;
        const double initialPoreFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        const double initialCarbonateSolute =
            std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
        const double initialSilicaSolute =
            std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
        const double initialHaliteSolute =
            std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);

        // 1. Reactive cementation (Walderhaug 1996 Arrhenius + Steefel & Lasaga 1994 saturation-ratio acceleration):
        //    every kg/m^2 of depleted aqueous solute precipitates conservatively into its solid horizon constituent.
        const double cementation = std::clamp(static_cast<double>(initialCementationFloat), 0.0, 1.0);
        const double remainingUncemented = std::max(0.0, 1.0 - cementation);
        double updatedCementation = cementation;
        bool precipitatedAnySolid = false;
        if (remainingUncemented > 0.0) {
            const double soluteActivity =
                preProperties.poreFluidSaturationFraction * detail::computeReactiveSoluteSaturationActivity(unit);
            const double arrheniusExponent =
                std::clamp((-quartzCementationActivationEnergyJoulesPerMole / universalGasConstantJoulesPerMoleKelvin) *
                               ((1.0 / horizonTemperature) - (1.0 / quartzCementationReferenceTemperatureKelvin)),
                           -40.0, 20.0);
            const double cementationRate = quartzCementationReferenceRatePerSecond * std::exp(arrheniusExponent) *
                                           (1.0 + reactiveSoluteCementationAccelerationGain * soluteActivity);
            const double cementationAdvance = remainingUncemented * (-std::expm1(-cementationRate * durationSeconds));
            updatedCementation = std::clamp(cementation + cementationAdvance, 0.0, 1.0);
            const auto precipitation =
                detail::precipitateReactivePoreSolutesDuringCementation(unit, cementationAdvance, remainingUncemented);
            output.precipitatedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
                precipitation.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
            output.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter +=
                precipitation.silicaMassPerAreaKilogramsPerSquareMeter;
            output.precipitatedEvaporiteMassPerAreaKilogramsPerSquareMeter +=
                precipitation.evaporiteMassPerAreaKilogramsPerSquareMeter;
            precipitatedAnySolid = precipitation.precipitatedAnySolid;
        }

        // 2. Mechanical burial compaction (Sclater & Christie 1980) coupled with cementation pore occlusion.
        double updatedPorosity = static_cast<double>(initialPorosityFloat);
        if (updatedPorosity > 0.0) {
            double initialPorosity = 0.0;
            double decayPerMeter = crystallineCompactionDecayPerMeter;
            computeLithologyCompactionParameters(unit, initialPorosity, decayPerMeter);
            const double equilibriumPorosity =
                std::clamp(initialPorosity * std::exp(-decayPerMeter * std::max(0.0, overburdenDepthMeters)) *
                               (1.0 - maximumCementationPorosityReductionFraction * updatedCementation),
                           0.0, static_cast<double>(maximumStratigraphicPorosityFraction));
            if (updatedPorosity > equilibriumPorosity) {
                updatedPorosity =
                    std::max(equilibriumPorosity,
                             updatedPorosity - (updatedPorosity - equilibriumPorosity) * compactionRelaxation);
            }
        }

        // 3. Greenschist-facies metamorphic recrystallization: shrinks clastic sub-partitions back to crystalline rock
        //    without changing total (mafic + felsic) silicate mass, closing residual porosity.
        const bool recrystallized = horizonTemperature > metamorphicRecrystallizationOnsetTemperatureKelvin &&
                                    (unit.coarseClasticMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                     unit.fineClasticMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                     updatedPorosity > 0.0 || updatedCementation < 1.0);
        if (recrystallized) {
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
        const float nextPorosityFloat = static_cast<float>(
            std::clamp(updatedPorosity, 0.0, static_cast<double>(maximumStratigraphicPorosityFraction)));
        const float nextCementationFloat = static_cast<float>(std::clamp(updatedCementation, 0.0, 1.0));
        unit.porosityFraction = nextPorosityFloat;
        unit.cementationFraction = nextCementationFloat;

        // 4. Conservative upward pore-fluid & dissolved-solute dewatering expulsion against compacted pore capacity.
        const double currentFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        const double totalAvailableFluid = currentFluid + risingPoreFluidPerArea;
        const double totalCarbonateSolute =
            std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) + risingCarbonateSoluteMass;
        const double totalSilicaSolute =
            std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) +
            risingSilicaIronSoluteMass;
        const double totalHaliteSolute =
            std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) + risingHaliteSoluteMass;

        bool fluidOrSoluteChanged = false;
        if (totalAvailableFluid > 0.0 || totalCarbonateSolute > 0.0 || totalSilicaSolute > 0.0 ||
            totalHaliteSolute > 0.0) {
            const double solidVolume = precipitatedAnySolid
                                           ? evaluateHorizonMassAndThickness(unit).solidGrainVolumePerAreaMeters
                                           : preProperties.solidGrainVolumePerAreaMeters;
            const double postPorosity = static_cast<double>(nextPorosityFloat);
            const double postBaseBulkThickness =
                solidVolume > 0.0 ? (solidVolume / std::max(1.0 - postPorosity, 0.05)) : 0.0;
            const double poreCapacity =
                std::max(0.0, postBaseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
            const auto partition = partitionPoreFluidAndSolutesByRetainedFluid(
                totalAvailableFluid, totalCarbonateSolute, totalSilicaSolute, totalHaliteSolute,
                std::min(totalAvailableFluid, poreCapacity));
            risingPoreFluidPerArea = partition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
            risingCarbonateSoluteMass = partition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            risingSilicaIronSoluteMass = partition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            risingHaliteSoluteMass = partition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
            unit.poreFluidMassPerAreaKilogramsPerSquareMeter =
                partition.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter;
            unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
                partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
                partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
                partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
            fluidOrSoluteChanged =
                (unit.poreFluidMassPerAreaKilogramsPerSquareMeter != initialPoreFluid) ||
                (unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter != initialCarbonateSolute) ||
                (unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter != initialSilicaSolute) ||
                (unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter != initialHaliteSolute);
        }

        auto& layer = state.layers[unitIndex];
        if (precipitatedAnySolid || recrystallized) {
            clampStratigraphicHorizonUnitInPlace(unit);
            layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
            layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
            layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
            layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
            layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
            layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
            layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
            layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
            layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
            layer.porosityFraction[columnIndex] = unit.porosityFraction;
            layer.cementationFraction[columnIndex] = unit.cementationFraction;
            output.anyHorizonMutated = true;
        } else {
            if (nextPorosityFloat != initialPorosityFloat) {
                layer.porosityFraction[columnIndex] = nextPorosityFloat;
                output.anyHorizonMutated = true;
            }
            if (nextCementationFloat != initialCementationFloat) {
                layer.cementationFraction[columnIndex] = nextCementationFloat;
                output.anyHorizonMutated = true;
            }
            if (fluidOrSoluteChanged) {
                layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
                layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
                layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
                layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
                output.anyHorizonMutated = true;
            }
        }
    }

    output.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter = risingPoreFluidPerArea;
    output.expelledCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = risingCarbonateSoluteMass;
    output.expelledSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = risingSilicaIronSoluteMass;
    output.expelledHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = risingHaliteSoluteMass;
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
