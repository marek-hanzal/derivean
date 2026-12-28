#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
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

    // Walk bottom-up (Moho 0 -> surface activeUnitCount - 1) so compaction-expelled pore fluid migrates upward through
    // overlying unsaturated pore space before emerging conservatively onto the planetary surface.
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

        // 1. Reactive cementation (Walderhaug 1996 Arrhenius + Steefel & Lasaga 1994 pore-fluid solute acceleration).
        const double cementation = std::clamp(static_cast<double>(unit.cementationFraction), 0.0, 1.0);
        const double reactiveSoluteSum =
            std::clamp(static_cast<double>(unit.dissolvedCarbonateSoluteFraction) +
                           static_cast<double>(unit.dissolvedSilicaAndIronSoluteFraction) +
                           0.5 * static_cast<double>(unit.dissolvedHaliteSaltsSoluteFraction),
                       0.0, 1.0);
        const double soluteActivity = preProperties.poreFluidSaturationFraction * reactiveSoluteSum;
        const double arrheniusExponent =
            std::clamp((-quartzCementationActivationEnergyJoulesPerMole / universalGasConstantJoulesPerMoleKelvin) *
                           ((1.0 / horizonTemperature) - (1.0 / quartzCementationReferenceTemperatureKelvin)),
                       -40.0, 20.0);
        const double cementationRate = quartzCementationReferenceRatePerSecond * std::exp(arrheniusExponent) *
                                       (1.0 + reactiveSoluteCementationAccelerationGain * soluteActivity);
        const double remainingUncemented = std::max(0.0, 1.0 - cementation);
        const double cementationAdvance = remainingUncemented * (1.0 - std::exp(-cementationRate * durationSeconds));
        double updatedCementation = std::clamp(cementation + cementationAdvance, 0.0, 1.0);
        if (cementationAdvance > 0.0 && remainingUncemented > 1.0e-6) {
            const double soluteRetention =
                std::exp(-cementationSoluteDepletionFraction * (cementationAdvance / remainingUncemented));
            unit.dissolvedCarbonateSoluteFraction =
                static_cast<float>(static_cast<double>(unit.dissolvedCarbonateSoluteFraction) * soluteRetention);
            unit.dissolvedSilicaAndIronSoluteFraction =
                static_cast<float>(static_cast<double>(unit.dissolvedSilicaAndIronSoluteFraction) * soluteRetention);
            unit.dissolvedHaliteSaltsSoluteFraction =
                static_cast<float>(static_cast<double>(unit.dissolvedHaliteSaltsSoluteFraction) * soluteRetention);
        }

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

        // 4. Conservative upward pore-fluid migration and dewatering expulsion against compacted pore capacity.
        // Solid grain volume is invariant across cementation, compaction, and clastic->crystalline recrystallization,
        // so recomputing pore capacity directly from preProperties.solidGrainVolumePerAreaMeters is 0-ULP identical.
        const double solidVolume = preProperties.solidGrainVolumePerAreaMeters;
        const double postPorosity = std::clamp(static_cast<double>(unit.porosityFraction), 0.0,
                                               static_cast<double>(maximumStratigraphicPorosityFraction));
        const double postBaseBulkThickness =
            solidVolume > 0.0 ? (solidVolume / std::max(1.0 - postPorosity, 0.05)) : 0.0;
        const double poreCapacity =
            std::max(0.0, postBaseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
        const double currentFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        const double totalAvailableFluid = currentFluid + risingPoreFluidPerArea;
        if (totalAvailableFluid > 0.0) {
            const double existingCarbonateSolute =
                currentFluid * static_cast<double>(unit.dissolvedCarbonateSoluteFraction);
            const double existingSilicaIronSolute =
                currentFluid * static_cast<double>(unit.dissolvedSilicaAndIronSoluteFraction);
            const double existingHaliteSolute =
                currentFluid * static_cast<double>(unit.dissolvedHaliteSaltsSoluteFraction);
            const double mixedCarbonateFraction =
                std::clamp((existingCarbonateSolute + risingCarbonateSoluteMass) / totalAvailableFluid, 0.0, 1.0);
            const double mixedSilicaIronFraction =
                std::clamp((existingSilicaIronSolute + risingSilicaIronSoluteMass) / totalAvailableFluid, 0.0, 1.0);
            const double mixedHaliteFraction =
                std::clamp((existingHaliteSolute + risingHaliteSoluteMass) / totalAvailableFluid, 0.0, 1.0);
            const double retainedFluid = std::min(totalAvailableFluid, poreCapacity);
            const double expelledFluid = std::max(0.0, totalAvailableFluid - retainedFluid);
            unit.poreFluidMassPerAreaKilogramsPerSquareMeter = retainedFluid;
            unit.dissolvedCarbonateSoluteFraction = static_cast<float>(mixedCarbonateFraction);
            unit.dissolvedSilicaAndIronSoluteFraction = static_cast<float>(mixedSilicaIronFraction);
            unit.dissolvedHaliteSaltsSoluteFraction = static_cast<float>(mixedHaliteFraction);
            risingPoreFluidPerArea = expelledFluid;
            risingCarbonateSoluteMass = expelledFluid * mixedCarbonateFraction;
            risingSilicaIronSoluteMass = expelledFluid * mixedSilicaIronFraction;
            risingHaliteSoluteMass = expelledFluid * mixedHaliteFraction;
        } else {
            risingPoreFluidPerArea = 0.0;
            risingCarbonateSoluteMass = 0.0;
            risingSilicaIronSoluteMass = 0.0;
            risingHaliteSoluteMass = 0.0;
        }

        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }

    output.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter = risingPoreFluidPerArea;
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
