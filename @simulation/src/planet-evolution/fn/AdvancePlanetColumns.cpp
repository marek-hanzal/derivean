// Cohesive planet-columns coupled time-step orchestrator (1,118 lines): sub-cycles coarse steps into <= 5 Myr
// coupled intervals, resolves fluid-lid solidification transitions at exact bolide arrival seconds so early impacts
// sample their physical target phase, advances whole-mantle convection, unified visco-plastic plate tectonics,
// atmosphere/volatile equilibrium, aeolian transport, RK2 impact-catalog advection & relaxation, deferred thermal
// parity synchronization, and viscoelastic flexure with per-subinterval balance closure.
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::planetEvolution {
namespace {

constexpr double thinLithosphereSubwindowThresholdSeconds = 1.0e3 * chronology::secondsPerJulianYear;
constexpr std::int64_t activeFluidLidScanWindowWholeSeconds = 100LL * chronology::secondsPerJulianYear;
constexpr double initialThinLithosphereSubwindowSeconds = 2.0e3 * chronology::secondsPerJulianYear;
constexpr double thinLithosphereSubwindowGrowthRatio = 1.5;
constexpr double zeroCompetenceHighMeltThreshold = 0.75;
constexpr double zeroCompetenceSafetyMeltThreshold = 0.55;
constexpr double hotSilicateRockRainTemperatureThresholdKelvin = 2000.0;
constexpr double hotSilicateRockRainPressureThresholdPascals = 100.0;

struct CrustCoolingTimescales {
    double crustAndMantleLockUpSeconds = chronology::secondsPerJulianYear;
    double silicateRadiativeQuenchSeconds = 60.0;
    double meanSurfaceTemperatureKelvin = 1400.0;
};

// Estimates the physical radiative cooling timescales [s] from current planetary surface/mantle state:
// 1. crustAndMantleLockUpSeconds: time across the next Delta-phi ~ 0.15 solidification step including coupled
//    upper-mantle enthalpy + latent heat while convecting above 3 GPa lock-up. Automatically tightens to < 1 yr during
//    fast vacuum crust quench (preventing P1-T9 overshoot past phi = 0.438) and widens to ~1..10 kyr under thick steam.
// 2. silicateRadiativeQuenchSeconds: time to cool the radiating basalt crust by Delta T = 20 K at current mean surface
//    temperature and atmospheric greenhouse blanketing, clamped to [60 s, 1000 yr].
[[nodiscard]] CrustCoolingTimescales estimateCrustCoolingTimescales(
    const planetColumns::PlanetColumns& columns) noexcept {
    CrustCoolingTimescales timescales{};
    const std::uint32_t count = columns.columnCount();
    if (count == 0U || !columns.grid) {
        return timescales;
    }
    const auto& grid = *columns.grid;
    double weightedTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedSolidAngle = 0.0;
    double minimumCrustMassPerArea = 1.0e30;
    double minimumMantleMassPerArea = 1.0e30;
    for (std::uint32_t index = 0U; index < count; ++index) {
        const double solidAngle = grid.cellSolidAnglesSteradians[index];
        weightedTemperature += solidAngle * columns.surfaceTemperatureKelvin[index];
        weightedMantleTemperature += solidAngle * columns.mantleTemperatureKelvin[index];
        weightedSolidAngle += solidAngle;
        const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
        const double crustMassPerArea = (columns.basaltMassKilograms[index] + columns.felsicMassKilograms[index] +
                                         columns.surfaceIronMassKilograms[index]) /
                                        area;
        const double mantleMassPerArea = columns.mantleMassKilograms[index] / area;
        minimumCrustMassPerArea = std::min(minimumCrustMassPerArea, crustMassPerArea);
        minimumMantleMassPerArea = std::min(minimumMantleMassPerArea, mantleMassPerArea);
    }
    const double meanSurfaceTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedTemperature / weightedSolidAngle, 200.0) : 1400.0;
    const double meanMantleTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedMantleTemperature / weightedSolidAngle, 1400.0) : 1900.0;
    const double blanketing = (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0)
                                  ? std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0)
                                  : 1.0;
    constexpr double referenceEmissivity = 0.94;
    constexpr double stefanBoltzmann = 5.670374419e-8;
    const double temperatureFourth =
        meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature;
    const double radiativeFluxWattsPerSquareMeter =
        std::max((referenceEmissivity * stefanBoltzmann * temperatureFourth) / blanketing, 100.0);
    const double effectiveMinimumCrustMassPerArea = std::max(minimumCrustMassPerArea, 1.0e5);
    const double crustBandEnthalpyPerSquareMeter =
        effectiveMinimumCrustMassPerArea * (0.15 * planetColumns::basaltLatentHeatOfFusionJoulesPerKilogram +
                                            30.0 * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin);
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(meanMantleTemperature);
    const double mantleMobility =
        0.5 * (1.0 + std::erf((mantleLiquidFraction - planetColumns::crustMeltPercolationThreshold) / 0.08));
    const double mantleBandEnthalpyPerSquareMeter =
        mantleMobility * std::max(minimumMantleMassPerArea, 1.0e6) *
        (0.05 * mantlePhase.latentHeatJoulesPerKilogram + 25.0 * mantlePhase.specificHeatJoulesPerKilogramKelvin);
    constexpr double silicateQuenchTemperatureDropKelvin = 20.0;
    const double rawSilicateQuenchSeconds =
        (effectiveMinimumCrustMassPerArea * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin *
         silicateQuenchTemperatureDropKelvin) /
        radiativeFluxWattsPerSquareMeter;
    timescales.crustAndMantleLockUpSeconds =
        (crustBandEnthalpyPerSquareMeter + mantleBandEnthalpyPerSquareMeter) / radiativeFluxWattsPerSquareMeter;
    timescales.silicateRadiativeQuenchSeconds =
        std::clamp(rawSilicateQuenchSeconds, 60.0, 1000.0 * chronology::secondsPerJulianYear);
    timescales.meanSurfaceTemperatureKelvin = meanSurfaceTemperature;
    return timescales;
}

struct ZeroCompetenceMoltenStatus {
    bool allZeroCompetence = false;
    bool allDeepMolten = false;
    bool anyHotSilicateSurface = false;
};

// Evaluates whether every column lies safely above Costa percolation solid-crust competence onset (competence == 0.0
// identically for all phi >= 0.44; safety margin phi >= 0.55 guarantees every bolide is a molten splash with zero
// crater or brittle fracture even across a batched magma-ocean cooling window). Scans all columns unconditionally so
// anyHotSilicateSurface is strictly invariant to column ordering.
[[nodiscard]] ZeroCompetenceMoltenStatus inspectZeroCompetenceMagmaOcean(
    const planetColumns::PlanetColumns& columns) noexcept {
    ZeroCompetenceMoltenStatus status{};
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return status;
    }
    status.allZeroCompetence = true;
    status.allDeepMolten = true;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
        if (liquidFraction < zeroCompetenceSafetyMeltThreshold) {
            status.allZeroCompetence = false;
            status.allDeepMolten = false;
        } else if (liquidFraction < zeroCompetenceHighMeltThreshold) {
            status.allDeepMolten = false;
        }
        if (columns.surfaceTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin) {
            status.anyHotSilicateSurface = true;
        }
    }
    return status;
}

[[nodiscard]] bool hasActiveFluidLidSolidification(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (count + 99U) / 100U;
    std::uint32_t fluidLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
            ++fluidLidCount;
            if (fluidLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

[[nodiscard]] bool requiresThinLithosphereSubwindowing(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (count + 99U) / 100U;
    std::uint32_t thinLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold ||
            columns.lithosphereThicknessMeters[columnIndex] < 2000.0) {
            ++thinLidCount;
            if (thinLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

[[nodiscard]] bool eventBeforeExactTime(const crustalImpacts::PhysicalBolideImpactEvent& event,
                                        const time::ExactSeconds& boundary) noexcept {
    if (event.impactWholeSeconds != boundary.wholeSeconds) {
        return event.impactWholeSeconds < boundary.wholeSeconds;
    }
    const double boundaryFraction =
        boundary.fractionalNumerator == 0U
            ? 0.0
            : (static_cast<double>(boundary.fractionalNumerator) / static_cast<double>(boundary.fractionalDenominator));
    return event.impactFractionalSeconds < boundaryFraction;
}

[[nodiscard]] std::span<const crustalImpacts::PhysicalBolideImpactEvent> sliceBolideEventsUpTo(
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> allEvents, std::size_t& cursorInOut,
    const time::ExactSeconds& windowEnd) noexcept {
    const std::size_t beginIndex = cursorInOut;
    while (cursorInOut < allEvents.size() && eventBeforeExactTime(allEvents[cursorInOut], windowEnd)) {
        ++cursorInOut;
    }
    return allEvents.subspan(beginIndex, cursorInOut - beginIndex);
}

void accumulateImpactSummary(columnImpacts::ColumnImpactStepSummary& destination,
                             const columnImpacts::ColumnImpactStepSummary& increment) noexcept {
    destination.incomingBolideCount += increment.incomingBolideCount;
    destination.airburstBolideCount += increment.airburstBolideCount;
    destination.solidCrustImpactCount += increment.solidCrustImpactCount;
    destination.moltenTargetImpactCount += increment.moltenTargetImpactCount;
    destination.resolvedBasinCount += increment.resolvedBasinCount;
    destination.subResolutionCraterCount += increment.subResolutionCraterCount;
    destination.plateCrackingImpactCount += increment.plateCrackingImpactCount;
    destination.newlyFracturedEdgeCount += increment.newlyFracturedEdgeCount;
    destination.incomingMassKilograms += increment.incomingMassKilograms;
    destination.accretedCoreMassKilograms += increment.accretedCoreMassKilograms;
    destination.accretedIronMassKilograms += increment.accretedIronMassKilograms;
    destination.accretedSilicateMassKilograms += increment.accretedSilicateMassKilograms;
    destination.accretedVolatileMassKilograms += increment.accretedVolatileMassKilograms;
    destination.escapedMassKilograms += increment.escapedMassKilograms;
    destination.atmosphericEscapeMassKilograms += increment.atmosphericEscapeMassKilograms;
    destination.deliveredKineticEnergyJoules += increment.deliveredKineticEnergyJoules;
    destination.incomingEnthalpyJoules += increment.incomingEnthalpyJoules;
    destination.atmosphericHeatingEnergyJoules += increment.atmosphericHeatingEnergyJoules;
    destination.shockThermalEnergyJoules += increment.shockThermalEnergyJoules;
    destination.impactMeltVolumeCubicMeters += increment.impactMeltVolumeCubicMeters;
    destination.seismicRadiatedEnergyJoules += increment.seismicRadiatedEnergyJoules;
    destination.ejectaAndExcavationEnergyJoules += increment.ejectaAndExcavationEnergyJoules;
    destination.escapedEjectaKineticEnergyJoules += increment.escapedEjectaKineticEnergyJoules;
    destination.atmosphericEscapeKineticEnergyJoules += increment.atmosphericEscapeKineticEnergyJoules;
    destination.excavatedCrustMassKilograms += increment.excavatedCrustMassKilograms;
    destination.maximumCraterDiameterMeters =
        std::max(destination.maximumCraterDiameterMeters, increment.maximumCraterDiameterMeters);
    destination.maximumCraterExcavationDepthMeters =
        std::max(destination.maximumCraterExcavationDepthMeters, increment.maximumCraterExcavationDepthMeters);
    destination.incomingLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.incomingLinearMomentumKilogramMetersPerSecond,
                         increment.incomingLinearMomentumKilogramMetersPerSecond);
    destination.deliveredLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.deliveredLinearMomentumKilogramMetersPerSecond,
                         increment.deliveredLinearMomentumKilogramMetersPerSecond);
    destination.escapedLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.escapedLinearMomentumKilogramMetersPerSecond,
                         increment.escapedLinearMomentumKilogramMetersPerSecond);
    destination.escapedLinearMomentumBoundKilogramMetersPerSecond +=
        increment.escapedLinearMomentumBoundKilogramMetersPerSecond;
    destination.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    destination.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    destination.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.escapedAngularMomentumKilogramMetersSquaredPerSecond);
}

void accumulateAtmosphereSummary(columnAtmosphere::ColumnAtmosphereStepSummary& destination,
                                 const columnAtmosphere::ColumnAtmosphereStepSummary& increment) noexcept {
    destination.magmaOceanDegassedWaterMassKilograms += increment.magmaOceanDegassedWaterMassKilograms;
    destination.magmaOceanDegassedCarbonDioxideMassKilograms += increment.magmaOceanDegassedCarbonDioxideMassKilograms;
    destination.magmaOceanDegassedNitrogenMassKilograms += increment.magmaOceanDegassedNitrogenMassKilograms;
    destination.volcanicOutgassedWaterMassKilograms += increment.volcanicOutgassedWaterMassKilograms;
    destination.volcanicOutgassedCarbonDioxideMassKilograms += increment.volcanicOutgassedCarbonDioxideMassKilograms;
    destination.volcanicOutgassedNitrogenMassKilograms += increment.volcanicOutgassedNitrogenMassKilograms;
    destination.weatheredCarbonDioxideMassKilograms += increment.weatheredCarbonDioxideMassKilograms;
    destination.subductedCarbonateRecycledMassKilograms += increment.subductedCarbonateRecycledMassKilograms;
    destination.thermallyDecarbonatedMassKilograms += increment.thermallyDecarbonatedMassKilograms;
    destination.condensedWaterMassChangeKilograms += increment.condensedWaterMassChangeKilograms;
    destination.condensedSilicateRainMassKilograms += increment.condensedSilicateRainMassKilograms;
    destination.vaporizedSilicateMassKilograms += increment.vaporizedSilicateMassKilograms;
    destination.spaceEscapedMassKilograms += increment.spaceEscapedMassKilograms;
}

void accumulateAeolianSummary(columnAeolian::ColumnAeolianStepSummary& destination,
                              const columnAeolian::ColumnAeolianStepSummary& increment) noexcept {
    destination.surfaceAirDensityKilogramsPerCubicMeter = increment.surfaceAirDensityKilogramsPerCubicMeter;
    destination.optimalGrainDiameterMeters = increment.optimalGrainDiameterMeters;
    destination.saltationThresholdFrictionVelocityMetersPerSecond =
        increment.saltationThresholdFrictionVelocityMetersPerSecond;
    destination.characteristicWindFrictionVelocityMetersPerSecond =
        increment.characteristicWindFrictionVelocityMetersPerSecond;
    destination.saltationMassFluxKilogramsPerMeterSecond = increment.saltationMassFluxKilogramsPerMeterSecond;
    destination.macroTopographicDiffusivitySquareMetersPerSecond =
        increment.macroTopographicDiffusivitySquareMetersPerSecond;
    destination.craterAbrasionDiffusivitySquareMetersPerSecond =
        increment.craterAbrasionDiffusivitySquareMetersPerSecond;
    destination.transportedCrustMassKilograms += increment.transportedCrustMassKilograms;
    destination.transportSubsteps += increment.transportSubsteps;
}

// Determines whether atmospheric phase equilibrium, weathering, or silicate-vapor coupling is physically active on
// this state so completely airless, volatile-free, sub-2000 K runs avoid unnecessary Strang thermal deferral.
[[nodiscard]] bool hasActiveAtmospherePath(const planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return false;
    }
    if (columns.atmosphere.totalAtmosphericGasMassKilograms() > 0.0 ||
        columns.atmosphere.totalPlanetaryVolatileMassKilograms() > 0.0) {
        return true;
    }
    const std::uint32_t count = columns.columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin ||
            columns.crustTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin) {
            return true;
        }
    }
    return false;
}

// Reconciles ImpactCraterCatalog cellSurfaceGenerationId solid/molten parity after deferred post-catalog thermal
// evolution so no solidified cell ends a committed step with an odd/molten generation identifier, and any remelted
// cell clears stale solid crater tracks, burial fluence bounds, per-band mesoscale tracks, and molten-host macro
// craters while advancing cleanly to an odd molten generation.
[[nodiscard]] std::expected<void, std::string> synchronizeSurfaceGenerationParityAfterThermal(
    planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid) {
        return {};
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    auto& catalog = columns.impactCraters;
    if (cellCount == 0U || catalog.cellSurfaceGenerationId.size() != cellCount) {
        return {};
    }
    const bool hasBandFluence = catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount;
    const bool hasBandReferenceFluence =
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount;
    const bool hasBandHistoryTracks = catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    std::array<std::uint8_t, planetColumns::deterministicStackChunkCapacity> stackChunkRemeltedFlags{};
    std::vector<std::uint8_t> heapChunkRemeltedFlags;
    std::uint8_t* chunkRemeltedFlags = stackChunkRemeltedFlags.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkRemeltedFlags.assign(chunkCount, 0U);
        chunkRemeltedFlags = heapChunkRemeltedFlags.data();
    } else {
        std::fill_n(chunkRemeltedFlags, chunkCount, 0U);
    }
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            bool chunkHasRemeltedCell = false;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex);
                const std::uint32_t generation = catalog.cellSurfaceGenerationId[cellIndex];
                if (competence > 0.0) {
                    if ((generation & 1U) != 0U) {
                        catalog.cellSurfaceGenerationId[cellIndex] = generation + 1U;
                    }
                } else if ((generation & 1U) == 0U) {
                    const auto& cellDirection = grid.cellDirections[cellIndex];
                    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                    catalog.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                    catalog.cellImpactBurialFluenceFloor[cellIndex] = 0.0F;
                    catalog.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
                    catalog.cellImpactDegradation[cellIndex] = 0.0F;
                    catalog.cellImpactHistoryTracks[cellIndex] = crustalImpacts::CellImpactHistoryTrack{};
                    if (hasBandFluence) {
                        catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(0.0F);
                    }
                    if (hasBandReferenceFluence) {
                        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = 0.0F;
                    }
                    if (hasBandHistoryTracks) {
                        catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(
                            crustalImpacts::CellImpactHistoryTrack{});
                    }
                    catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
                    catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
                    catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
                    catalog.cellSurfaceGenerationId[cellIndex] = generation + 1U;
                    chunkHasRemeltedCell = true;
                }
            }
            if (chunkHasRemeltedCell) {
                chunkRemeltedFlags[chunkIndex] = 1U;
            }
        });

    bool anyCellRemelted = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkRemeltedFlags[chunkIndex] != 0U) {
            anyCellRemelted = true;
            break;
        }
    }
    if (anyCellRemelted && !catalog.macroCraters.empty()) {
        std::vector<crustalImpacts::ImpactCraterRecord> survivingMacroCraters;
        survivingMacroCraters.reserve(catalog.macroCraters.size());
        bool erasedAnyMacroCrater = false;
        for (std::size_t craterIndex = 0U; craterIndex < catalog.macroCraters.size(); ++craterIndex) {
            const auto& crater = catalog.macroCraters[craterIndex];
            if (crater.hostCellIndex < cellCount &&
                columnImpacts::computeColumnSolidCrustCompetence(columns, crater.hostCellIndex) > 0.0) {
                survivingMacroCraters.push_back(crater);
            } else {
                erasedAnyMacroCrater = true;
            }
        }
        if (erasedAnyMacroCrater) {
            catalog.macroCraters.clear();
            for (const auto& crater : survivingMacroCraters) {
                if (auto appended = catalog.macroCraters.append(crater); !appended) {
                    return std::unexpected("Post-thermal macro crater compaction failed: " + appended.error());
                }
            }
        }
    }
    return {};
}

[[nodiscard]] std::expected<void, std::string> synchronizeAtmosphericPhasesAfterThermal(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& thermalInterval,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    const char* stageLabel) {
    if (!hasActiveAtmospherePath(columns)) {
        return {};
    }
    const columnAtmosphere::VolcanicAtmosphereForcing emptyVolcanicForcing{};
    auto synced = columnAtmosphere::evolveColumnAtmosphere(columns, thermalInterval, emptyVolcanicForcing,
                                                           inputs.cancellation, inputs.workQueue, false);
    if (!synced) {
        return std::unexpected(std::string(stageLabel) + ": " + synced.error());
    }
    accumulateAtmosphereSummary(atmosphereSummaryInOut, *synced);
    return {};
}

[[nodiscard]] std::expected<void, std::string> executeStrangThermalAndBolideWindow(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& windowInterval,
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> windowEvents, const PlanetStepInputs& inputs,
    columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, planetColumns::PlanetColumnBalance& windowBalanceInOut,
    bool verifyWindowBalance) {
    const time::ExactSeconds halfDuration = time::scaleExactSecondsByFraction(windowInterval.durationSeconds, 1U, 2U);
    const time::ExactSeconds midpointTime = windowInterval.beginSeconds + halfDuration;
    const time::ExactSeconds windowEnd = windowInterval.beginSeconds + windowInterval.durationSeconds;

    if (halfDuration > time::ExactSeconds{0}) {
        const time::PhysicalInterval firstThermalHalf{
            .beginSeconds = windowInterval.beginSeconds,
            .durationSeconds = halfDuration,
        };
        if (auto thermalFirst =
                columnThermal::evolveColumnThermal(columns, firstThermalHalf, inputs.cancellation, inputs.workQueue);
            !thermalFirst) {
            return std::unexpected("Column thermal (first half): " + thermalFirst.error());
        }
        // Synchronize magma-ocean exsolution and H2O/silicate phase condensation before bolides arrive so impact
        // erosion acts on the true post-cooling gas column rather than stale steam/silicate vapor.
        if (auto synced = synchronizeAtmosphericPhasesAfterThermal(
                columns, firstThermalHalf, inputs, atmosphereSummaryInOut, "Column atmosphere (thermal midpoint)");
            !synced) {
            return std::unexpected(std::move(synced.error()));
        }
    }

    if (!windowEvents.empty()) {
        columnImpacts::NewlyCreatedMacroCraters windowNewlyCreated{};
        auto impacts = columnImpacts::applyBolideImpactEventsToCandidate(columns, windowEvents, &windowNewlyCreated,
                                                                         inputs.cancellation, inputs.workQueue);
        if (!impacts) {
            return std::unexpected("Column impacts: " + impacts.error());
        }
        accumulateImpactSummary(impactSummaryInOut, *impacts);
        newlyCreatedArrivalTimesInOut.insert(newlyCreatedArrivalTimesInOut.end(),
                                             windowNewlyCreated.arrivalTimesSeconds.begin(),
                                             windowNewlyCreated.arrivalTimesSeconds.end());
    }

    const time::ExactSeconds secondHalfDuration = windowEnd - midpointTime;
    if (secondHalfDuration > time::ExactSeconds{0}) {
        const time::PhysicalInterval secondThermalHalf{
            .beginSeconds = midpointTime,
            .durationSeconds = secondHalfDuration,
        };
        if (auto thermalSecond =
                columnThermal::evolveColumnThermal(columns, secondThermalHalf, inputs.cancellation, inputs.workQueue);
            !thermalSecond) {
            return std::unexpected("Column thermal (second half): " + thermalSecond.error());
        }
        if (auto synced = synchronizeAtmosphericPhasesAfterThermal(
                columns, secondThermalHalf, inputs, atmosphereSummaryInOut, "Column atmosphere (window end)");
            !synced) {
            return std::unexpected(std::move(synced.error()));
        }
    }

    if (verifyWindowBalance) {
        planetColumns::PlanetColumnBalance windowEndBalance{};
        if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(windowBalanceInOut, columns,
                                                                             inputs.workQueue, &windowEndBalance);
            !verified) {
            return std::unexpected(std::move(verified.error()));
        }
        windowBalanceInOut = windowEndBalance;
    }
    return {};
}

} // namespace

std::expected<PlanetStepResult, std::string> advancePlanetColumns(const planetColumns::PlanetColumns& committedColumns,
                                                                  const time::PhysicalInterval& interval,
                                                                  const PlanetStepInputs& inputs) {
    if (interval.durationSeconds <= time::ExactSeconds{0}) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (committedColumns.revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet revision exhausted");
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    planetColumns::PlanetColumnBalance committedBalance{};
    if (inputs.precomputedCommittedBalance != nullptr) {
        if (auto valid = planetColumns::validatePlanetColumnsState(committedColumns, inputs.workQueue); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
        committedBalance = *inputs.precomputedCommittedBalance;
    } else {
        auto validatedCommitted =
            planetColumns::validateAndComputePlanetColumnBalance(committedColumns, inputs.workQueue);
        if (!validatedCommitted) {
            return std::unexpected(std::move(validatedCommitted.error()));
        }
        committedBalance = *validatedCommitted;
    }
    planetColumns::PlanetColumnBalance substepStartBalance = committedBalance;

    PlanetStepResult result{};
    result.columns = committedColumns;

    // Automatically sub-cycle coarse intervals (> 5 Myr, or > 1 Myr during initial magma-ocean quench & rapid Hadean
    // CO2 drawdown when P_CO2 > 2 bar) adaptively as planetary state evolves so live gameplay (1 Myr/step) executes as
    // a single pass while coarse multi-Myr jumps tighten/relax dynamically across regime transitions.
    constexpr double maximumCoupledPhysicalStepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    constexpr double maximumRapidAtmosphereCoupledStepSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    columnTectonics::ColumnSurfaceResurfacingOutput surfaceResurfacing{};
    columnImpacts::NewlyCreatedMacroCraters newlyCreatedMacroCraters{};
    time::ExactSeconds substepCursor = interval.beginSeconds;
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    std::uint32_t executedSubstepCount = 0U;

    while (substepCursor < intervalEnd) {
        const time::ExactSeconds remainingInterval = intervalEnd - substepCursor;
        const double remainingSeconds = remainingInterval.toDouble();
        const bool atmospherePathActiveAtStart = hasActiveAtmospherePath(result.columns);
        const bool needsRapidAtmosphereSubstep =
            atmospherePathActiveAtStart &&
            (hasActiveFluidLidSolidification(result.columns) || requiresThinLithosphereSubwindowing(result.columns) ||
             result.columns.atmosphere.carbonDioxidePartialPressurePascals > 2.0e5) &&
            remainingSeconds > maximumRapidAtmosphereCoupledStepSeconds;
        const double effectiveMaximumSubstepSeconds =
            needsRapidAtmosphereSubstep ? maximumRapidAtmosphereCoupledStepSeconds : maximumCoupledPhysicalStepSeconds;
        const std::uint32_t remainingSubsteps =
            static_cast<std::uint32_t>(std::max(1.0, std::ceil(remainingSeconds / effectiveMaximumSubstepSeconds)));
        const time::ExactSeconds substepEnd =
            (remainingSubsteps <= 1U)
                ? intervalEnd
                : (substepCursor + time::scaleExactSecondsByFraction(remainingInterval, 1U, remainingSubsteps));
        const time::PhysicalInterval substepInterval{
            .beginSeconds = substepCursor,
            .durationSeconds = substepEnd - substepCursor,
        };
        substepCursor = substepEnd;
        ++executedSubstepCount;

        newlyCreatedMacroCraters.firstNewMacroCraterIndex = result.columns.impactCraters.macroCraters.size();
        newlyCreatedMacroCraters.arrivalTimesSeconds.clear();
        const std::uint32_t previousImpactFracturedEdges = result.impacts.newlyFracturedEdgeCount;

        // Pre-generate the substep's deterministic bolide stream ONCE and slice contiguous arrival spans by cursor.
        const auto substepBolides =
            columnImpacts::generateColumnBolideEventsInInterval(result.columns, substepInterval);
        std::size_t bolideCursor = 0U;

        // Resolve planet-scale fluid-lid solidification transitions at exact bolide arrival seconds so every
        // phase-crossing impact samples its physical molten vs. solidified target competence within <= 1 s, then step
        // thin-lid thickening with geometric windows; once solid at/after midpoint with an active atmosphere, hand the
        // second half to deferredSecondThermalHalf so post-weathering CO2/H2O drawdown equilibrates symmetrically.
        const bool activeFluidLid = hasActiveFluidLidSolidification(result.columns);
        const bool thinLidLongStep =
            requiresThinLithosphereSubwindowing(result.columns) &&
            substepInterval.durationSeconds.toDouble() > thinLithosphereSubwindowThresholdSeconds;
        const bool usedSubwindowedThermalBolidePath =
            (result.columns.parameters.enableBolideBombardment || atmospherePathActiveAtStart) &&
            ((activeFluidLid && substepInterval.durationSeconds > time::ExactSeconds{1}) || thinLidLongStep);
        const time::ExactSeconds substepHalfDuration =
            time::scaleExactSecondsByFraction(substepInterval.durationSeconds, 1U, 2U);
        const time::ExactSeconds substepMidpoint = substepInterval.beginSeconds + substepHalfDuration;
        time::PhysicalInterval deferredSecondThermalHalf{};

        if (usedSubwindowedThermalBolidePath) {
            planetColumns::PlanetColumnBalance windowBalance = substepStartBalance;
            time::ExactSeconds windowCursor = substepInterval.beginSeconds;
            double candidateWindowSeconds = initialThinLithosphereSubwindowSeconds;
            double hotSilicateSynchronizationStepSeconds = 60.0;
            bool hotSilicateSkinTransientSettled = false;
            while (windowCursor < substepEnd) {
                const bool currentlyActiveFluidLid = hasActiveFluidLidSolidification(result.columns);
                const bool currentlyThinLid = requiresThinLithosphereSubwindowing(result.columns);
                if (hasActiveAtmospherePath(result.columns) && windowCursor >= substepMidpoint &&
                    !currentlyActiveFluidLid && !currentlyThinLid) {
                    const auto remainingEvents = sliceBolideEventsUpTo(substepBolides, bolideCursor, substepEnd);
                    if (!remainingEvents.empty()) {
                        columnImpacts::NewlyCreatedMacroCraters tailNewlyCreated{};
                        auto impacts = columnImpacts::applyBolideImpactEventsToCandidate(
                            result.columns, remainingEvents, &tailNewlyCreated, inputs.cancellation, inputs.workQueue);
                        if (!impacts) {
                            return std::unexpected("Column impacts: " + impacts.error());
                        }
                        accumulateImpactSummary(result.impacts, *impacts);
                        newlyCreatedMacroCraters.arrivalTimesSeconds.insert(
                            newlyCreatedMacroCraters.arrivalTimesSeconds.end(),
                            tailNewlyCreated.arrivalTimesSeconds.begin(), tailNewlyCreated.arrivalTimesSeconds.end());
                    }
                    deferredSecondThermalHalf = time::PhysicalInterval{
                        .beginSeconds = windowCursor,
                        .durationSeconds = substepEnd - windowCursor,
                    };
                    break;
                }

                const time::ExactSeconds remaining = substepEnd - windowCursor;
                const ZeroCompetenceMoltenStatus moltenStatus = inspectZeroCompetenceMagmaOcean(result.columns);
                const CrustCoolingTimescales coolingTimescales = estimateCrustCoolingTimescales(result.columns);
                const double crustBandCoolingSeconds = coolingTimescales.crustAndMantleLockUpSeconds;
                const bool fastPhaseCrossing = crustBandCoolingSeconds < (50.0 * chronology::secondsPerJulianYear);
                if (currentlyActiveFluidLid && !moltenStatus.allZeroCompetence && fastPhaseCrossing &&
                    remaining > time::ExactSeconds{1}) {
                    const time::ExactSeconds scanLimit{activeFluidLidScanWindowWholeSeconds};
                    const time::ExactSeconds scanDuration = remaining < scanLimit ? remaining : scanLimit;
                    const time::ExactSeconds scanEnd = windowCursor + scanDuration;
                    // Phase-crossing solidification band: advance thermal+atmosphere directly to each bolide's exact
                    // arrival second (1 fused advance per inter-bolide gap instead of 3 thermal + 3 atm + 1 balance),
                    // apply all bolides arriving within [arrival, arrival + 1 s), and verify balance at scanEnd.
                    while (bolideCursor < substepBolides.size() &&
                           eventBeforeExactTime(substepBolides[bolideCursor], scanEnd)) {
                        const std::int64_t arrivalWhole = substepBolides[bolideCursor].impactWholeSeconds;
                        const time::ExactSeconds arrivalTime{arrivalWhole};
                        if (arrivalTime > windowCursor) {
                            const time::PhysicalInterval preImpactThermal{
                                .beginSeconds = windowCursor,
                                .durationSeconds = arrivalTime - windowCursor,
                            };
                            if (auto thermal = columnThermal::evolveColumnThermal(
                                    result.columns, preImpactThermal, inputs.cancellation, inputs.workQueue);
                                !thermal) {
                                return std::unexpected("Column thermal: " + thermal.error());
                            }
                            if (auto synced = synchronizeAtmosphericPhasesAfterThermal(
                                    result.columns, preImpactThermal, inputs, result.atmosphere,
                                    "Column atmosphere (pre-impact phase sync)");
                                !synced) {
                                return std::unexpected(std::move(synced.error()));
                            }
                            windowCursor = arrivalTime;
                        }
                        const time::ExactSeconds oneSecondEnd = arrivalTime + time::ExactSeconds{1};
                        const time::ExactSeconds impactBatchEnd = oneSecondEnd < scanEnd ? oneSecondEnd : scanEnd;
                        const auto arrivalBatch = sliceBolideEventsUpTo(substepBolides, bolideCursor, impactBatchEnd);
                        if (!arrivalBatch.empty()) {
                            columnImpacts::NewlyCreatedMacroCraters batchNewlyCreated{};
                            auto impacts = columnImpacts::applyBolideImpactEventsToCandidate(
                                result.columns, arrivalBatch, &batchNewlyCreated, inputs.cancellation,
                                inputs.workQueue);
                            if (!impacts) {
                                return std::unexpected("Column impacts: " + impacts.error());
                            }
                            accumulateImpactSummary(result.impacts, *impacts);
                            newlyCreatedMacroCraters.arrivalTimesSeconds.insert(
                                newlyCreatedMacroCraters.arrivalTimesSeconds.end(),
                                batchNewlyCreated.arrivalTimesSeconds.begin(),
                                batchNewlyCreated.arrivalTimesSeconds.end());
                        }
                    }
                    if (windowCursor < scanEnd) {
                        const time::PhysicalInterval tailThermal{
                            .beginSeconds = windowCursor,
                            .durationSeconds = scanEnd - windowCursor,
                        };
                        if (auto thermal = columnThermal::evolveColumnThermal(result.columns, tailThermal,
                                                                              inputs.cancellation, inputs.workQueue);
                            !thermal) {
                            return std::unexpected("Column thermal: " + thermal.error());
                        }
                        if (auto synced = synchronizeAtmosphericPhasesAfterThermal(
                                result.columns, tailThermal, inputs, result.atmosphere,
                                "Column atmosphere (tail phase sync)");
                            !synced) {
                            return std::unexpected(std::move(synced.error()));
                        }
                        windowCursor = scanEnd;
                    }
                    planetColumns::PlanetColumnBalance windowEndBalance{};
                    if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(
                            windowBalance, result.columns, inputs.workQueue, &windowEndBalance);
                        !verified) {
                        return std::unexpected(std::move(verified.error()));
                    }
                    windowBalance = windowEndBalance;
                    continue;
                }

                time::ExactSeconds windowDuration = remaining;
                const bool activeHotSilicateVaporSynchronization =
                    result.columns.parameters.enableAtmosphere &&
                    result.columns.atmosphere.silicateVaporPartialPressurePascals >
                        hotSilicateRockRainPressureThresholdPascals &&
                    moltenStatus.anyHotSilicateSurface;
                const double previousSurfaceTemperatureKelvin = coolingTimescales.meanSurfaceTemperatureKelvin;
                const double previousSilicatePressurePascals =
                    result.columns.atmosphere.silicateVaporPartialPressurePascals;
                if (activeHotSilicateVaporSynchronization &&
                    (!hotSilicateSkinTransientSettled || coolingTimescales.silicateRadiativeQuenchSeconds <= 60.0)) {
                    // Resolve rapid initial silicate-vapor radiative skin equilibration forward from 60 s (or hold 60 s
                    // only when the physical 20 K radiative crust quench timescale is <= 60 s) without decaying by a
                    // remaining-time fraction at substep tails.
                    const double targetSynchronizationSeconds =
                        coolingTimescales.silicateRadiativeQuenchSeconds <= 60.0
                            ? 60.0
                            : std::min(hotSilicateSynchronizationStepSeconds,
                                       coolingTimescales.silicateRadiativeQuenchSeconds);
                    const time::ExactSeconds synchronizationLimit{std::max<std::int64_t>(
                        1, static_cast<std::int64_t>(std::llround(targetSynchronizationSeconds)))};
                    windowDuration = synchronizationLimit < remaining ? synchronizationLimit : remaining;
                } else if (moltenStatus.allZeroCompetence) {
                    // Scale molten batch window to the physical radiative crust-cooling timescale so fast vacuum
                    // quenches never overshoot phi = 0.55 -> 0.438 before midpoint bolides arrive (P1-T9), while
                    // thick steam blankets step cleanly in 200..5000 yr intervals (tighter 1000 yr cap only when
                    // silicate rock vapor is dynamically active at P_SiO > 100 Pa).
                    const double safetyScale =
                        moltenStatus.allDeepMolten ? (activeHotSilicateVaporSynchronization ? 1.5 : 4.0) : 0.35;
                    const double minimumMoltenSeconds =
                        moltenStatus.allDeepMolten
                            ? (activeHotSilicateVaporSynchronization ? 60.0 : (5.0 * chronology::secondsPerJulianYear))
                            : (0.25 * chronology::secondsPerJulianYear);
                    const double maximumMoltenSeconds =
                        moltenStatus.allDeepMolten ? ((activeHotSilicateVaporSynchronization ? 1000.0 : 25000.0) *
                                                      chronology::secondsPerJulianYear)
                                                   : (2500.0 * chronology::secondsPerJulianYear);
                    const double targetMoltenSeconds =
                        std::clamp(safetyScale * crustBandCoolingSeconds, minimumMoltenSeconds, maximumMoltenSeconds);
                    const time::ExactSeconds batchLimit{
                        std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(targetMoltenSeconds)))};
                    windowDuration = batchLimit < remaining ? batchLimit : remaining;
                } else if (currentlyActiveFluidLid) {
                    // Slow greenhouse-blanketed phase crossing (|dphi/dt| << 0.01/kyr): step in adaptive Strang
                    // windows keeping competence shift small without per-bolide 1 s resynchronization.
                    const double slowCrossingSeconds =
                        std::clamp(0.25 * crustBandCoolingSeconds, 50.0 * chronology::secondsPerJulianYear,
                                   2500.0 * chronology::secondsPerJulianYear);
                    const double effectiveCrossingSeconds =
                        activeHotSilicateVaporSynchronization
                            ? std::min(slowCrossingSeconds, coolingTimescales.silicateRadiativeQuenchSeconds)
                            : slowCrossingSeconds;
                    const time::ExactSeconds crossingLimit{
                        std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(effectiveCrossingSeconds)))};
                    windowDuration = crossingLimit < remaining ? crossingLimit : remaining;
                } else if (activeHotSilicateVaporSynchronization) {
                    const time::ExactSeconds synchronizationLimit{std::max<std::int64_t>(
                        1, static_cast<std::int64_t>(std::llround(coolingTimescales.silicateRadiativeQuenchSeconds)))};
                    windowDuration = synchronizationLimit < remaining ? synchronizationLimit : remaining;
                } else if (currentlyThinLid && remaining.toDouble() > candidateWindowSeconds * 1.5) {
                    const auto candidateExact = time::ExactSeconds{
                        std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(candidateWindowSeconds)))};
                    windowDuration = candidateExact < remaining ? candidateExact : remaining;
                    candidateWindowSeconds *= thinLithosphereSubwindowGrowthRatio;
                }
                // Land cleanly on substepMidpoint once solid so atmospheric weathering gets the trailing thermal half.
                if (hasActiveAtmospherePath(result.columns) && !currentlyActiveFluidLid &&
                    windowCursor < substepMidpoint && (windowCursor + windowDuration) > substepMidpoint) {
                    windowDuration = substepMidpoint - windowCursor;
                }
                const time::PhysicalInterval windowInterval{
                    .beginSeconds = windowCursor,
                    .durationSeconds = windowDuration,
                };
                windowCursor = windowCursor + windowDuration;
                const auto windowEvents = sliceBolideEventsUpTo(substepBolides, bolideCursor, windowCursor);
                if (auto evolvedWindow = executeStrangThermalAndBolideWindow(
                        result.columns, windowInterval, windowEvents, inputs, result.impacts, result.atmosphere,
                        newlyCreatedMacroCraters.arrivalTimesSeconds, windowBalance, true);
                    !evolvedWindow) {
                    return std::unexpected(std::move(evolvedWindow.error()));
                }
                if (!windowEvents.empty()) {
                    hotSilicateSkinTransientSettled = false;
                    hotSilicateSynchronizationStepSeconds = 60.0;
                } else if (activeHotSilicateVaporSynchronization && !hotSilicateSkinTransientSettled) {
                    const CrustCoolingTimescales postWindowTimescales = estimateCrustCoolingTimescales(result.columns);
                    const double surfaceTemperatureShiftKelvin =
                        std::abs(postWindowTimescales.meanSurfaceTemperatureKelvin - previousSurfaceTemperatureKelvin);
                    const double silicatePressureShiftPascals =
                        std::abs(result.columns.atmosphere.silicateVaporPartialPressurePascals -
                                 previousSilicatePressurePascals);
                    const bool silicatePressureSettled =
                        silicatePressureShiftPascals <=
                        0.01 * std::max(previousSilicatePressurePascals, hotSilicateRockRainPressureThresholdPascals);
                    if (surfaceTemperatureShiftKelvin < 1.0 && silicatePressureSettled) {
                        hotSilicateSkinTransientSettled = true;
                    } else {
                        hotSilicateSynchronizationStepSeconds =
                            std::min(hotSilicateSynchronizationStepSeconds * 1.5,
                                     postWindowTimescales.silicateRadiativeQuenchSeconds);
                    }
                }
            }
        } else {
            if (substepHalfDuration > time::ExactSeconds{0}) {
                const time::PhysicalInterval firstThermalHalf{
                    .beginSeconds = substepInterval.beginSeconds,
                    .durationSeconds = substepHalfDuration,
                };
                if (auto thermalFirst = columnThermal::evolveColumnThermal(result.columns, firstThermalHalf,
                                                                           inputs.cancellation, inputs.workQueue);
                    !thermalFirst) {
                    return std::unexpected("Column thermal (first half): " + thermalFirst.error());
                }
                if (auto synced = synchronizeAtmosphericPhasesAfterThermal(result.columns, firstThermalHalf, inputs,
                                                                           result.atmosphere,
                                                                           "Column atmosphere (thermal midpoint)");
                    !synced) {
                    return std::unexpected(std::move(synced.error()));
                }
            }
            if (!substepBolides.empty()) {
                columnImpacts::NewlyCreatedMacroCraters substepNewlyCreated{};
                auto impacts = columnImpacts::applyBolideImpactEventsToCandidate(
                    result.columns, substepBolides, &substepNewlyCreated, inputs.cancellation, inputs.workQueue);
                if (!impacts) {
                    return std::unexpected("Column impacts: " + impacts.error());
                }
                accumulateImpactSummary(result.impacts, *impacts);
                newlyCreatedMacroCraters.arrivalTimesSeconds.insert(newlyCreatedMacroCraters.arrivalTimesSeconds.end(),
                                                                    substepNewlyCreated.arrivalTimesSeconds.begin(),
                                                                    substepNewlyCreated.arrivalTimesSeconds.end());
            }
            const time::PhysicalInterval secondHalfInterval{
                .beginSeconds = substepMidpoint,
                .durationSeconds = substepEnd - substepMidpoint,
            };
            if (hasActiveAtmospherePath(result.columns)) {
                deferredSecondThermalHalf = secondHalfInterval;
            } else if (secondHalfInterval.durationSeconds > time::ExactSeconds{0}) {
                // Airless control runs complete the second thermal half immediately (exact pre-A1 operator order).
                if (auto thermalSecond = columnThermal::evolveColumnThermal(result.columns, secondHalfInterval,
                                                                            inputs.cancellation, inputs.workQueue);
                    !thermalSecond) {
                    return std::unexpected("Column thermal (second half): " + thermalSecond.error());
                }
            }
        }
        const std::uint32_t substepImpactFracturedEdges =
            result.impacts.newlyFracturedEdgeCount - previousImpactFracturedEdges;

        // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and
        // conservative horizontal mantle heat transport.
        auto mantle =
            columnMantle::evolveColumnMantle(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!mantle) {
            return std::unexpected("Column mantle: " + mantle.error());
        }
        result.mantle.helmholtzIterations += mantle->helmholtzIterations;
        result.mantle.advectionSubsteps += mantle->advectionSubsteps;
        result.mantle.maximumMantleVelocityMetersPerSecond =
            std::max(result.mantle.maximumMantleVelocityMetersPerSecond, mantle->maximumMantleVelocityMetersPerSecond);
        result.mantle.maximumBasalTractionPascals =
            std::max(result.mantle.maximumBasalTractionPascals, mantle->maximumBasalTractionPascals);

        // Refresh derived isostatic thicknesses and elevation before unified visco-plastic plate evolution.
        planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);

        // Engine 3 (Unified Visco-Plastic Plate Tectonics): self-consistent Picard visco-plastic plate velocity,
        // advected strain-weakening plate-boundary damage, conservative crustal transport, ridge basalt emplacement,
        // subduction recycling + arc felsic differentiation, and physical surface resurfacing output.
        auto tectonics = columnTectonics::evolveColumnTectonics(result.columns, substepInterval, inputs.cancellation,
                                                                inputs.workQueue, &surfaceResurfacing);
        if (!tectonics) {
            return std::unexpected("Column tectonics: " + tectonics.error());
        }
        result.tectonics.velocitySolverIterations += tectonics->velocitySolverIterations;
        result.tectonics.advectionSubsteps += tectonics->advectionSubsteps;
        result.tectonics.maximumPlateSpeedMetersPerSecond =
            std::max(result.tectonics.maximumPlateSpeedMetersPerSecond, tectonics->maximumPlateSpeedMetersPerSecond);
        result.tectonics.maximumSlabPullLoadKilogramsPerSquareMeter =
            std::max(result.tectonics.maximumSlabPullLoadKilogramsPerSquareMeter,
                     tectonics->maximumSlabPullLoadKilogramsPerSquareMeter);
        result.tectonics.ridgeBasaltEmplacedKilograms += tectonics->ridgeBasaltEmplacedKilograms;
        result.tectonics.decompressionMeltEmplacedKilograms += tectonics->decompressionMeltEmplacedKilograms;
        result.tectonics.subductedBasaltRecycledKilograms += tectonics->subductedBasaltRecycledKilograms;
        result.tectonics.arcFelsicProducedKilograms += tectonics->arcFelsicProducedKilograms;
        result.tectonics.archeanTtgFelsicProducedKilograms += tectonics->archeanTtgFelsicProducedKilograms;
        result.tectonics.newlyFracturedEdgeCount += tectonics->newlyFracturedEdgeCount;
        result.tectonics.activeDamagedEdgeCount = tectonics->activeDamagedEdgeCount;
        result.tectonics.maximumTectonicStressPascals =
            std::max(result.tectonics.maximumTectonicStressPascals, tectonics->maximumTectonicStressPascals);
        result.tectonics.maximumTensileStressPascals =
            std::max(result.tectonics.maximumTensileStressPascals, tectonics->maximumTensileStressPascals);
        result.tectonics.maximumEdgeDamage = std::max(result.tectonics.maximumEdgeDamage, tectonics->maximumEdgeDamage);
        result.tectonics.maximumStrainRatePerSecond =
            std::max(result.tectonics.maximumStrainRatePerSecond, tectonics->maximumStrainRatePerSecond);

        result.fracture.newlyFracturedEdgeCount += tectonics->newlyFracturedEdgeCount + substepImpactFracturedEdges;
        result.fracture.activeDamagedEdgeCount = tectonics->activeDamagedEdgeCount;
        result.fracture.maximumTensileStressPascals =
            std::max(result.fracture.maximumTensileStressPascals, tectonics->maximumTensileStressPascals);
        result.fracture.maximumEdgeDamage = std::max(result.fracture.maximumEdgeDamage, tectonics->maximumEdgeDamage);
        result.fracture.maximumStrainRatePerSecond =
            std::max(result.fracture.maximumStrainRatePerSecond, tectonics->maximumStrainRatePerSecond);

        // Engine 4 (Coupled Volatile & Atmosphere Evolution): run right after tectonics so magma-ocean exsolution,
        // volcanic outgassing, subduction carbonate recycling, weathering, H2O/silicate condensation, and space escape
        // refresh surfacePressurePascals, surface density, scaleHeightMeters, and condensedSurfaceWaterMassKilograms
        // BEFORE aeolian wind transport and impact-catalog atmospheric screening/relaxation read them.
        if (hasActiveAtmospherePath(result.columns)) {
            const columnAtmosphere::VolcanicAtmosphereForcing volcanicForcing{
                .ridgeBasaltEmplacedKilograms = tectonics->ridgeBasaltEmplacedKilograms,
                .decompressionMeltEmplacedKilograms = tectonics->decompressionMeltEmplacedKilograms,
                .arcFelsicProducedKilograms = tectonics->arcFelsicProducedKilograms,
                .subductedBasaltRecycledKilograms = tectonics->subductedBasaltRecycledKilograms,
            };
            auto atmosphereStep = columnAtmosphere::evolveColumnAtmosphere(
                result.columns, substepInterval, volcanicForcing, inputs.cancellation, inputs.workQueue);
            if (!atmosphereStep) {
                return std::unexpected("Column atmosphere: " + atmosphereStep.error());
            }
            accumulateAtmosphereSummary(result.atmosphere, *atmosphereStep);
            planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        }

        // Engine 3b (Slice A2): Physical aeolian wind transport & eolian crater abrasion reading the fresh post-
        // atmosphere surface pressure, air density, albedo, ocean water state, and refreshed isostatic elevation
        // (exact zero-cost vacuum invariance when enableAtmosphere == false or surfacePressurePascals == 0).
        double substepAeolianCraterDiffusivity = 0.0;
        double substepAeolianTransportedMassKilograms = 0.0;
        if (result.columns.parameters.enableAtmosphere && result.columns.atmosphere.surfacePressurePascals > 0.0) {
            auto aeolian = columnAeolian::evolveColumnAeolian(result.columns, substepInterval, inputs.cancellation,
                                                              inputs.workQueue);
            if (!aeolian) {
                return std::unexpected("Column aeolian: " + aeolian.error());
            }
            accumulateAeolianSummary(result.aeolian, *aeolian);
            substepAeolianCraterDiffusivity = aeolian->craterAbrasionDiffusivitySquareMetersPerSecond;
            substepAeolianTransportedMassKilograms = aeolian->transportedCrustMassKilograms;
        } else {
            accumulateAeolianSummary(result.aeolian, columnAeolian::ColumnAeolianStepSummary{});
        }

        // Post-tectonics RK2 semi-Lagrangian impact catalog advection, dt-independent resurfacing survival, volcanic
        // burial, and causal macro-crater relaxation using fresh post-atmosphere screening & aeolian crater abrasion.
        const columnImpacts::ColumnImpactSurfaceResurfacing impactResurfacing{
            .cellStepResurfacingFraction = surfaceResurfacing.cellStepResurfacingFraction,
            .cellStepEruptiveBurialMeters = surfaceResurfacing.cellStepEruptiveBurialMeters,
            .aeolianCraterDiffusivitySquareMetersPerSecond = substepAeolianCraterDiffusivity,
        };
        if (auto catalogEvolved = columnImpacts::advectAndRelaxColumnImpactCatalog(
                result.columns, substepInterval, impactResurfacing, &newlyCreatedMacroCraters, inputs.cancellation,
                inputs.workQueue);
            !catalogEvolved) {
            return std::unexpected("Column impacts catalog: " + catalogEvolved.error());
        }

        // Complete symmetric Strang thermal half-step AFTER atmospheric CO2/H2O/albedo evolution so surface skin
        // temperatures and latent heat release reach exact radiative equilibrium with the end-of-substep atmosphere,
        // then synchronize lightweight H2O/SiO vapor phases and cellSurfaceGenerationId solid/molten parity.
        if (deferredSecondThermalHalf.durationSeconds > time::ExactSeconds{0}) {
            if (auto thermalSecond = columnThermal::evolveColumnThermal(result.columns, deferredSecondThermalHalf,
                                                                        inputs.cancellation, inputs.workQueue);
                !thermalSecond) {
                return std::unexpected("Column thermal (second half): " + thermalSecond.error());
            }
            if (auto synced = synchronizeAtmosphericPhasesAfterThermal(result.columns, deferredSecondThermalHalf,
                                                                       inputs, result.atmosphere,
                                                                       "Column atmosphere (post-thermal phase sync)");
                !synced) {
                return std::unexpected(std::move(synced.error()));
            }
            if (auto paritySynced = synchronizeSurfaceGenerationParityAfterThermal(result.columns, inputs.workQueue);
                !paritySynced) {
                return std::unexpected(std::move(paritySynced.error()));
            }
        } else if (substepAeolianTransportedMassKilograms > 0.0 && hasActiveAtmospherePath(result.columns)) {
            if (auto synced =
                    synchronizeAtmosphericPhasesAfterThermal(result.columns, substepInterval, inputs, result.atmosphere,
                                                             "Column atmosphere (post-aeolian phase sync)");
                !synced) {
                return std::unexpected(std::move(synced.error()));
            }
            if (auto paritySynced = synchronizeSurfaceGenerationParityAfterThermal(result.columns, inputs.workQueue);
                !paritySynced) {
                return std::unexpected(std::move(paritySynced.error()));
            }
        }

        // Recompute final Airy + Pratt isostasy from updated basalt, felsic, surface iron, cratonic keel, and
        // lithosphere columns, then apply spherical elastic lithospheric flexure.
        planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        auto flexure =
            columnFlexure::evolveColumnFlexure(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!flexure) {
            return std::unexpected("Column flexure: " + flexure.error());
        }
        result.flexure.solverIterations += flexure->solverIterations;
        result.flexure.solverRelativeResidual = flexure->solverRelativeResidual;
        result.flexure.maximumEffectiveElasticThicknessMeters = std::max(
            result.flexure.maximumEffectiveElasticThicknessMeters, flexure->maximumEffectiveElasticThicknessMeters);
        result.flexure.minimumFlexuralDeflectionMeters = flexure->minimumFlexuralDeflectionMeters;
        result.flexure.maximumFlexuralDeflectionMeters = flexure->maximumFlexuralDeflectionMeters;

        // Verify each physically distinct sub-interval individually before opposite errors across substeps can cancel.
        if (executedSubstepCount > 1U || substepCursor < intervalEnd) {
            planetColumns::PlanetColumnBalance substepEndBalance{};
            if (auto substepVerified = planetColumns::verifyPlanetColumnStepFromBalance(
                    substepStartBalance, result.columns, inputs.workQueue, &substepEndBalance);
                !substepVerified) {
                return std::unexpected(std::move(substepVerified.error()));
            }
            substepStartBalance = substepEndBalance;
        }
    }
    result.columns.revision = committedColumns.revision + 1U;

    // Enforce exact full-interval constituent mass, bolide KE/momentum partition, and internal energy closure.
    if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(committedBalance, result.columns,
                                                                         inputs.workQueue, &result.balance);
        !verified) {
        return std::unexpected(std::move(verified.error()));
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    if (inputs.historyLedger != nullptr) {
        history::CausalEventBatch batch{};
        const history::HistoryPosition position{
            .runIdentifier = inputs.historyRunIdentifier,
            .publishSequence = inputs.historyPublishSequence,
            .exactTimeSeconds = interval.beginSeconds + interval.durationSeconds,
            .phaseIdentifier = 0U,
            .substepIndex = 0U,
        };
        history::LocalCausalEventEntry commitEntry{};
        commitEntry.record.domainKind = history::HistoryDomainKind::PlanetaryRun;
        commitEntry.record.eventKind = history::HistoryEventKind::IntervalCommit;
        commitEntry.record.position = position;
        commitEntry.record.primaryQuantity = result.balance.meanSurfaceTemperatureKelvin;
        commitEntry.record.secondaryQuantity = result.balance.meanMantleTemperatureKelvin;
        batch.entries.push_back(commitEntry);

        if (result.fracture.newlyFracturedEdgeCount > 0U) {
            history::LocalCausalEventEntry fractureEntry{};
            fractureEntry.record.domainKind = history::HistoryDomainKind::CrustalSurface;
            fractureEntry.record.eventKind = history::HistoryEventKind::FissureFormation;
            fractureEntry.record.position = position;
            fractureEntry.record.primaryQuantity = static_cast<double>(result.fracture.newlyFracturedEdgeCount);
            fractureEntry.record.secondaryQuantity = result.fracture.maximumTensileStressPascals;
            batch.entries.push_back(fractureEntry);
        }
        if (result.tectonics.subductedBasaltRecycledKilograms > 0.0) {
            history::LocalCausalEventEntry subductionEntry{};
            subductionEntry.record.domainKind = history::HistoryDomainKind::CrustalSurface;
            subductionEntry.record.eventKind = history::HistoryEventKind::SubductionTransfer;
            subductionEntry.record.position = position;
            subductionEntry.record.primaryQuantity = result.tectonics.subductedBasaltRecycledKilograms;
            subductionEntry.record.secondaryQuantity = result.tectonics.arcFelsicProducedKilograms;
            batch.entries.push_back(subductionEntry);
        }
        if (result.impacts.incomingBolideCount > 0U) {
            const std::size_t bolideEntryIndex = batch.entries.size();
            history::LocalCausalEventEntry bolideEntry{};
            bolideEntry.record.domainKind = history::HistoryDomainKind::CrustalImpacts;
            bolideEntry.record.eventKind = history::HistoryEventKind::BolideEntry;
            bolideEntry.record.position = position;
            bolideEntry.record.primaryQuantity = static_cast<double>(result.impacts.incomingBolideCount);
            bolideEntry.record.secondaryQuantity = result.impacts.deliveredKineticEnergyJoules;
            batch.entries.push_back(bolideEntry);

            if ((result.impacts.resolvedBasinCount + result.impacts.subResolutionCraterCount) > 0U &&
                result.impacts.maximumCraterDiameterMeters > 0.0) {
                history::LocalCausalEventEntry craterEntry{};
                craterEntry.record.domainKind = history::HistoryDomainKind::CrustalImpacts;
                craterEntry.record.eventKind = history::HistoryEventKind::CraterFormation;
                craterEntry.record.position = position;
                craterEntry.record.primaryQuantity = result.impacts.maximumCraterDiameterMeters;
                craterEntry.record.secondaryQuantity = result.impacts.maximumCraterExcavationDepthMeters;
                craterEntry.localCauseIndex = bolideEntryIndex;
                batch.entries.push_back(craterEntry);
            }
        }
        if (auto recorded = inputs.historyLedger->recordEventBatch(batch, inputs.historyRunIdentifier,
                                                                   inputs.historyPublishSequence);
            !recorded) {
            return std::unexpected("History commit failed: " + recorded.error());
        }
    }

    return result;
}

} // namespace derivean::simulation::planetEvolution
