// Cohesive planet-columns coupled time-step orchestrator (~667 lines): sub-cycles coarse steps into <= 5 Myr
// coupled intervals, resolves fluid-lid solidification transitions at exact bolide arrival seconds so early impacts
// sample their physical target phase, advances whole-mantle convection, unified visco-plastic plate tectonics, RK2
// impact-catalog advection & relaxation, and viscoelastic flexure with per-subinterval balance closure.
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "chronology/constant/JulianTime.hpp"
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
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>

namespace derivean::simulation::planetEvolution {
namespace {

constexpr double thinLithosphereSubwindowThresholdSeconds = 1.0e3 * chronology::secondsPerJulianYear;
constexpr std::int64_t activeFluidLidScanWindowWholeSeconds = 100LL * chronology::secondsPerJulianYear;
constexpr double initialThinLithosphereSubwindowSeconds = 2.0e3 * chronology::secondsPerJulianYear;
constexpr double thinLithosphereSubwindowGrowthRatio = 1.5;

[[nodiscard]] bool allColumnsDeepMoltenMagmaOcean(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return false;
    }
    constexpr double deepMoltenThresholdKelvin = planetColumns::basaltLiquidusTemperatureKelvin + 140.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceTemperatureKelvin[columnIndex] <= deepMoltenThresholdKelvin ||
            columns.crustTemperatureKelvin[columnIndex] <= deepMoltenThresholdKelvin) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool hasActiveFluidLidSolidification(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return false;
    }
    std::uint32_t fluidLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
            ++fluidLidCount;
        }
    }
    return fluidLidCount * 100U >= count;
}

[[nodiscard]] bool requiresThinLithosphereSubwindowing(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return false;
    }
    std::uint32_t thinLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold ||
            columns.lithosphereThicknessMeters[columnIndex] < 2000.0) {
            ++thinLidCount;
        }
    }
    return thinLidCount * 100U >= count;
}

void accumulateImpactSummary(columnImpacts::ColumnImpactStepSummary& destination,
                             const columnImpacts::ColumnImpactStepSummary& increment) noexcept {
    destination.incomingBolideCount += increment.incomingBolideCount;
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

[[nodiscard]] std::expected<void, std::string> synchronizeAtmosphericPhasesAfterThermal(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& thermalInterval,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    const char* stageLabel) {
    if (!columns.parameters.enableAtmosphere) {
        return {};
    }
    const columnTectonics::ColumnTectonicsStepSummary emptyTectonics{};
    auto synced = columnAtmosphere::evolveColumnAtmosphere(columns, thermalInterval, emptyTectonics,
                                                           inputs.cancellation, inputs.workQueue, false);
    if (!synced) {
        return std::unexpected(std::string(stageLabel) + ": " + synced.error());
    }
    accumulateAtmosphereSummary(atmosphereSummaryInOut, *synced);
    return {};
}

[[nodiscard]] std::expected<void, std::string> executeStrangThermalAndBolideWindow(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& windowInterval, const PlanetStepInputs& inputs,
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

    columnImpacts::NewlyCreatedMacroCraters windowNewlyCreated{};
    auto impacts = columnImpacts::applyIncomingColumnBolidesToCandidate(columns, windowInterval, &windowNewlyCreated,
                                                                        inputs.cancellation, inputs.workQueue);
    if (!impacts) {
        return std::unexpected("Column impacts: " + impacts.error());
    }
    accumulateImpactSummary(impactSummaryInOut, *impacts);
    newlyCreatedArrivalTimesInOut.insert(newlyCreatedArrivalTimesInOut.end(),
                                         windowNewlyCreated.arrivalTimesSeconds.begin(),
                                         windowNewlyCreated.arrivalTimesSeconds.end());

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
    if (auto valid = planetColumns::validatePlanetColumnsState(committedColumns, inputs.workQueue); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    const planetColumns::PlanetColumnBalance committedBalance =
        planetColumns::computePlanetColumnBalance(committedColumns, inputs.workQueue);
    planetColumns::PlanetColumnBalance substepStartBalance = committedBalance;

    PlanetStepResult result{};
    result.columns = committedColumns;

    // Automatically sub-cycle coarse intervals (> 5 Myr, or > 1 Myr during initial magma-ocean quench & rapid Hadean
    // CO2 drawdown when P_CO2 > 2 bar) into coupled sub-intervals so thermal, bombardment, atmosphere, mantle flow,
    // isostasy, brittle fracture, and thin-viscous-sheet plate velocities stay tightly coupled and interval-subdivision
    // convergent while live gameplay (1 Myr/step) executes as a single pass with zero overhead.
    constexpr double maximumCoupledPhysicalStepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    constexpr double maximumRapidAtmosphereCoupledStepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double totalDurationSeconds = interval.durationSeconds.toDouble();
    const bool needsRapidAtmosphereSubstep =
        result.columns.parameters.enableAtmosphere &&
        (hasActiveFluidLidSolidification(result.columns) || requiresThinLithosphereSubwindowing(result.columns) ||
         result.columns.atmosphere.carbonDioxidePartialPressurePascals > 2.0e5) &&
        totalDurationSeconds > maximumRapidAtmosphereCoupledStepSeconds;
    const double effectiveMaximumSubstepSeconds =
        needsRapidAtmosphereSubstep ? maximumRapidAtmosphereCoupledStepSeconds : maximumCoupledPhysicalStepSeconds;
    const std::uint32_t coupledSubstepCount =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(totalDurationSeconds / effectiveMaximumSubstepSeconds)));

    columnTectonics::ColumnSurfaceResurfacingOutput surfaceResurfacing{};
    columnImpacts::NewlyCreatedMacroCraters newlyCreatedMacroCraters{};
    time::ExactSeconds substepCursor = interval.beginSeconds;
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;

    for (std::uint32_t substepIndex = 0U; substepIndex < coupledSubstepCount; ++substepIndex) {
        const time::ExactSeconds substepEnd =
            (substepIndex + 1U == coupledSubstepCount)
                ? intervalEnd
                : (interval.beginSeconds +
                   time::scaleExactSecondsByFraction(interval.durationSeconds, substepIndex + 1U, coupledSubstepCount));
        const time::PhysicalInterval substepInterval{
            .beginSeconds = substepCursor,
            .durationSeconds = substepEnd - substepCursor,
        };
        substepCursor = substepEnd;

        newlyCreatedMacroCraters.firstNewMacroCraterIndex = result.columns.impactCraters.macroCraters.size();
        newlyCreatedMacroCraters.arrivalTimesSeconds.clear();
        const std::uint32_t previousImpactFracturedEdges = result.impacts.newlyFracturedEdgeCount;

        // Resolve planet-scale fluid-lid solidification transitions at exact bolide arrival seconds so every
        // phase-crossing impact samples its physical molten vs. solidified target competence within <= 1 s, then step
        // thin-lid thickening with geometric windows; fully solid planets run true symmetric Strang splitting:
        //   Thermal(dt/2) -> Bolides -> Mantle -> Tectonics -> Atmosphere(dt) -> Thermal(dt/2)
        // so final surface temperatures stay strictly equilibrated with the updated atmospheric CO2/H2O greenhouse.
        const bool activeFluidLid = hasActiveFluidLidSolidification(result.columns);
        const bool thinLidLongStep =
            requiresThinLithosphereSubwindowing(result.columns) &&
            substepInterval.durationSeconds.toDouble() > thinLithosphereSubwindowThresholdSeconds;
        const bool usedSubwindowedThermalBolidePath =
            result.columns.parameters.enableBolideBombardment &&
            ((activeFluidLid && substepInterval.durationSeconds > time::ExactSeconds{1}) || thinLidLongStep);
        time::PhysicalInterval deferredSecondThermalHalf{};
        if (usedSubwindowedThermalBolidePath) {
            planetColumns::PlanetColumnBalance windowBalance = substepStartBalance;
            time::ExactSeconds windowCursor = substepInterval.beginSeconds;
            double candidateWindowSeconds = initialThinLithosphereSubwindowSeconds;
            while (windowCursor < substepEnd) {
                const time::ExactSeconds remaining = substepEnd - windowCursor;
                if (hasActiveFluidLidSolidification(result.columns) &&
                    !allColumnsDeepMoltenMagmaOcean(result.columns) && remaining > time::ExactSeconds{1}) {
                    const time::ExactSeconds scanLimit{activeFluidLidScanWindowWholeSeconds};
                    const time::ExactSeconds scanDuration = remaining < scanLimit ? remaining : scanLimit;
                    const time::ExactSeconds scanEnd = windowCursor + scanDuration;
                    const std::vector<std::int64_t> arrivalSeconds = columnImpacts::listExactBolideArrivalWholeSeconds(
                        result.columns,
                        time::PhysicalInterval{.beginSeconds = windowCursor, .durationSeconds = scanDuration});
                    for (const std::int64_t arrivalWhole : arrivalSeconds) {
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
                        const time::ExactSeconds impactWindowEnd = oneSecondEnd < scanEnd ? oneSecondEnd : scanEnd;
                        if (impactWindowEnd > windowCursor) {
                            const time::PhysicalInterval impactWindow{
                                .beginSeconds = windowCursor,
                                .durationSeconds = impactWindowEnd - windowCursor,
                            };
                            windowCursor = impactWindowEnd;
                            if (auto evolvedWindow = executeStrangThermalAndBolideWindow(
                                    result.columns, impactWindow, inputs, result.impacts, result.atmosphere,
                                    newlyCreatedMacroCraters.arrivalTimesSeconds, windowBalance, true);
                                !evolvedWindow) {
                                return std::unexpected(std::move(evolvedWindow.error()));
                            }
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
                        planetColumns::PlanetColumnBalance windowEndBalance{};
                        if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(
                                windowBalance, result.columns, inputs.workQueue, &windowEndBalance);
                            !verified) {
                            return std::unexpected(std::move(verified.error()));
                        }
                        windowBalance = windowEndBalance;
                    }
                    continue;
                }

                time::ExactSeconds windowDuration = remaining;
                if (allColumnsDeepMoltenMagmaOcean(result.columns)) {
                    constexpr std::int64_t deepMoltenWindowWholeSeconds = 1000LL * chronology::secondsPerJulianYear;
                    const time::ExactSeconds deepLimit{deepMoltenWindowWholeSeconds};
                    windowDuration = deepLimit < remaining ? deepLimit : remaining;
                } else if (requiresThinLithosphereSubwindowing(result.columns) &&
                           remaining.toDouble() > candidateWindowSeconds * 1.5) {
                    const auto candidateExact = time::ExactSeconds{
                        std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(candidateWindowSeconds)))};
                    windowDuration = candidateExact < remaining ? candidateExact : remaining;
                    candidateWindowSeconds *= thinLithosphereSubwindowGrowthRatio;
                }
                const time::PhysicalInterval windowInterval{
                    .beginSeconds = windowCursor,
                    .durationSeconds = windowDuration,
                };
                windowCursor = windowCursor + windowDuration;
                if (auto evolvedWindow = executeStrangThermalAndBolideWindow(
                        result.columns, windowInterval, inputs, result.impacts, result.atmosphere,
                        newlyCreatedMacroCraters.arrivalTimesSeconds, windowBalance, true);
                    !evolvedWindow) {
                    return std::unexpected(std::move(evolvedWindow.error()));
                }
            }
        } else {
            const time::ExactSeconds halfDuration =
                time::scaleExactSecondsByFraction(substepInterval.durationSeconds, 1U, 2U);
            const time::ExactSeconds midpointTime = substepInterval.beginSeconds + halfDuration;
            if (halfDuration > time::ExactSeconds{0}) {
                const time::PhysicalInterval firstThermalHalf{
                    .beginSeconds = substepInterval.beginSeconds,
                    .durationSeconds = halfDuration,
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
            columnImpacts::NewlyCreatedMacroCraters substepNewlyCreated{};
            auto impacts = columnImpacts::applyIncomingColumnBolidesToCandidate(
                result.columns, substepInterval, &substepNewlyCreated, inputs.cancellation, inputs.workQueue);
            if (!impacts) {
                return std::unexpected("Column impacts: " + impacts.error());
            }
            accumulateImpactSummary(result.impacts, *impacts);
            newlyCreatedMacroCraters.arrivalTimesSeconds.insert(newlyCreatedMacroCraters.arrivalTimesSeconds.end(),
                                                                substepNewlyCreated.arrivalTimesSeconds.begin(),
                                                                substepNewlyCreated.arrivalTimesSeconds.end());
            const time::PhysicalInterval secondHalfInterval{
                .beginSeconds = midpointTime,
                .durationSeconds = substepEnd - midpointTime,
            };
            if (result.columns.parameters.enableAtmosphere) {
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

        // Post-tectonics RK2 semi-Lagrangian impact catalog advection, dt-independent resurfacing survival, volcanic
        // burial, and causal macro-crater relaxation.
        const columnImpacts::ColumnImpactSurfaceResurfacing impactResurfacing{
            .cellStepResurfacingFraction = surfaceResurfacing.cellStepResurfacingFraction,
            .cellStepEruptiveBurialMeters = surfaceResurfacing.cellStepEruptiveBurialMeters,
        };
        if (auto catalogEvolved = columnImpacts::advectAndRelaxColumnImpactCatalog(
                result.columns, substepInterval, impactResurfacing, &newlyCreatedMacroCraters, inputs.cancellation,
                inputs.workQueue);
            !catalogEvolved) {
            return std::unexpected("Column impacts catalog: " + catalogEvolved.error());
        }

        // Engine 4 (Coupled Volatile & Atmosphere Evolution): magma-ocean exsolution, volcanic outgassing tied to
        // emplaced basalt/felsic masses, subduction carbonate recycling, seafloor & continental carbonate-silicate
        // weathering, H2O & silicate-vapor condensation with exact latent heat transfer, and XUV/Jeans space escape.
        if (result.columns.parameters.enableAtmosphere) {
            auto atmosphereStep = columnAtmosphere::evolveColumnAtmosphere(result.columns, substepInterval, *tectonics,
                                                                           inputs.cancellation, inputs.workQueue);
            if (!atmosphereStep) {
                return std::unexpected("Column atmosphere: " + atmosphereStep.error());
            }
            accumulateAtmosphereSummary(result.atmosphere, *atmosphereStep);
        }

        // Complete symmetric Strang thermal half-step AFTER atmospheric CO2/H2O/albedo evolution so surface skin
        // temperatures and latent heat release reach exact radiative equilibrium with the end-of-substep atmosphere.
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
        if (coupledSubstepCount > 1U) {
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

            if (result.impacts.solidCrustImpactCount > 0U) {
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
