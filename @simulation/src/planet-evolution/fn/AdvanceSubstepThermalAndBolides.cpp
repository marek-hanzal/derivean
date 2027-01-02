#include "planet-evolution/fn/AdvanceSubstepThermalAndBolides.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "planet-evolution/fn/AdvanceThermalAtmosphereWindow.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::simulation::planetEvolution::detail {
namespace {

[[nodiscard]] time::ExactSeconds selectAdaptiveThermalBolideWindowDuration(
    const time::ExactSeconds& windowCursor, const time::ExactSeconds& substepMidpoint,
    const time::ExactSeconds& remaining, const PlanetCoolingRegimeSummary& regimeSummary,
    bool activeHotSilicateVaporSynchronization, bool hotSilicateSkinTransientSettled,
    double hotSilicateSynchronizationStepSeconds, double& candidateWindowSecondsInOut) noexcept {
    const auto& moltenStatus = regimeSummary.moltenStatus;
    const auto& coolingTimescales = regimeSummary.coolingTimescales;
    const bool currentlyActiveFluidLid = regimeSummary.hasActiveFluidLid;
    const bool currentlyThinLid = regimeSummary.requiresThinLidSubwindowing;
    time::ExactSeconds windowDuration = remaining;
    const double crustBandCoolingSeconds = coolingTimescales.crustAndMantleLockUpSeconds;
    if (activeHotSilicateVaporSynchronization &&
        (!hotSilicateSkinTransientSettled || coolingTimescales.silicateRadiativeQuenchSeconds <= 60.0)) {
        // Resolve rapid initial silicate-vapor radiative skin equilibration forward from 60 s (or hold 60 s only when
        // the physical 20 K radiative crust quench timescale is <= 60 s) without decaying by a remaining-time fraction.
        const double targetSynchronizationSeconds =
            coolingTimescales.silicateRadiativeQuenchSeconds <= 60.0
                ? 60.0
                : std::min(hotSilicateSynchronizationStepSeconds, coolingTimescales.silicateRadiativeQuenchSeconds);
        const time::ExactSeconds synchronizationLimit{
            std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(targetSynchronizationSeconds)))};
        windowDuration = synchronizationLimit < remaining ? synchronizationLimit : remaining;
    } else if (moltenStatus.allZeroCompetence) {
        // Scale molten batch window to the physical radiative crust-cooling timescale so fast vacuum quenches never
        // overshoot phi = 0.55 -> 0.438 before midpoint bolides arrive (P1-T9), while thick steam blankets step cleanly
        // in 200..5000 yr intervals (tighter 1000 yr cap only when silicate rock vapor is active at P_SiO > 100 Pa).
        const double safetyScale =
            moltenStatus.allDeepMolten ? (activeHotSilicateVaporSynchronization ? 1.5 : 4.0) : 0.35;
        const double minimumMoltenSeconds =
            moltenStatus.allDeepMolten
                ? (activeHotSilicateVaporSynchronization ? 60.0 : (5.0 * chronology::secondsPerJulianYear))
                : (0.25 * chronology::secondsPerJulianYear);
        const double maximumMoltenSeconds =
            moltenStatus.allDeepMolten
                ? ((activeHotSilicateVaporSynchronization ? 1000.0 : 25000.0) * chronology::secondsPerJulianYear)
                : (2500.0 * chronology::secondsPerJulianYear);
        const double targetMoltenSeconds =
            std::clamp(safetyScale * crustBandCoolingSeconds, minimumMoltenSeconds, maximumMoltenSeconds);
        const time::ExactSeconds batchLimit{
            std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(targetMoltenSeconds)))};
        windowDuration = batchLimit < remaining ? batchLimit : remaining;
    } else if (currentlyActiveFluidLid) {
        // Slow greenhouse-blanketed phase crossing (|dphi/dt| << 0.01/kyr): step in adaptive Strang windows keeping
        // competence shift small without per-bolide 1 s resynchronization.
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
    } else if (currentlyThinLid && remaining.toDouble() > candidateWindowSecondsInOut * 1.5) {
        const auto candidateExact = time::ExactSeconds{
            std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(candidateWindowSecondsInOut)))};
        windowDuration = candidateExact < remaining ? candidateExact : remaining;
        candidateWindowSecondsInOut *= thinLithosphereSubwindowGrowthRatio;
    }
    // Land cleanly on substepMidpoint once solid so atmospheric weathering gets the trailing thermal half.
    if (regimeSummary.hasActiveAtmospherePath && !currentlyActiveFluidLid && windowCursor < substepMidpoint &&
        (windowCursor + windowDuration) > substepMidpoint) {
        windowDuration = substepMidpoint - windowCursor;
    }
    return windowDuration;
}

} // namespace

std::expected<time::PhysicalInterval, std::string> advanceSubstepThermalAndBolides(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> substepBolides, bool atmospherePathActiveAtStart,
    const planetColumns::PlanetColumnBalance& substepStartBalance, const PlanetStepInputs& inputs,
    columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, columnClimate::StepClimateTransferCache* stepClimateCache,
    const PlanetCoolingRegimeSummary* precomputedStartRegime) {
    const time::ExactSeconds substepEnd = substepInterval.beginSeconds + substepInterval.durationSeconds;
    const time::ExactSeconds substepHalfDuration =
        time::scaleExactSecondsByFraction(substepInterval.durationSeconds, 1U, 2U);
    const time::ExactSeconds substepMidpoint = substepInterval.beginSeconds + substepHalfDuration;
    time::PhysicalInterval deferredSecondThermalHalf{};

    const bool useSubwindowedPath =
        (precomputedStartRegime != nullptr)
            ? shouldUseSubwindowedThermalBolidePathFromSummary(columns, *precomputedStartRegime, substepInterval)
            : shouldUseSubwindowedThermalBolidePath(columns, substepInterval, atmospherePathActiveAtStart);
    if (!useSubwindowedPath) {
        if (substepHalfDuration > time::ExactSeconds{0}) {
            const time::PhysicalInterval firstThermalHalf{
                .beginSeconds = substepInterval.beginSeconds,
                .durationSeconds = substepHalfDuration,
            };
            if (auto thermalFirst = columnThermal::evolveColumnThermal(columns, firstThermalHalf, inputs.cancellation,
                                                                       inputs.workQueue, stepClimateCache);
                !thermalFirst) {
                return std::unexpected("Column thermal (first half): " + thermalFirst.error());
            }
            if (auto synchronized = synchronizeAtmosphericPhasesAfterThermal(
                    columns, firstThermalHalf, inputs, atmosphereSummaryInOut, "Column atmosphere (thermal midpoint)");
                !synchronized) {
                return std::unexpected(std::move(synchronized.error()));
            }
        }
        if (auto applied = applyBolideEventSpan(columns, substepBolides, inputs, impactSummaryInOut,
                                                newlyCreatedArrivalTimesInOut);
            !applied) {
            return std::unexpected(std::move(applied.error()));
        }
        const time::PhysicalInterval secondHalfInterval{
            .beginSeconds = substepMidpoint,
            .durationSeconds = substepEnd - substepMidpoint,
        };
        if (hasActiveAtmospherePath(columns)) {
            deferredSecondThermalHalf = secondHalfInterval;
        } else if (secondHalfInterval.durationSeconds > time::ExactSeconds{0}) {
            // Airless control runs complete the second thermal half immediately (exact pre-A1 operator order).
            if (auto thermalSecond = columnThermal::evolveColumnThermal(
                    columns, secondHalfInterval, inputs.cancellation, inputs.workQueue, stepClimateCache);
                !thermalSecond) {
                return std::unexpected("Column thermal (second half): " + thermalSecond.error());
            }
        }
        return deferredSecondThermalHalf;
    }

    planetColumns::PlanetColumnBalance windowBalance = substepStartBalance;
    time::ExactSeconds windowCursor = substepInterval.beginSeconds;
    std::size_t bolideCursor = 0U;
    double candidateWindowSeconds = initialThinLithosphereSubwindowSeconds;
    double hotSilicateSynchronizationStepSeconds = 60.0;
    bool hotSilicateSkinTransientSettled = false;

    bool hasCachedPostWindowSummary = false;
    PlanetCoolingRegimeSummary cachedRegimeSummary{};
    while (windowCursor < substepEnd) {
        const PlanetCoolingRegimeSummary regimeSummary =
            hasCachedPostWindowSummary ? cachedRegimeSummary
                                       : evaluatePlanetCoolingRegimeSummary(columns, inputs.workQueue);
        hasCachedPostWindowSummary = false;
        const bool currentlyActiveFluidLid = regimeSummary.hasActiveFluidLid;
        const bool currentlyThinLid = regimeSummary.requiresThinLidSubwindowing;
        if (regimeSummary.hasActiveAtmospherePath && windowCursor >= substepMidpoint && !currentlyActiveFluidLid &&
            !currentlyThinLid) {
            const auto remainingEvents = sliceBolideEventsUpTo(substepBolides, bolideCursor, substepEnd);
            if (auto applied = applyBolideEventSpan(columns, remainingEvents, inputs, impactSummaryInOut,
                                                    newlyCreatedArrivalTimesInOut);
                !applied) {
                return std::unexpected(std::move(applied.error()));
            }
            deferredSecondThermalHalf = time::PhysicalInterval{
                .beginSeconds = windowCursor,
                .durationSeconds = substepEnd - windowCursor,
            };
            break;
        }

        const time::ExactSeconds remaining = substepEnd - windowCursor;
        const ZeroCompetenceMoltenStatus& moltenStatus = regimeSummary.moltenStatus;
        const CrustCoolingTimescales& coolingTimescales = regimeSummary.coolingTimescales;
        const bool fastPhaseCrossing =
            coolingTimescales.crustAndMantleLockUpSeconds < (50.0 * chronology::secondsPerJulianYear);
        if (currentlyActiveFluidLid && !moltenStatus.allZeroCompetence && fastPhaseCrossing &&
            remaining > time::ExactSeconds{1}) {
            if (auto scanned = executeFastPhaseCrossingBolideScan(
                    columns, substepBolides, bolideCursor, windowCursor, remaining, inputs, impactSummaryInOut,
                    atmosphereSummaryInOut, newlyCreatedArrivalTimesInOut, windowBalance, stepClimateCache);
                !scanned) {
                return std::unexpected(std::move(scanned.error()));
            }
            continue;
        }

        const bool activeHotSilicateVaporSynchronization =
            columns.parameters.enableAtmosphere &&
            columns.atmosphere.silicateVaporPartialPressurePascals > hotSilicateRockRainPressureThresholdPascals &&
            moltenStatus.anyHotSilicateSurface;
        const double previousSurfaceTemperatureKelvin = coolingTimescales.meanSurfaceTemperatureKelvin;
        const double previousSilicatePressurePascals = columns.atmosphere.silicateVaporPartialPressurePascals;
        const time::ExactSeconds windowDuration = selectAdaptiveThermalBolideWindowDuration(
            windowCursor, substepMidpoint, remaining, regimeSummary, activeHotSilicateVaporSynchronization,
            hotSilicateSkinTransientSettled, hotSilicateSynchronizationStepSeconds, candidateWindowSeconds);

        const time::PhysicalInterval windowInterval{
            .beginSeconds = windowCursor,
            .durationSeconds = windowDuration,
        };
        windowCursor = windowCursor + windowDuration;
        const auto windowEvents = sliceBolideEventsUpTo(substepBolides, bolideCursor, windowCursor);
        if (auto evolvedWindow = executeStrangThermalAndBolideWindow(
                columns, windowInterval, windowEvents, inputs, impactSummaryInOut, atmosphereSummaryInOut,
                newlyCreatedArrivalTimesInOut, windowBalance, false, stepClimateCache);
            !evolvedWindow) {
            return std::unexpected(std::move(evolvedWindow.error()));
        }
        if (!windowEvents.empty()) {
            hotSilicateSkinTransientSettled = false;
            hotSilicateSynchronizationStepSeconds = 60.0;
        } else if (activeHotSilicateVaporSynchronization && !hotSilicateSkinTransientSettled) {
            // Compute the post-window summary once and reuse it directly on the next loop iteration!
            cachedRegimeSummary = evaluatePlanetCoolingRegimeSummary(columns, inputs.workQueue);
            hasCachedPostWindowSummary = true;
            const CrustCoolingTimescales& postWindowTimescales = cachedRegimeSummary.coolingTimescales;
            const double surfaceTemperatureShiftKelvin =
                std::abs(postWindowTimescales.meanSurfaceTemperatureKelvin - previousSurfaceTemperatureKelvin);
            const double silicatePressureShiftPascals =
                std::abs(columns.atmosphere.silicateVaporPartialPressurePascals - previousSilicatePressurePascals);
            const bool silicatePressureSettled =
                silicatePressureShiftPascals <=
                0.01 * std::max(previousSilicatePressurePascals, hotSilicateRockRainPressureThresholdPascals);
            if (surfaceTemperatureShiftKelvin < 1.0 && silicatePressureSettled) {
                hotSilicateSkinTransientSettled = true;
            } else {
                hotSilicateSynchronizationStepSeconds = std::min(hotSilicateSynchronizationStepSeconds * 1.5,
                                                                 postWindowTimescales.silicateRadiativeQuenchSeconds);
            }
        }
    }
    return deferredSecondThermalHalf;
}

} // namespace derivean::simulation::planetEvolution::detail
