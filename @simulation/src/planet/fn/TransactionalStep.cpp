#include "planet/fn/TransactionalStep.hpp"

#include "channels/type/RiverWater.hpp"
#include "ocean/fn/SeaLevel.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <utility>

namespace derivean::planet {
namespace {

bool isPlanetStateFinite(const Planet& p) noexcept {
    if (!std::isfinite(p.time) || !std::isfinite(p.climate.surfaceKelvin)
        || !std::isfinite(p.ocean.surfaceWater) || !std::isfinite(p.ocean.seaLevel)
        || !std::isfinite(p.state.co2Bar) || !std::isfinite(p.state.mantlePotentialKelvin)
        || !std::isfinite(p.state.lithosphereM)) {
        return false;
    }
    for (float elev : p.topography.elevation) if (!std::isfinite(elev)) return false;
    for (double f : p.crust.felsic) if (!std::isfinite(f)) return false;
    for (double b : p.crust.basalt) if (!std::isfinite(b)) return false;
    for (double s : p.crust.sediment) if (!std::isfinite(s)) return false;
    for (double bs : p.crust.basaltSediment) if (!std::isfinite(bs)) return false;
    for (const auto& v : p.lid.velocity) {
        if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z)) return false;
    }
    for (const auto& q : p.ice.flowFluxVecM2) {
        if (!std::isfinite(q.x) || !std::isfinite(q.y) || !std::isfinite(q.z)) return false;
    }
    for (float h : p.ice.thicknessM) if (!std::isfinite(h)) return false;
    for (double m : p.ocean.marineCellM3) if (!std::isfinite(m)) return false;
    for (double fw : p.hydrology.freshwaterCellM3) if (!std::isfinite(fw)) return false;
    for (double mt : p.mantle.temp) if (!std::isfinite(mt)) return false;
    for (float dmg : p.tectonics.damage) if (!std::isfinite(dmg)) return false;
    for (const auto& cf : p.tectonics.fabric.cells) {
        if (!std::isfinite(cf.principalAxis.x) || !std::isfinite(cf.principalAxis.y)
            || !std::isfinite(cf.principalAxis.z) || !std::isfinite(cf.anisotropy)
            || !std::isfinite(cf.currentBurialM) || !std::isfinite(cf.peakBurialM)
            || !std::isfinite(cf.peakPressurePa) || !std::isfinite(cf.peakTempK)
            || !std::isfinite(cf.cumulativeExhumationM) || !std::isfinite(cf.erodedStrataTopM)
            || !std::isfinite(cf.truncatedAgeYears)) {
            return false;
        }
        const uint8_t sn = std::min<uint8_t>(cf.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
        for (uint8_t s = 0; s < sn; ++s) {
            const auto& u = cf.strata[s];
            if (!std::isfinite(u.thicknessM) || !std::isfinite(u.competence)
                || !std::isfinite(u.beddingDipRad) || !std::isfinite(u.depositionAgeYears)) {
                return false;
            }
        }
    }
    for (const auto& f : p.tectonics.fabric.faults) {
        if (!std::isfinite(f.pA.x) || !std::isfinite(f.pA.y) || !std::isfinite(f.pA.z)
            || !std::isfinite(f.pB.x) || !std::isfinite(f.pB.y) || !std::isfinite(f.pB.z)
            || !std::isfinite(f.hangNormal.x) || !std::isfinite(f.hangNormal.y)
            || !std::isfinite(f.hangNormal.z) || !std::isfinite(f.dipRad)
            || !std::isfinite(f.cumulativeThrowM) || !std::isfinite(f.cumulativeStrikeSlipM)) {
            return false;
        }
    }
    return true;
}

GeologyFaultKind consumeFaultInjection(const std::shared_ptr<GeologyFaultInjection>& fault) noexcept {
    if (!fault || fault->kind == GeologyFaultKind::None) return GeologyFaultKind::None;
    if (fault->remainingFailures < 0) {
        if (fault->triggerCancelAfterFailure) fault->triggerCancelAfterFailure->store(true, std::memory_order_relaxed);
        return fault->kind;
    }
    if (fault->remainingFailures > 0) {
        --fault->remainingFailures;
        if (fault->triggerCancelAfterFailure) fault->triggerCancelAfterFailure->store(true, std::memory_order_relaxed);
        return fault->kind;
    }
    return GeologyFaultKind::None;
}

} // namespace

void measureLidSpeedSummary(Planet& planet) noexcept {
    double peakLidSpeedSquared = 0.0, rmsLidSpeedSum = 0.0, lidAreaSum = 0.0;
    const auto& gridArea = planet.grid->area;
    for (size_t i = 0; i < planet.lid.solidLid.size(); ++i) {
        if (planet.lid.solidLid[i] > 0.0f) {
            const double v2 = dot(planet.lid.velocity[i], planet.lid.velocity[i]);
            peakLidSpeedSquared = std::max(peakLidSpeedSquared, v2);
            rmsLidSpeedSum += gridArea[i] * v2;
            lidAreaSum += gridArea[i];
        }
    }
    planet.lid.peakLidSpeedMPerYear = std::sqrt(peakLidSpeedSquared);
    planet.lid.rmsLidSpeedMPerYear = lidAreaSum > 0.0 ? std::sqrt(rmsLidSpeedSum / lidAreaSum) : 0.0;
}

void settlePlanetStandingWater(Planet& planet, profile::StepProfile* prof, core::Workers* workers,
                               bool fastDrawdown) {
    profile::ScopedTimer timer(prof ? &prof->seaLevelUs : nullptr);
    if (prof) prof->seaLevelCalls.fetch_add(1, std::memory_order_relaxed);
    const ocean::FreshwaterStorage fresh{planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
                                         planet.hydrology.freshwaterVolume};
    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    if (!planet.ocean.marineCellM3.empty()) {
        const ocean::StandingWaterInput waterIn{*planet.grid, planet.topography.elevation, planet.ocean,
                                                fresh, running, planet.ledger.waterInventory};
        if (fastDrawdown && ocean::settleMarineDrawdownFast(waterIn, false)) return;
        ocean::settleStandingWater(waterIn, false, false, workers);
    } else {
        const std::span<const double> felsicSeeds = planet.crust.primordialMafic.empty()
            ? std::span<const double>(planet.crust.felsic) : std::span<const double>{};
        ocean::solveSeaLevel({*planet.grid, planet.topography.elevation, planet.ocean, fresh,
                              running, planet.ledger.waterInventory, felsicSeeds}, false);
    }
}

GeologyStepStatus commitTransactionalStep(Planet& committed, double requestedDtYears,
                                          core::Workers* workers,
                                          GeologicalStepBuffers& buffers,
                                          const std::atomic<bool>* cancel) {
    if (!(requestedDtYears > 0.0) || !std::isfinite(requestedDtYears)) {
        committed.lastGeologyStatus = {false, GeologyFailureReason::NonFiniteState, 0.0,
                                       requestedDtYears, 0, 0.0, 0.0};
        return committed.lastGeologyStatus;
    }

    const double minDtYears = std::max(1.0e-6, committed.geologyPolicy.minDtYears);
    const int maxRetryHalvings = std::max(0, committed.geologyPolicy.maxRetryHalvings);
    double attemptDt = requestedDtYears;
    double lastRheoErr = 0.0;
    double lastFlexRes = 0.0;

    for (int attempt = 0;; ++attempt) {
        if (cancel && cancel->load(std::memory_order_relaxed)) {
            committed.lastGeologyStatus = {false, GeologyFailureReason::Cancelled, 0.0,
                                           attemptDt, attempt, lastRheoErr, lastFlexRes};
            return committed.lastGeologyStatus;
        }

        const GeologyFaultKind fault = consumeFaultInjection(committed.faultInjection);

        // Reuse existing vector capacities inside `buffers.trial` while sharing immutable
        // geometry/sample shared_ptrs, guaranteeing 100% rollback coverage across all domains.
        buffers.trial = committed;

        GeologicalStepAttempt out = runGeologicalStep(
            buffers.trial, attemptDt, workers, &buffers.tectonicsScratch,
            &buffers.spectralWs, buffers.feedbackScratch, fault);

        if (out.ok && !isPlanetStateFinite(buffers.trial)) {
            out.ok = false;
            out.reason = GeologyFailureReason::NonFiniteState;
        }

        lastRheoErr = out.rheologyForceError;
        lastFlexRes = out.flexureResidual;

        if (out.ok) {
            buffers.trial.lastGeologyStatus = {true, GeologyFailureReason::None, attemptDt,
                                               attemptDt, attempt, lastRheoErr, lastFlexRes};
            std::swap(committed, buffers.trial);
            return committed.lastGeologyStatus;
        }

        const double nextDt = 0.5 * attemptDt;
        if (attempt >= maxRetryHalvings || nextDt < minDtYears) {
            committed.lastGeologyStatus = {false, out.reason, 0.0, attemptDt, attempt,
                                           lastRheoErr, lastFlexRes};
            return committed.lastGeologyStatus;
        }
        attemptDt = nextDt;
    }
}

} // namespace derivean::planet
