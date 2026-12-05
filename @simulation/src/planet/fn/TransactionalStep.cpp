#include "planet/fn/TransactionalStep.hpp"
#include "planet/type/GeologyPipeline.hpp"

#include "channels/type/RiverWater.hpp"
#include "core/service/Workers.hpp"
#include "ocean/fn/SeaLevel.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <span>
#include <type_traits>
#include <utility>

namespace derivean::planet {
namespace {

template <class T>
void memcpySlice(std::vector<T>& dst, const std::vector<T>& src, size_t begin, size_t end) noexcept {
    static_assert(std::is_trivially_copyable_v<T>);
    if (end > begin) std::memcpy(dst.data() + begin, src.data() + begin, (end - begin) * sizeof(T));
}

template <class T>
void memcpyFull(std::vector<T>& dst, const std::vector<T>& src) noexcept {
    static_assert(std::is_trivially_copyable_v<T>);
    if (!src.empty()) std::memcpy(dst.data(), src.data(), src.size() * sizeof(T));
}

template <class T>
struct DetachedVecPair {
    std::vector<T>& srcRef;
    std::vector<T>& dstRef;
    std::vector<T> src;
    std::vector<T> dst;
    DetachedVecPair(std::vector<T>& s, std::vector<T>& d) noexcept
        : srcRef(s), dstRef(d), src(std::move(s)), dst(std::move(d)) {}
    ~DetachedVecPair() noexcept { srcRef = std::move(src); dstRef = std::move(dst); }
};

void copyPlanetParallel(Planet& dst, Planet& src, core::Workers* workers) {
    if (!workers || src.tectonics.fabric.cells.size() < 2048) { dst = src; return; }
    // RAII-detach the largest trivially-copyable flat buffers (preserving dst capacities).
    // Perform ALL heap allocations (vector resizes + remaining Planet::operator= including
    // non-trivial SlabPath underthrust vectors) on the calling thread BEFORE entering noexcept
    // worker slots so OOM throws std::bad_alloc cleanly to WorldLoader instead of std::terminate.
    DetachedVecPair fabCells(src.tectonics.fabric.cells, dst.tectonics.fabric.cells);
    DetachedVecPair slabBas(src.tectonics.slabBasalt, dst.tectonics.slabBasalt);
    DetachedVecPair slabPull(src.tectonics.slabPullMass, dst.tectonics.slabPullMass);
    DetachedVecPair slabTherm(src.tectonics.slabThermalDeficitJ, dst.tectonics.slabThermalDeficitJ);
    DetachedVecPair slabWat(src.tectonics.slabWater, dst.tectonics.slabWater);
    DetachedVecPair magma(src.crust.magmaticCrust, dst.crust.magmaticCrust);
    DetachedVecPair altered(src.crust.alteredCrust, dst.crust.alteredCrust);
    DetachedVecPair faults(src.tectonics.fabric.faults, dst.tectonics.fabric.faults);
    DetachedVecPair edges(src.tectonics.fabric.edges, dst.tectonics.fabric.edges);
    DetachedVecPair faultOff(src.tectonics.fabric.faultCellOffsets, dst.tectonics.fabric.faultCellOffsets);
    DetachedVecPair faultIdx(src.tectonics.fabric.faultCellIndices, dst.tectonics.fabric.faultCellIndices);

    fabCells.dst.resize(fabCells.src.size()); slabBas.dst.resize(slabBas.src.size());
    slabPull.dst.resize(slabPull.src.size()); slabTherm.dst.resize(slabTherm.src.size());
    slabWat.dst.resize(slabWat.src.size()); magma.dst.resize(magma.src.size());
    altered.dst.resize(altered.src.size()); faults.dst.resize(faults.src.size());
    edges.dst.resize(edges.src.size()); faultOff.dst.resize(faultOff.src.size());
    faultIdx.dst.resize(faultIdx.src.size());
    dst = src;

    constexpr int FabSlices = 8;
    const size_t nFab = fabCells.src.size();

    workers->parallelFor(FabSlices + 3, [&](int bBegin, int bEnd) noexcept {
        for (int task = bBegin; task < bEnd; ++task) {
            if (task < FabSlices) {
                const size_t s = size_t(task);
                memcpySlice(fabCells.dst, fabCells.src, (nFab * s) / FabSlices, (nFab * (s + 1)) / FabSlices);
            } else if (task == FabSlices) {
                memcpyFull(slabBas.dst, slabBas.src);
                memcpyFull(slabPull.dst, slabPull.src);
                memcpyFull(slabTherm.dst, slabTherm.src);
                memcpyFull(slabWat.dst, slabWat.src);
            } else if (task == FabSlices + 1) {
                memcpyFull(magma.dst, magma.src);
                memcpyFull(altered.dst, altered.src);
            } else {
                memcpyFull(faults.dst, faults.src);
                memcpyFull(edges.dst, edges.src);
                memcpyFull(faultOff.dst, faultOff.src);
                memcpyFull(faultIdx.dst, faultIdx.src);
            }
        }
    }, 1);
}

bool checkCellRangeFinite(const Planet& p, size_t lo, size_t hi) noexcept {
    const auto checkF = [&](const auto& v) {
        for (size_t i = lo, e = std::min(hi, v.size()); i < e; ++i) if (!std::isfinite(v[i])) return false;
        return true;
    };
    const auto checkV = [&](const auto& v) {
        for (size_t i = lo, e = std::min(hi, v.size()); i < e; ++i)
            if (!std::isfinite(v[i].x) || !std::isfinite(v[i].y) || !std::isfinite(v[i].z)) return false;
        return true;
    };
    if (!checkF(p.topography.elevation) || !checkF(p.crust.felsic) || !checkF(p.crust.basalt)
        || !checkF(p.crust.sediment) || !checkF(p.crust.basaltSediment) || !checkF(p.crust.underplateAnomalyK)
        || !checkV(p.lid.velocity)
        || !checkV(p.ice.flowFluxVecM2) || !checkF(p.ice.thicknessM)
        || !checkF(p.ice.basalSlideSpeedMYr) || !checkF(p.ice.basalMeltMYr) || !checkF(p.ocean.marineCellM3)
        || !checkF(p.hydrology.freshwaterCellM3) || !checkF(p.mantle.temp) || !checkF(p.tectonics.damage))
        return false;
    for (size_t i = lo, e = std::min(hi, p.tectonics.fabric.cells.size()); i < e; ++i) {
        const auto& cf = p.tectonics.fabric.cells[i];
        if (!std::isfinite(cf.principalAxis.x) || !std::isfinite(cf.principalAxis.y)
            || !std::isfinite(cf.principalAxis.z) || !std::isfinite(cf.anisotropy)
            || !std::isfinite(cf.currentBurialM) || !std::isfinite(cf.peakBurialM)
            || !std::isfinite(cf.peakPressurePa) || !std::isfinite(cf.peakTempK)
            || !std::isfinite(cf.cumulativeExhumationM) || !std::isfinite(cf.erodedStrataTopM)
            || !std::isfinite(cf.truncatedAgeYears)) return false;
        const uint8_t sn = std::min<uint8_t>(cf.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
        for (uint8_t s = 0; s < sn; ++s) {
            const auto& u = cf.strata[s];
            if (!std::isfinite(u.thicknessM) || !std::isfinite(u.competence)
                || !std::isfinite(u.beddingDipRad) || !std::isfinite(u.depositionAgeYears)) return false;
        }
    }
    for (size_t i = lo, e = std::min(hi, p.tectonics.fabric.faults.size()); i < e; ++i) {
        const auto& f = p.tectonics.fabric.faults[i];
        if (!std::isfinite(f.pA.x) || !std::isfinite(f.pA.y) || !std::isfinite(f.pA.z)
            || !std::isfinite(f.pB.x) || !std::isfinite(f.pB.y) || !std::isfinite(f.pB.z)
            || !std::isfinite(f.hangNormal.x) || !std::isfinite(f.hangNormal.y)
            || !std::isfinite(f.hangNormal.z) || !std::isfinite(f.dipRad)
            || !std::isfinite(f.cumulativeThrowM) || !std::isfinite(f.cumulativeStrikeSlipM)
            || !std::isfinite(f.cumulativeThrustM) || !std::isfinite(f.cumulativeNormalM)
            || !std::isfinite(f.cumulativeStrikeSlipAbsM)) return false;
    }
    return true;
}

bool isPlanetStateFinite(const Planet& p, core::Workers* workers) noexcept {
    if (!std::isfinite(p.time) || !std::isfinite(p.climate.surfaceKelvin)
        || !std::isfinite(p.ocean.surfaceWater) || !std::isfinite(p.ocean.seaLevel)
        || !std::isfinite(p.state.co2Bar) || !std::isfinite(p.state.mantlePotentialKelvin)
        || !std::isfinite(p.state.lithosphereM)) return false;
    const size_t maxN = std::max({
        p.topography.elevation.size(), p.crust.felsic.size(), p.crust.basalt.size(),
        p.crust.sediment.size(), p.crust.basaltSediment.size(), p.lid.velocity.size(),
        p.ice.flowFluxVecM2.size(), p.ice.thicknessM.size(), p.ocean.marineCellM3.size(),
        p.hydrology.freshwaterCellM3.size(), p.mantle.temp.size(), p.tectonics.damage.size(),
        p.tectonics.fabric.cells.size(), p.tectonics.fabric.faults.size()});
    if (!workers || maxN < 2048) return checkCellRangeFinite(p, 0, maxN);
    constexpr size_t Block = 512;
    const int blocks = int((maxN + Block - 1) / Block);
    std::atomic<uint8_t> ok{1};
    workers->parallelFor(blocks, [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd && ok.load(std::memory_order_relaxed); ++b) {
            const size_t lo = size_t(b) * Block;
            if (!checkCellRangeFinite(p, lo, std::min(lo + Block, maxN))) ok.store(0, std::memory_order_relaxed);
        }
    }, 1);
    return ok.load(std::memory_order_relaxed) != 0;
}

GeologyFaultKind consumeFaultInjection(const std::shared_ptr<GeologyFaultInjection>& fault) noexcept {
    if (!fault || fault->kind == GeologyFaultKind::None || fault->remainingFailures == 0) return GeologyFaultKind::None;
    if (fault->remainingFailures > 0) --fault->remainingFailures;
    if (fault->triggerCancelAfterFailure) fault->triggerCancelAfterFailure->store(true, std::memory_order_relaxed);
    return fault->kind;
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

void settlePlanetStandingWater(Planet& planet, profile::StepProfile* prof, core::Workers* workers, bool fastDrawdown) {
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
                                          core::Workers* workers, GeologicalStepBuffers& buffers,
                                          const std::atomic<bool>* cancel,
                                          const CompiledGeologyPipeline* pipeline,
                                          GeologyObserver* observer) {
    if (!(requestedDtYears > 0.0) || !std::isfinite(requestedDtYears)) {
        committed.lastGeologyStatus = {false, GeologyFailureReason::NonFiniteState, 0.0, requestedDtYears, 0, 0.0, 0.0};
        return committed.lastGeologyStatus;
    }
    if (pipeline && (!pipeline->valid || !pipeline->canonical)) {
        committed.lastGeologyStatus = {false, GeologyFailureReason::NonFiniteState, 0.0, requestedDtYears, 0, 0.0, 0.0};
        return committed.lastGeologyStatus;
    }
    const double minDtYears = std::max(1.0e-6, committed.geologyPolicy.minDtYears);
    const int maxRetryHalvings = std::max(0, committed.geologyPolicy.maxRetryHalvings);
    double attemptDt = requestedDtYears, lastRheoErr = 0.0, lastFlexRes = 0.0, lastHydroM = 0.0;
    for (int attempt = 0;; ++attempt) {
        if (cancel && cancel->load(std::memory_order_relaxed)) {
            committed.lastGeologyStatus = {false, GeologyFailureReason::Cancelled, 0.0, attemptDt, attempt, lastRheoErr, lastFlexRes, 0, lastHydroM};
            return committed.lastGeologyStatus;
        }
        const GeologyFaultKind fault = consumeFaultInjection(committed.faultInjection);
        copyPlanetParallel(buffers.trial, committed, workers);
        if (observer) observer->onAttemptBegin(buffers.trial, attemptDt, attempt);
        GeologicalStepAttempt out = runGeologicalStep(buffers.trial, attemptDt, workers, &buffers.tectonicsScratch,
                                                      &buffers.spectralWs, buffers.feedbackScratch, fault, pipeline, observer);
        if (out.ok && !isPlanetStateFinite(buffers.trial, workers)) {
            out.ok = false; out.reason = GeologyFailureReason::NonFiniteState;
        }
        if (observer) observer->onAttemptEnd(buffers.trial, out.ok);
        lastRheoErr = out.rheologyForceError; lastFlexRes = out.flexureResidual; lastHydroM = out.hydroCoupledDeltaM;
        if (out.ok) {
            buffers.trial.lastGeologyStatus = {true, GeologyFailureReason::None, attemptDt, attemptDt, attempt, lastRheoErr, lastFlexRes, out.crustSubsteps, lastHydroM};
            std::swap(committed, buffers.trial);
            return committed.lastGeologyStatus;
        }
        const double nextDt = 0.5 * attemptDt;
        if (attempt >= maxRetryHalvings || nextDt < minDtYears) {
            committed.lastGeologyStatus = {false, out.reason, 0.0, attemptDt, attempt, lastRheoErr, lastFlexRes, out.crustSubsteps, lastHydroM};
            return committed.lastGeologyStatus;
        }
        attemptDt = nextDt;
    }
}

} // namespace derivean::planet
