#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/TransactionalStep.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "chronology/constant/Timeline.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "radiation/type/HeatContext.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::planet {
namespace {

// A finer cadence resolves early cooling, magma-ocean quenching and ocean rainout smoothly.
constexpr double RapidCoolingStepYears = 0.025 * chronology::Myr;
constexpr double CoolingStepYears = 1.0 * chronology::Myr;
constexpr double SolidStepYears = 3.5 * chronology::Myr;
constexpr double MinCondensationStepYears = 1.0;

double condensationStepYears(const Planet& planet, double maxYears, core::Workers* workers) {
    // Use the column solve to limit steps across rapid cooling, magma-ocean quenching
    // and volatile condensation. The decision uses only committed state, never target age.
    if (maxYears <= MinCondensationStepYears) return maxYears;
    const double relativeLiquid = 0.08 * planet.ocean.surfaceWater;
    const double liquidBudget = std::max(1.0e-4 * planet.ledger.waterInventory, relativeLiquid);
    const double vaporBudget = 2.0 * std::max(0.01 * planet.ledger.waterInventory, relativeLiquid);
    constexpr double MaxTempStepK = 45.0;
    const double meltBefore = planet.state.equilibratingMeltKgM2;
    const double meltBudget = std::max(0.08 * meltBefore, 1.0e5);
    const auto lid = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM, workers);
    const radiation::HeatContext heatCtx = planetHeatContext(planet);
    std::array<double, 48> ladder{};
    int count = 0;
    for (double y = maxYears; y > MinCondensationStepYears && count < int(ladder.size()); y *= 0.5)
        ladder[size_t(count++)] = y;
    radiation::PlanetClouds cachedClouds;
    bool hasCachedClouds = false;
    Planet thermal;
    const auto withinBudget = [&](double years) {
        thermal.state = planet.state;
        thermal.ledger = planet.ledger;
        thermal.carbon = planet.carbon;
        thermal.ocean.surfaceWater = planet.ocean.surfaceWater;
        thermal.climate.surfaceKelvin = planet.climate.surfaceKelvin;
        thermal.ocean.salinity = planet.ocean.salinity;
        stepPlanetHeat(thermal, planet.time + 0.5 * years, years * astronomy::JulianYear, lid, &heatCtx,
                       hasCachedClouds ? &cachedClouds : nullptr,
                       hasCachedClouds ? nullptr : &cachedClouds);
        hasCachedClouds = true;
        const double waterChange = std::abs(thermal.ocean.surfaceWater - planet.ocean.surfaceWater);
        const double vaporChange = std::abs(vaporWaterVolume(thermal) - vaporWaterVolume(planet));
        const double tempChange = std::abs(thermal.climate.surfaceKelvin - planet.climate.surfaceKelvin);
        const double meltChange = std::abs(thermal.state.equilibratingMeltKgM2 - meltBefore);
        const bool meltOk = planet.state.magmaOceanClosed || meltChange <= meltBudget;
        return waterChange <= liquidBudget && vaporChange <= vaporBudget && tempChange <= MaxTempStepK && meltOk;
    };
    if (count == 0) return MinCondensationStepYears;
    if (withinBudget(ladder[0])) return ladder[0];
    int lo = 0, hi = count; // lo fails, hi (virtual = MinCondensationStepYears) succeeds
    while (lo + 1 < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (withinBudget(ladder[size_t(mid)])) hi = mid;
        else lo = mid;
    }
    return hi < count ? ladder[size_t(hi)] : MinCondensationStepYears;
}

} // namespace

double ensureNextGeologyStepYears(Planet& planet, double targetYears, core::Workers* workers) {
    if (planet.nextStepYears > 0.0) return planet.nextStepYears;
    const bool steamReservoir = vaporWaterVolume(planet) > 0.01 * planet.ledger.waterInventory;
    const double qMantle = std::max(0.0, planet.state.mantleHeatFlux);
    const bool rapidlyCooling = qMantle > 1.0;
    const double thermalStep = qMantle > 0.0
        ? std::clamp(CoolingStepYears / (4.0 * qMantle), RapidCoolingStepYears, SolidStepYears)
        : SolidStepYears;
    double nominal = std::min(steamReservoir ? CoolingStepYears : SolidStepYears, thermalStep);
    const double rmsBound = planet.lid.rmsLidSpeedMPerYear > 0.0
        ? 3.0 * planet.lid.rmsLidSpeedMPerYear
        : planet.lid.peakLidSpeedMPerYear;
    const double cappedLidPeak = std::min({planet.lid.peakLidSpeedMPerYear, rmsBound, 0.75});
    const double peakSpeed = std::max(planet.mantle.peakSpeed, cappedLidPeak);
    if (peakSpeed > 0.0) {
        const double spectralSpan = std::numbers::pi * geometry::PlanetRadius / (planet.mantle.spectralBasis().truncation + 1);
        const double cflSpanM = std::min(spectralSpan, 2.0 * petrology::SlabArcOffsetM);
        nominal = std::min(nominal, cflSpanM / peakSpeed);
    }
    const bool outgassing = planet.state.equilibratingMeltKgM2 > 0.0 && !planet.state.magmaOceanClosed;
    const bool adaptive = steamReservoir || outgassing || rapidlyCooling;
    const double minimum = adaptive ? std::min(nominal, MinCondensationStepYears) : nominal;
    if (planet.time + minimum > targetYears) return 0.0;
    if (adaptive) {
        profile::StepProfile* prof = profile::activeProfile();
        profile::ScopedTimer timer(prof ? &prof->condensationUs : nullptr);
        planet.nextStepYears = condensationStepYears(planet, nominal, workers);
    } else {
        planet.nextStepYears = nominal;
    }
    return planet.nextStepYears;
}

double stageSingleGeologyStepAtDt(const Planet& committed, double dtYears, bool allowRetryHalvings,
                                  Planet& stagedOut, GeologyStepStatus& statusOut,
                                  core::Workers* workers, bool publishSurface) {
    if (!(dtYears > 0.0)) {
        statusOut = committed.lastGeologyStatus;
        return 0.0;
    }
    stagedOut = committed;
    const int savedHalvings = stagedOut.geologyPolicy.maxRetryHalvings;
    if (!allowRetryHalvings) stagedOut.geologyPolicy.maxRetryHalvings = 0;
    GeologicalStepBuffers buffers;
    statusOut = commitTransactionalStep(stagedOut, dtYears, workers, buffers, nullptr);
    stagedOut.geologyPolicy.maxRetryHalvings = savedHalvings;
    if (!statusOut.committed) return 0.0;
    stagedOut.nextStepYears = 0.0;
    stagedOut.pendingYears = 0.0;
    const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(stagedOut.time);
    stagedOut.mantle.dayHours = rot.dayHours;
    stagedOut.mantle.omega = rot.omegaRadPerSec;
    if (publishSurface) {
        publishSurfaceInternal(stagedOut, workers, statusOut.committedDtYears * astronomy::JulianYear);
    }
    return statusOut.committedDtYears;
}

double stageSingleGeologyStep(const Planet& committed, Planet& stagedOut, GeologyStepStatus& statusOut,
                              core::Workers* workers, bool publishSurface) {
    return stageSingleGeologyStepAtDt(
        committed, committed.nextStepYears, true, stagedOut, statusOut, workers, publishSurface);
}

double commitSingleGeologyStep(Planet& planet, core::Workers* workers, bool publishSurface) {
    Planet staged;
    GeologyStepStatus status{};
    const double committedYears = stageSingleGeologyStep(planet, staged, status, workers, publishSurface);
    if (committedYears <= 0.0) {
        planet.lastGeologyStatus = status;
        return 0.0;
    }
    std::swap(planet, staged);
    return committedYears;
}

bool advanceGeology(Planet& planet, double targetYears, core::Workers* workers,
                    const EvolutionProgressCallback& onProgress,
                    const std::atomic<bool>* cancel,
                    double* committedYearsOut) {
    bool changed = false;
    if (committedYearsOut) *committedYearsOut = 0.0;
    GeologicalStepBuffers buffers;
    const double startYears = planet.time;
    const auto report = [&] {
        if (!onProgress) return;
        onProgress({startYears, planet.time, targetYears, planet.climate.surfaceKelvin,
                    planet.state.magmaOceanClosed, planet.ocean.surfaceWater > 0.0, &planet});
    };
    report();
    while (true) {
        if (cancel && cancel->load(std::memory_order_relaxed)) {
            planet.lastGeologyStatus = {false, GeologyFailureReason::Cancelled, 0.0, 0.0, 0, 0.0, 0.0};
            planet.pendingYears = 0.0;
            const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
            planet.mantle.dayHours = rot.dayHours;
            planet.mantle.omega = rot.omegaRadPerSec;
            return changed;
        }
        const double savedNextStepYears = planet.nextStepYears;
        const double nextYears = ensureNextGeologyStepYears(planet, targetYears, workers);
        if (nextYears <= 0.0 || planet.time + nextYears > targetYears) break;
        const GeologyStepStatus status = commitTransactionalStep(planet, nextYears, workers, buffers, cancel);
        if (!status.committed) {
            planet.nextStepYears = savedNextStepYears;
            if (status.reason == GeologyFailureReason::Cancelled) {
                planet.pendingYears = 0.0;
                const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
                planet.mantle.dayHours = rot.dayHours;
                planet.mantle.omega = rot.omegaRadPerSec;
            } else if (changed) {
                const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
                planet.mantle.dayHours = rot.dayHours;
                planet.mantle.omega = rot.omegaRadPerSec;
            }
            return changed;
        }
        planet.nextStepYears = 0.0;
        planet.pendingYears = 0.0;
        if (committedYearsOut) *committedYearsOut += status.committedDtYears;
        changed = true;
        report();
    }
    planet.pendingYears = std::max(0.0, targetYears - planet.time);
    // Keep physical spin rate & solar day strictly tied to committed geological time so fresh,
    // cached, resumed, and stopped evolutions share identical Omega and climate forcing.
    const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
    planet.mantle.dayHours = rot.dayHours;
    planet.mantle.omega = rot.omegaRadPerSec;
    return changed;
}

} // namespace derivean::planet
