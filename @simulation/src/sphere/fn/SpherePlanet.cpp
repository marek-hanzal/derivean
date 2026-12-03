// Planet construction and geological clock (577 lines). Startup and live
// advancement share the same committed step and thermal limits.
#include "sphere/fn/SpherePlanet.hpp"
#include "weather/fn/Climate.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "radiation/type/HeatContext.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Hash.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "sphere/fn/PlanetWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "sphere/fn/PlanetEvolution.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "geomorphology/fn/AeolianWind.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "hydrology/fn/RiverWater.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/CoastErosion.hpp"
#include "ocean/fn/Marine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::sim {
namespace {

// A finer cadence resolves early cooling, magma-ocean quenching and ocean rainout smoothly.
constexpr double RapidCoolingStepYears = 0.025 * chronology::Myr;
constexpr double CoolingStepYears = 1.0 * chronology::Myr;
constexpr double SolidStepYears = 3.5 * chronology::Myr;
constexpr double MinCondensationStepYears = 1.0;
// Total planetary H2O inventory (~1.30 ocean masses): 1.335e18 m³ modern surface ocean
// (Eakins & Sharman 2010 / ETOPO1; cf. 1.332e18 m³ in Charette & Smith 2010) plus ~0.405e18 m³
// retained in mantle, hydrated crust, slabs, and escape (Hirschmann 2006).
constexpr double EarthOceanVolume = 1.74e18;
constexpr double PrimordialMaficDepth = 4500.0;      // m basalt-equivalent shallow liquid stock
constexpr double TotalBasaltInventory = 4.5e19;      // m³ finite mafic crust + upper mantle reservoir

void publishSurface(planet::Planet& planet, core::Workers* workers) {
    hydrology::drainRivers(planet);
    if (planet.ocean.marineCellM3.empty()) ocean::solveSeaLevel(planet);
    else ocean::publishMarineGeometry(planet);
    weather::updateMeanRain(planet, workers);
    hydrology::erodeSurface(planet, 0.0);
    // Circulation and mapped climate use the same heads that the player reads.
    // Authoritative crustal geotherm/digFloor are owned exclusively by runGeologicalStep
    // so publishSurface never mutates geological state read by future evolution steps.
    weather::finalizeClimate(planet, nullptr, workers);
    volcanism::locateVolcanicVents(planet);
    if (planet.ocean.surfaceWater > 0.0 && planet.landform && !planet.ocean.marineCellM3.empty()) {
        hydrology::RiverFunding riverFunding;
        hydrology::erodeSurface(planet, 0.0, {}, &riverFunding);
        hydrology::fillRivers(planet, riverFunding, 1.0, workers);
        if (planet.riverWater) ocean::publishMarineGeometry(planet, true);
    }
}

// Coupled hydro-isostatic flexure <-> standing-water fixed-point closure (Watts 2001):
// Under fixed ocean volume V, raising the seabed by dz shifts sea level by dS ~ dz, so
// uncoupled flexure at stale seaLevel oscillates with contraction factor -rho_w / (rho_a - rho_w)
// (~ -0.471). Damping seaLevel with omega = (rho_a - rho_w) / rho_a cancels the linear mode
// and converges max(|dS|, |delev|) < 0.5 m in 2-4 passes while always ending on settleWater
// to preserve exact (< 1e-12) water volume conservation.
template <typename SettleFn>
void equilibrateElevationAndWater(planet::Planet& planet, profile::StepProfile* prof, core::Workers* workers,
                                  bool settleNeeded, bool fastDrawdownFirst,
                                  const SettleFn& settleWater, bool skipFirstElevation = false) {
    const auto runElevation = [&] {
        profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
        isostasy::updateElevation(planet, workers);
    };
    if (!settleNeeded || planet.ocean.surfaceWater <= 0.0) {
        if (!skipFirstElevation) runElevation();
        if (settleNeeded) settleWater(fastDrawdownFirst);
        return;
    }
    constexpr int MaxHydroIsostaticIters = 4;
    constexpr double HydroTolM = 0.5;
    constexpr double RelaxationOmega = (petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity;
    static thread_local std::vector<uint8_t> prevWet;
    for (int iter = 0; iter < MaxHydroIsostaticIters; ++iter) {
        const double seaIn = planet.ocean.seaLevel;
        const bool hadOcean = seaIn != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == planet.topography.elevation.size();
        prevWet.assign(planet.ocean.oceanWet.begin(), planet.ocean.oceanWet.end());
        if (iter > 0 || !skipFirstElevation) runElevation();
        settleWater(iter == 0 && fastDrawdownFirst);
        const double seaOut = planet.ocean.seaLevel;
        if (seaOut == ocean::DryWaterLevel) break;
        const bool wetSame = (prevWet.size() == planet.ocean.oceanWet.size())
            && std::equal(prevWet.begin(), prevWet.end(), planet.ocean.oceanWet.begin());
        const double seaDelta = hadOcean ? std::abs(seaOut - seaIn) : (HydroTolM + 1.0);
        // When oceanWet is unchanged and |seaOut - seaIn| < HydroTolM, linearity of the
        // flexural operator bounds the remaining elevation residual by (rho_w/(rho_a-rho_w))*seaDelta
        // <= 0.471 * HydroTolM < 0.24 m without comparing against the previous geological step's bed.
        if (hadOcean && wetSame && seaDelta < HydroTolM) break;
        if (iter + 1 < MaxHydroIsostaticIters && hadOcean && seaDelta >= HydroTolM) {
            planet.ocean.seaLevel = std::fma(RelaxationOmega, seaOut - seaIn, seaIn);
        }
    }
}

struct MantleFeedbackScratch {
    std::vector<double> conductance, slabCooling, plateVelEast, plateVelNorth, crustalHeatFlux;
};

void runGeologicalStep(planet::Planet& planet, double dtYears, core::Workers* workers,
                       tectonics::TectonicsScratch* tectonicsScratch, spectral::SpectralWorkspace* spectralWs,
                       MantleFeedbackScratch& feedback) {
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->steps.fetch_add(1, std::memory_order_relaxed);
    hydrology::drainRivers(planet);
    const double previous = planet.time;
    const bool wasWet = planet.ocean.surfaceWater > 0.0;
    const double potential = planet.state.mantlePotentialKelvin;
    const double surface = planet.climate.surfaceKelvin;
    {
        profile::ScopedTimer timer(prof ? &prof->mantleUs : nullptr);
        tectonics::projectTectonicFeedbackToMantle(planet, mantle::mantleBoundaryDepth(potential, surface, mobileLidShareFor(planet)),
                                                   feedback.conductance, feedback.slabCooling,
                                                   &feedback.plateVelEast, &feedback.plateVelNorth,
                                                   &feedback.crustalHeatFlux, workers);
        // Lateral insulation of the solid lid starts when the magma ocean
        // has sealed. The liquid convection branch retains its own heat closure.
        mantle::MantleLidCooling cooling{{}, 0.0, potential, surface, planet.state.magmaOceanClosed, {}};
        if (planet.state.magmaOceanClosed) {
            cooling.conductance = feedback.conductance;
            cooling.contrastKelvin = potential - surface;
            cooling.crustalHeatFlux = feedback.crustalHeatFlux;
        }
        mantle::stepMantle(planet.mantle, cooling, feedback.slabCooling, previous, dtYears,
                           feedback.plateVelEast, feedback.plateVelNorth, spectralWs, workers);
    }
    {
        profile::ScopedTimer timer(prof ? &prof->heatPipesUs : nullptr);
        std::vector<magmatism::ProvinceEruption> eruptions;
        magmatism::stepHeatPipes(planet, dtYears, workers, &eruptions);
        magmatism::recordProvinceEruptions(planet, eruptions);
    }
    tectonics::LidHeat lidHeat{};
    {
        profile::ScopedTimer timer(prof ? &prof->planetHeatUs : nullptr);
        lidHeat = stepPlanetaryState(planet, dtYears, workers);
    }
    mantle::rescaleMantleStokesVelocity(planet.mantle, planet.state.mantlePotentialKelvin, planet.climate.surfaceKelvin);
    planet.time += dtYears;
    {
        std::vector<tectonics::MegathrustRupture> ruptures;
        tectonics::stepTectonics(planet, dtYears, lidHeat, workers, tectonicsScratch, &ruptures);
        for (const auto& rupture : ruptures) tectonics::recordMegathrustRupture(planet, rupture);
    }
    // Measure once per geological commit. Live weather ticks only read the summary.
    double peakLidSpeedSquared = 0.0;
    double rmsLidSpeedSum = 0.0, lidAreaSum = 0.0;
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
    const bool hasMarineAfter = std::any_of(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(),
                                            [](double v) { return v > 0.0; });
    if (planet.ocean.surfaceWater > 0.0 && (!wasWet || (!hasMarineAfter && planet.ledger.oceanSaltKg > 0.0))) {
        // The first liquid (or an ocean re-condensing over abyssal evaporite salt beds)
        // establishes a marine identity before basin settling.
        for (size_t i = 0; i < planet.ocean.marineCellM3.size(); ++i)
            planet.ocean.marineCellM3[i] += std::exchange(planet.hydrology.freshwaterCellM3[i], 0.0);
    }
    const auto settleWater = [&](bool fastDrawdown) {
        profile::ScopedTimer timer(prof ? &prof->seaLevelUs : nullptr);
        if (prof) prof->seaLevelCalls.fetch_add(1, std::memory_order_relaxed);
        if (!planet.ocean.marineCellM3.empty()) {
            if (fastDrawdown && ocean::settleMarineDrawdownFast(planet, false)) return;
            ocean::settleStandingWater(planet, false, false, workers);
        } else {
            ocean::solveSeaLevel(planet, false);
        }
    };
    equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
    {
        profile::ScopedTimer timer(prof ? &prof->climateUs : nullptr);
        weather::updateMeanRain(planet, workers);
    }
    tectonics::updateCrustGeotherm(planet, workers);
    const bool weathered = wasWet && planet.ocean.surfaceWater > 0.0;
    thread_local std::vector<hydrology::RiverExchange> stepRiverExchange;
    bool hasStepRiverExchange = false;
    bool postGeomChanged = false;
    if (weathered) {
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        // On a fully submerged ocean world (no dry land and no standing freshwater),
        // rivers and coastal wave erosion have no subaerial cells to act on, so avoid
        // repeating the expensive basin-settling and flexural elevation solves.
        bool hasDryOrFresh = planet.hydrology.freshwaterVolume > 0.0;
        if (!hasDryOrFresh) {
            for (size_t i = 0; i < planet.topography.elevation.size(); ++i) {
                const double head = ocean::marineLevelAt(planet, i);
                if (head == ocean::DryWaterLevel || planet.topography.elevation[i] >= head) {
                    hasDryOrFresh = true;
                    break;
                }
            }
        }
        if (hasDryOrFresh) {
            // Single analytical SPACE fluvial incision + coastal retreat pass per
            // geological step (<= 3.5 Myr), avoiding 3x redundant serial Priority-Flood,
            // flexural CG, and FSM basin solves while also eliminating sub-stepped
            // shore-platform sqrt(t) erosion inflation.
            const double priorEroded = planet.ledger.eroded;
            const double priorFresh = planet.hydrology.freshwaterVolume;
            const double priorSurf = planet.ocean.surfaceWater;
            stepRiverExchange.assign(size_t(planet.grid->cells), hydrology::RiverExchange{});
            {
                profile::ScopedTimer timer(prof ? &prof->riversUs : nullptr);
                hydrology::erodeSurface(planet, dtYears, stepRiverExchange);
            }
            for (size_t i = 0; i < stepRiverExchange.size(); ++i) {
                for (size_t k = 0; k < 4; ++k) planet.hydrology.landformExchange[i].removedM3[k] += stepRiverExchange[i].removedM3[k];
                for (size_t k = 0; k < 2; ++k) planet.hydrology.landformExchange[i].depositedM3[k] += stepRiverExchange[i].depositedM3[k];
            }
            hasStepRiverExchange = true;
            {
                profile::ScopedTimer timer(prof ? &prof->coastsUs : nullptr);
                ocean::erodeCoasts(planet, dtYears, workers, planet.hydrology.landformExchange);
            }
            geomorphology::AeolianWindStep wind{};
            {
                profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
                wind = geomorphology::transportSand(planet, dtYears, true, workers, planet.hydrology.landformExchange);
            }
            const bool eroded = (planet.ledger.eroded != priorEroded) || wind.moved;
            if (eroded) {
                profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
                isostasy::updateElevation(planet, workers);
                postGeomChanged = true;
            }
            // Run seafloor hydrothermal hydration before the post-erosion hydro-isostatic
            // closure so both crust mass redistribution and ocean drawdown share one loop.
            const double beforeHydration = planet.ocean.surfaceWater;
            {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planet, dtYears, workers);
            }
            if (eroded || priorFresh > 0.0 || planet.hydrology.freshwaterVolume != priorFresh
                || planet.ocean.surfaceWater != priorSurf || planet.ocean.surfaceWater != beforeHydration) {
                equilibrateElevationAndWater(planet, prof, workers, true,
                                             !eroded && priorFresh == 0.0 && planet.hydrology.freshwaterVolume == 0.0,
                                             settleWater, true);
            }
        } else {
            std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
            std::fill(planet.hydrology.riverLevel.begin(), planet.hydrology.riverLevel.end(), ocean::DryWaterLevel);
            const double beforeHydration = planet.ocean.surfaceWater;
            {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planet, dtYears, workers);
            }
            if (planet.ocean.surfaceWater != beforeHydration)
                equilibrateElevationAndWater(planet, prof, workers, true, true, settleWater, true);
        }
    } else {
        std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        geomorphology::AeolianWindStep wind{};
        {
            profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
            wind = geomorphology::transportSand(planet, dtYears, false, workers, planet.hydrology.landformExchange);
        }
        if (wind.moved) {
            equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
            postGeomChanged = true;
        }
    }
    // Pass dtYears on both weathered intervals and dry intervals (so hot dry Urey thermal
    // decarbonation > 900 K executes while PlanetCarbon skips ocean chemistry when water == 0);
    // the first wet condensation endpoint (!wasWet && surfaceWater > 0) still passes 0.0 so
    // CO2 dissolves without fabricating past wet weathering during the dry interval.
    const double carbonDtYears = (weathered || planet.ocean.surfaceWater <= 0.0) ? dtYears : 0.0;
    {
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        carbon::stepCarbon(planet, carbonDtYears, workers,
                         hasStepRiverExchange ? std::span<const hydrology::RiverExchange>(stepRiverExchange)
                                              : std::span<const hydrology::RiverExchange>{});
    }
    // Erosion and chemistry for the elapsed interval precede its arrivals.
    bool impacted = false;
    {
        profile::ScopedTimer timer(prof ? &prof->impactsUs : nullptr);
        impacted = impacts::stepPlanetaryImpacts(planet, previous, planet.time, workers);
    }
    if (impacted) {
        equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
        postGeomChanged = true;
        {
            profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
            carbon::stepCarbon(planet, 0.0, workers);
        }
    }
    if (postGeomChanged) tectonics::updateCrustGeotherm(planet, workers);
    if (!planet.ocean.marineCellM3.empty() && (planet.ocean.surfaceWater > 0.0 || wasWet)) {
        profile::ScopedTimer timer(prof ? &prof->publishMarineUs : nullptr);
        ocean::publishMarineGeometry(planet, false);
    }
    {
        profile::ScopedTimer timer(prof ? &prof->landformUs : nullptr);
        geomorphology::advanceLandform(planet, workers, dtYears, weathered);
    }
}

double condensationStepYears(const planet::Planet& planet, double maxYears, core::Workers* workers) {
    // Use the column solve to limit steps across rapid cooling, magma-ocean quenching
    // and volatile condensation. The decision uses only committed state, never target age.
    if (maxYears <= MinCondensationStepYears) return maxYears;
    // Small absolute inventory changes already alter the first shoreline.
    // Once there is a sea, bound the change relative to its own volume.
    const double relativeLiquid = 0.08 * planet.ocean.surfaceWater;
    const double liquidBudget = std::max(1.0e-4 * planet.ledger.waterInventory, relativeLiquid);
    const double vaporBudget = 2.0 * std::max(0.01 * planet.ledger.waterInventory, relativeLiquid);
    constexpr double MaxTempStepK = 45.0;
    const double meltBefore = planet.state.equilibratingMeltKgM2;
    const double meltBudget = std::max(0.08 * meltBefore, 1.0e5);
    const auto lid = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM, workers);
    const radiation::HeatContext heatCtx = planetHeatContext(planet);
    // Build the halving ladder maxYears * 2^(-k) > MinCondensationStepYears once and
    // binary-search k when maxYears exceeds budgets, reusing the initial cloud deck.
    std::array<double, 48> ladder{};
    int count = 0;
    for (double y = maxYears; y > MinCondensationStepYears && count < int(ladder.size()); y *= 0.5)
        ladder[size_t(count++)] = y;
    radiation::PlanetClouds cachedClouds;
    bool hasCachedClouds = false;
    planet::Planet thermal;
    const auto withinBudget = [&](double years) {
        thermal.state = planet.state;
        thermal.ledger = planet.ledger;
        thermal.carbon = planet.carbon;
        thermal.ocean.surfaceWater = planet.ocean.surfaceWater;
        thermal.climate.surfaceKelvin = planet.climate.surfaceKelvin;
        thermal.ocean.salinity = planet.ocean.salinity;
        // Carry the committed heat flux as the local predictor. The step then
        // obtains its own melt transport and crystallization from spatial state.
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

bool advanceGeology(planet::Planet& planet, double targetYears, core::Workers* workers,
                    const EvolutionProgressCallback& onProgress = {},
                    const std::atomic<bool>* cancel = nullptr) {
    bool changed = false;
    tectonics::TectonicsScratch tectonicsScratch;
    spectral::SpectralWorkspace spectralWs;
    MantleFeedbackScratch feedbackScratch;
    const double startYears = planet.time;
    const auto report = [&] {
        if (!onProgress) return;
        onProgress({startYears, planet.time, targetYears, planet.climate.surfaceKelvin,
                    planet.state.magmaOceanClosed, planet.ocean.surfaceWater > 0.0, &planet});
    };
    report();
    while (true) {
        if (cancel && cancel->load(std::memory_order_relaxed)) return changed;
        const double remaining = targetYears - planet.time;
        if (planet.nextStepYears <= 0.0) {
            const bool steamReservoir = vaporWaterVolume(planet) > 0.01 * planet.ledger.waterInventory;
            const double qMantle = std::max(0.0, planet.state.mantleHeatFlux);
            const bool rapidlyCooling = qMantle > 1.0;
            // Continuous thermal step transition from rapid magma-ocean cooling (0.025 Myr)
            // through early Hadean cooling (1 Myr) to solid-mantle evolution (3.5 Myr) with no cliff.
            const double thermalStep = qMantle > 0.0
                ? std::clamp(CoolingStepYears / (4.0 * qMantle), RapidCoolingStepYears, SolidStepYears)
                : SolidStepYears;
            double nominal = std::min(steamReservoir ? CoolingStepYears : SolidStepYears, thermalStep);
            // Bound the outer mechanical clock by characteristic plate speed (capped at 3x RMS
            // and 0.75 m/yr) so a single transient trench/rift spike never collapses global dt;
            // local advection and subduction already substep up to CFL <= 0.5 in stepSphereTectonics.
            const double rmsBound = planet.lid.rmsLidSpeedMPerYear > 0.0
                ? 3.0 * planet.lid.rmsLidSpeedMPerYear
                : planet.lid.peakLidSpeedMPerYear;
            const double cappedLidPeak = std::min({planet.lid.peakLidSpeedMPerYear, rmsBound, 0.75});
            const double peakSpeed = std::max(planet.mantle.peakSpeed, cappedLidPeak);
            if (peakSpeed > 0.0) {
                // Keep each committed mechanical step within both the mantle spectral
                // half-wavelength and twice the trench-to-arc transit distance (2 * 227.5 km;
                // Syracuse & Abers 2006) so slabs, faults, and uplift-erosion stay coupled.
                // Local crust transport substeps to CFL <= 0.5 inside stepSphereTectonics.
                const double spectralSpan = std::numbers::pi * geometry::PlanetRadius / (planet.mantle.spectralBasis().truncation + 1);
                const double cflSpanM = std::min(spectralSpan, 2.0 * petrology::SlabArcOffsetM);
                nominal = std::min(nominal, cflSpanM / peakSpeed);
            }
            const bool outgassing = planet.state.equilibratingMeltKgM2 > 0.0 && !planet.state.magmaOceanClosed;
            const bool adaptive = steamReservoir || outgassing || rapidlyCooling;
            // Ordinary weather frames advance fractions of a year. The
            // spatial predictor is only needed when a geological step can fit.
            const double minimum = adaptive ? std::min(nominal, MinCondensationStepYears) : nominal;
            if (remaining < minimum) break;
            if (adaptive) {
                profile::StepProfile* prof = profile::activeProfile();
                profile::ScopedTimer timer(prof ? &prof->condensationUs : nullptr);
                planet.nextStepYears = condensationStepYears(planet, nominal, workers);
            } else {
                planet.nextStepYears = nominal;
            }
        }
        if (remaining < planet.nextStepYears) break;
        runGeologicalStep(planet, planet.nextStepYears, workers, &tectonicsScratch, &spectralWs, feedbackScratch);
        planet.nextStepYears = 0.0;
        changed = true;
        report();
    }
    planet.pendingYears = targetYears - planet.time;
    const double siderealSec = std::max(14400.0, astronomy::deepTimeAt(targetYears).siderealDay);
    const double solarSec = std::max(14400.0, astronomy::solarDay(siderealSec));
    planet.mantle.dayHours = solarSec / 3600.0;
    planet.mantle.omega = 2.0 * std::numbers::pi / siderealSec;
    return changed;
}

} // namespace

void publishSpherePlanetSurface(planet::Planet& planet, core::Workers* workers) {
    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer timer(prof ? &prof->publishSurfaceUs : nullptr);
    publishSurface(planet, workers);
}

bool stepSpherePlanet(planet::Planet& planet, double dtYears) {
    const double target = planet.time + planet.pendingYears + dtYears;
    if (!(dtYears > 0.0) || !std::isfinite(target) || !advanceGeology(planet, target, nullptr)) return false;
    publishSurface(planet, nullptr);
    return true;
}

planet::Planet evolveSpherePlanet(uint64_t seed, double time, int icoLevel, core::Workers* workers,
                                const EvolutionProgressCallback& onProgress,
                                const std::atomic<bool>* cancel) {
    planet::Planet planet;
    planet.seed = seed;
    planet.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(impacts::seedPrimordialImpactors(seed));
    planet.primitiveSilicaMassFraction = petrology::seedPrimitiveSilica(seed);
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(icoLevel));
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);

    // The molten surface has a uniform mafic inventory and no rigid continents.
    planet.mantle = mantle::makeMantle(seed);
    {
        const spectral::SpectralBasis& mb = planet.mantle.spectralBasis();
        auto samples = std::make_shared<std::vector<mantle::MantleInterpolation>>();
        samples->reserve(n);
        for (geometry::Vec3 centre : grid.centre) samples->push_back(mantle::mantleInterpolation(mb, centre));
        planet.mantleCellSamples = std::move(samples);

        auto surfSamples = std::make_shared<std::vector<grid::TriangleSample>>();
        surfSamples->reserve(size_t(mb.nLat) * size_t(mb.nLon));
        int32_t hint = -1;
        for (int j = 0; j < mb.nLat; ++j) {
            const double cosLat = mb.cosLat[size_t(j)];
            for (int i = 0; i < mb.nLon; ++i) {
                const geometry::Vec3 u{cosLat * mb.cosLon[size_t(i)], cosLat * mb.sinLon[size_t(i)], mb.mu[size_t(j)]};
                const grid::TriangleSample sample = grid::locateTriangle(grid, u, hint);
                surfSamples->push_back(sample);
                hint = sample.v[0];
            }
        }
        planet.mantleSurfaceSamples = std::move(surfSamples);
    }
    planet.tectonics.damage.assign(n, 0.0f);
    planet.tectonics.faultPlasticSlipM.assign(n, 0.0f);
    planet.tectonics.slabBasalt.resize(n);
    planet.crust.felsic.assign(n, 0.0);
    planet.crust.primordialMafic.resize(n);
    planet.crust.basalt.assign(n, 0.0);
    planet.lid.solidLid.assign(n, 0.0f);
    planet.crust.cratonKeel.assign(n, 0.0f);
    planet.crust.sediment.assign(n, 0.0);
    planet.crust.basaltSediment.assign(n, 0.0);
    planet.crust.crustAge.assign(n, 0.0f);
    planet.crust.meltTime.assign(n, 0.0f);
    planet.crust.magmaShare.assign(n, 1.0f);
    planet.lid.viscosity.assign(n, 1.0f);
    planet.lid.velocity.assign(n, geometry::Vec3{});
    planet.lid.divergence.assign(n, 0.0f);
    planet.lid.strainRate.assign(n, 0.0f);
    planet.lid.shearRate.assign(n, 0.0f);
    planet.mantleTemp.assign(n, 0.0f);
    planet.crust.basement.assign(n, petrology::Basement::Primordial);
    planet.topography.elevation.assign(n, 0.0f);
    planet.ocean.marineCellM3.assign(n, 0.0);
    planet.hydrology.freshwaterCellM3.assign(n, 0.0);
    planet.ocean.oceanWet.assign(n, 0);
    planet.ocean.oceanMask.assign(n, 1.0f);
    planet.topography.macroGrad.assign(n, geometry::Vec3{});
    planet.crust.crust.assign(n, 0.0f);
    planet.climate.temperature.assign(n, 1800.0f);
    planet.climate.precipitation.assign(n, 0.0f);
    planet.crust.geotherm.assign(n, 0.06f);
    planet.crust.digFloor.assign(n, 3000.0f);
    planet.hydrology.riverDischarge.assign(n, 0.0f);
    planet.ocean.oceanCurrent.assign(n, geometry::Vec3{});
    planet.ocean.seaSurfaceTemp.assign(n, 271.35f);
    planet.ocean.oceanSalinity.assign(n, 0.0f);
    planet.ocean.oceanUpwelling.assign(n, 0.0f);
    planet.ocean.seaIce.assign(n, 0.0f);

    planet.ledger.waterInventory = EarthOceanVolume * core::ranged(core::hash(core::stream(seed, 0x57415452), 1), 0.96, 1.04);
    // Post-Theia Year Zero has no pre-existing continental granite bank; all felsic
    // crust differentiates physically from basaltic protocrust via felsicFromBasalt.
    planet.ledger.initialFelsic = 0.0;
    planet.ledger.interiorFelsic = 0.0;
    double primordialMafic = 0.0;
    for (size_t i = 0; i < n; ++i) {
        planet.crust.primordialMafic[i] = PrimordialMaficDepth * grid.area[i];
        primordialMafic += planet.crust.primordialMafic[i];
    }
    planet.ledger.initialBasalt = TotalBasaltInventory;
    planet.ledger.interiorBasalt = TotalBasaltInventory - primordialMafic;

    seedInitialPlanetaryState(planet);
    mantle::refreshMantleStokesVelocity(planet.mantle, planet.state.mantlePotentialKelvin, planet.climate.surfaceKelvin);
    tectonics::stepTectonics(planet, 0.0, {}, workers);
    isostasy::updateElevation(planet, workers);
    ocean::solveSeaLevel(planet, false);
    weather::updateMeanRain(planet, workers);
    tectonics::updateCrustGeotherm(planet, workers);
    advanceGeology(planet, std::isfinite(time) ? std::max(0.0, time) : 0.0, workers, onProgress, cancel);
    if (!cancel || !cancel->load(std::memory_order_relaxed)) publishSurface(planet, workers);
    return planet;
}

planet::Planet seekSpherePlanet(const planet::Planet& checkpoint, double time, core::Workers* workers,
                              const EvolutionProgressCallback& onProgress,
                              const std::atomic<bool>* cancel) {
    if (!std::isfinite(time) || time < checkpoint.time)
        return evolveSpherePlanet(checkpoint.seed, time, checkpoint.grid->level, workers, onProgress, cancel);

    planet::Planet planet = checkpoint;
    advanceGeology(planet, time, workers, onProgress, cancel);
    if (!cancel || !cancel->load(std::memory_order_relaxed)) publishSurface(planet, workers);
    return planet;
}

} // namespace derivean::sim
