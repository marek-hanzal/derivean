// Magmatic emplacement (349 lines). Mass, enthalpy and volatiles use the same
// column update and share its deterministic reductions.
#include "sphere/fn/SphereHeatPipes.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "material/definition/Granite.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/MagmaticWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereCrustMelt.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereMeltSupply.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace derivean::sim {
namespace {

// Lourenço et al. (2020), section 2.2, credits/planet.md. The intrusive
// end member of their experiments gives a hot basal layer even on a cold lid.
constexpr double IntrusiveShare = 0.90;
constexpr double ThermalDiffusivity = 1e-6; // m²/s for silicate rock, Turcotte & Schubert (2014)

MagmaticStock coolStock(MagmaticStock& stock, const MagmaticStock& incoming,
                        double depth, double surfaceKelvin, double seconds,
                        double solidus = PrimordialSolidusK) {
    if (stock.volume <= 0.0 && incoming.volume <= 0.0) return {};
    // First conductive mode of a layer cooled through its upper face. The
    // Stefan number reduces the rate to pay the silicate latent heat.
    const double sensible = SilicateHeatCapacity * std::max(0.0, solidus - surfaceKelvin);
    const double stefan = sensible / (sensible + SilicateFusionJkg);
    const double mode = std::numbers::pi / (2.0 * depth);
    const double interval = stefan > 0.0 ? seconds * ThermalDiffusivity * stefan * mode * mode : 0.0;
    const double cooled = interval > 0.0 ? -exact::expm1(-interval) : 0.0;
    // An eruption supplies melt throughout the interval. Integrate uniform
    // input into the decaying stock so it cools for less time than old melt.
    const double arrivingLiquid = interval > 0.0 ? std::min(1.0, cooled / interval) : 1.0;
    const MagmaticStock solid{cooled * stock.volume + (1.0 - arrivingLiquid) * incoming.volume,
                              cooled * stock.enthalpy + (1.0 - arrivingLiquid) * incoming.enthalpy};
    stock = {(1.0 - cooled) * stock.volume + arrivingLiquid * incoming.volume,
             (1.0 - cooled) * stock.enthalpy + arrivingLiquid * incoming.enthalpy,
             stock.water + incoming.water};
    return solid;
}

double exsolveWater(MagmaticStock& melt, MagmaticStock& crystals, double pressure, double density, double partition) {
    if (melt.water <= 0.0) return 0.0;
    const auto water = partitionMagmaticWater(melt.water, melt.volume * density, crystals.volume * density,
                                              pressure, partition);
    melt.water = water.melt;
    crystals.water = water.rock;
    return water.fluid;
}

MagmaticStock remeltBasalt(const MagmaticStock& cooling, double layerVolume, double surfaceKelvin) {
    // Heat below the solidus leaves through the lid. Superheat above it can
    // melt the neighbouring host. Charge the new melt's full enthalpy above
    // the same surface reference as the arriving magma.
    const double rockEnthalpy = BasaltDensity * (SilicateFusionJkg
        + SilicateHeatCapacity * std::max(0.0, PrimordialSolidusK - surfaceKelvin));
    const double superheat = std::max(0.0, cooling.enthalpy - cooling.volume * rockEnthalpy);
    const double melted = std::min(layerVolume, superheat / rockEnthalpy);
    return {melted, melted * rockEnthalpy};
}

struct MeltTransfer {
    double heatAtSurface{};
    double heatToMantle{};
    double volumeToMantle{};
    double felsicToMantle{};
    double lidVolumeMelted{};
    double felsicMade{};
    double waterMelted{};
    double waterCrystallized{};
    double waterExsolved{};
    double waterToMantle{};
    double waterInMagma{};
    double carbonExsolved{};
    bool molten{};
};

} // namespace

void stepSphereHeatPipes(SpherePlanet& planet, double dtYears, Workers* workers) {
    if (dtYears <= 0.0) return;
    planet.state.heatPipeFlux = 0.0;
    planet.state.magmaExtractionFlux = 0.0;
    planet.state.volcanicExtrusionKgM2s = 0.0;
    planet.volcanicFeed.clear();
    const bool canExtract = planet.state.lithosphereM > 0.0 && planet.ledger.interiorBasalt > 0.0;
    const auto arc = std::exchange(planet.tectonics.arcSupply, {});
    if (!canExtract && planet.magmaticCrust.empty()) return;

    const auto& mantle = planet.mantle;
    const auto& samples = *planet.mantleCellSamples;
    const auto& grid = *planet.grid;
    const int cells = grid.cells;
    constexpr double planetArea = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
    constexpr int CellsPerBlock = 2048;
    const int blocks = (cells + CellsPerBlock - 1) / CellsPerBlock;
    // Both reductions use fixed spatial blocks and a fixed merge order.
    const auto forBlocks = [&](const auto& work) {
        const auto range = [&](int begin, int end) {
            for (int block = begin; block < end; ++block) {
                const int first = block * CellsPerBlock;
                work(block, first, std::min(first + CellsPerBlock, cells));
            }
        };
        if (workers && blocks > 1) workers->parallelFor(blocks, range);
        else range(0, blocks);
    };
    std::vector<MeltSupply> arrival(size_t(cells), MeltSupply{});
    std::vector<MeltSupply> demand(size_t(blocks), MeltSupply{});
    if (canExtract) {
        forBlocks([&](int block, int begin, int end) {
            auto& total = demand[block];
            for (int i = begin; i < end; ++i) {
                const auto supply = mantleMeltSupply(planet, i, arc.empty() ? ArcSupply{} : arc[i], dtYears);
                arrival[i] = supply;
                total.magma.volume += supply.magma.volume;
                total.magma.enthalpy += supply.magma.enthalpy;
                total.waterSourceVolume += supply.waterSourceVolume;
            }
        });
    }
    MeltSupply requested;
    for (const auto& part : demand) {
        requested.magma.volume += part.magma.volume;
        requested.magma.enthalpy += part.magma.enthalpy;
        requested.waterSourceVolume += part.waterSourceVolume;
    }
    if (requested.magma.volume <= 0.0 && planet.magmaticCrust.empty()) return;

    // Moore and Webb (2013), credits/planet.md. The same finite melt supplies
    // both the volume of incoming rock and the transported heat.
    const double extracted = std::min(planet.ledger.interiorBasalt, requested.magma.volume);
    const double fraction = requested.magma.volume > 0.0 ? extracted / requested.magma.volume : 0.0;
    const double potential = planet.state.mantlePotentialKelvin;
    const double mantleMass = planetArea * (mantleSolidMassKgM2(potential) + mantleMeltMassKgM2(potential));
    const double extrusiveCarbonPerSourceVolume = fraction * (1.0 - IntrusiveShare)
        * planet.carbon.mantleMol * BasaltDensity / mantleMass;
    // Each reacting parcel samples the bulk mantle water concentration.
    // Batch partition weights the processed mass by its local degree of melting.
    const double mantleWaterShare = std::min(1.0, fraction * requested.waterSourceVolume * BasaltDensity / mantleMass);
    const double drawnDissolved = planet.ledger.dissolvedWater * mantleWaterShare;
    const double drawnTrapped = planet.ledger.trappedWater * mantleWaterShare;
    const double waterPerSourceVolume = requested.waterSourceVolume > 0.0
        ? (drawnDissolved + drawnTrapped) / requested.waterSourceVolume : 0.0;
    const double erupted = extracted * (1.0 - IntrusiveShare);
    const double seconds = dtYears * JulianYear;
    const double diffusionDepth = std::sqrt(ThermalDiffusivity * seconds);
    planet.magmaticCrust.resize(cells);
    if (erupted > 0.0) planet.volcanicFeed.resize(cells);
    if (planet.alteredCrust.empty() && (waterPerSourceVolume > 0.0 || planet.ledger.magmaticWater > 0.0))
        planet.alteredCrust.resize(cells);
    std::vector<MeltTransfer> transfers(size_t(blocks), MeltTransfer{});
    std::vector<double> waterAtVent(planet.marineCellM3.size());
    forBlocks([&](int block, int begin, int end) {
        auto& transfer = transfers[block];
        for (int i = begin; i < end; ++i) {
            auto& hot = planet.magmaticCrust[i];
            const double depth = planet.solidLid[i];
            if (depth <= 0.0) {
                transfer.volumeToMantle += hot.intrusion.volume + hot.lava.volume;
                transfer.felsicToMantle += hot.felsic.volume;
                transfer.heatToMantle += hot.intrusion.enthalpy + hot.lava.enthalpy + hot.felsic.enthalpy;
                transfer.waterToMantle += hot.intrusion.water + hot.lava.water + hot.felsic.water;
                hot = {};
                continue;
            }
            const double volume = fraction * arrival[i].magma.volume;
            const double enthalpy = fraction * arrival[i].magma.enthalpy;
            const double water = waterPerSourceVolume * arrival[i].waterSourceVolume;
            if (volume <= 0.0 && hot.intrusion.volume <= 0.0 && hot.lava.volume <= 0.0 && hot.felsic.volume <= 0.0) continue;
            const MagmaticStock intrusive{volume * IntrusiveShare, enthalpy * IntrusiveShare, water * IntrusiveShare};
            const MagmaticStock extrusive{volume - intrusive.volume, enthalpy - intrusive.enthalpy, water - intrusive.water};
            if (extrusive.volume > 0.0) {
                const double arcVolume = extrusive.volume * (arrival[i].arcVolume / arrival[i].magma.volume);
                planet.volcanicFeed[i] = {extrusive.volume / seconds, arcVolume / seconds};
            }
            const double surfacePressure = sphereSurfaceOverburden(planet, size_t(i));
            const double lavaCarbonCapacityPerM3 = BasaltDensity * basaltCarbonCapacityMolPerKg(surfacePressure);
            transfer.carbonExsolved += std::max(0.0, arrival[i].carbonSourceVolume * extrusiveCarbonPerSourceVolume
                - extrusive.volume * lavaCarbonCapacityPerM3);
            const double anomaly = interpolateMantle(samples[i], mantle.temp);
            const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * anomaly;
            const double area = grid.area[i];
            const double lavaDepth = (hot.lava.volume + 0.5 * extrusive.volume) / area;
            const double felsicCover = planet.felsic[i];
            const double felsicMeltDepth = hot.felsic.volume / area;
            const double sedimentCover = sedimentVolume(planet, i);
            const double basaltTop = (felsicCover + sedimentCover) / area + lavaDepth;
            const double coverMass = (felsicCover * FelsicDensity + sedimentCover * SedimentDensity) / area
                                   + lavaDepth * BasaltDensity;
            const double basaltBottom = basaltTop + planet.basalt[i] / area;
            auto* alteration = planet.alteredCrust.empty() ? nullptr : &planet.alteredCrust[i];
            // Match the terrain column order. Felsic melt sits below solid
            // basalt and above the incoming mafic intrusion and dense residue.
            const double felsicBottom = basaltBottom + felsicMeltDepth;
            const double emplacementDepth = felsicBottom > 0.0 ? std::min(depth, felsicBottom) : depth;
            auto crystallizedIntrusion = coolStock(hot.intrusion, intrusive, emplacementDepth, localSurface, seconds);
            auto crystallizedLava = coolStock(hot.lava, extrusive, lavaDepth, localSurface, seconds);
            auto crystallizedFelsic = coolStock(hot.felsic, {}, basaltBottom + 0.5 * felsicMeltDepth,
                                               localSurface, seconds, definition::Granite.solidus);
            const double contact = std::min(emplacementDepth, basaltBottom);
            const double gap = emplacementDepth - contact;
            const double reach = std::max(0.0, diffusionDepth - gap);
            const auto reaction = meltHydratedCrust(planet, i, crystallizedIntrusion,
                                                   {basaltTop, contact, gap, coverMass, surfacePressure}, diffusionDepth, localSurface,
                                                   planet.state.mantlePotentialKelvin + anomaly);
            crystallizedIntrusion.enthalpy -= reaction.felsic.enthalpy + reaction.conductedHeat;
            hot.felsic.volume += reaction.felsic.volume;
            hot.felsic.enthalpy += reaction.felsic.enthalpy;
            hot.felsic.water += reaction.releasedWater;
            transfer.felsicMade += reaction.felsic.volume;
            transfer.waterMelted += reaction.releasedWater;
            // Only the basalt inside the lid and within thermal reach of the
            // intrusion can melt. Return that rock and its enthalpy to the
            // hot stock before publishing the through-lid surface release.
            const double layer = area * std::clamp(contact - basaltTop, 0.0, reach);
            const auto basalMelt = remeltBasalt(crystallizedIntrusion,
                                               std::min(planet.basalt[i], layer), localSurface);
            if (alteration && basalMelt.volume > 0.0) {
                const double remelted = cutCrustWater(*alteration, area, planet.basalt[i], basalMelt.volume, CrustSide::Base);
                hot.intrusion.water += remelted;
                transfer.waterMelted += remelted;
            }
            planet.basalt[i] -= basalMelt.volume;
            hot.intrusion.volume += basalMelt.volume;
            hot.intrusion.enthalpy += basalMelt.enthalpy;
            if (hot.intrusion.water > 0.0 || hot.lava.water > 0.0 || hot.felsic.water > 0.0) {
                const double aboveBasalt = basaltTop > 0.0 ? std::min(1.0, emplacementDepth / basaltTop) * coverMass : 0.0;
                const double aboveIntrusion = aboveBasalt + BasaltDensity * std::max(0.0, contact - basaltTop)
                                            + FelsicDensity * std::clamp(emplacementDepth - basaltBottom, 0.0, felsicMeltDepth)
                                            + MantleDensity * std::max(0.0, emplacementDepth - felsicBottom);
                const double aboveFelsic = (FelsicDensity * (felsicCover + crystallizedFelsic.volume + 0.5 * hot.felsic.volume)
                    + BasaltDensity * (planet.basalt[i] + crystallizedIntrusion.volume + crystallizedLava.volume + hot.lava.volume)
                    + SedimentDensity * sedimentCover) / area;
                double released = exsolveWater(hot.intrusion, crystallizedIntrusion,
                    surfacePressure + Gravity * aboveIntrusion, BasaltDensity, MaficCrystalWaterPartition);
                released += exsolveWater(hot.lava, crystallizedLava,
                    surfacePressure, BasaltDensity, MaficCrystalWaterPartition);
                // The reduced felsic mineral assemblage has no bound-water carrier.
                released += exsolveWater(hot.felsic, crystallizedFelsic,
                    surfacePressure + Gravity * aboveFelsic, FelsicDensity, 0.0);
                transfer.waterExsolved += released;
                if (!waterAtVent.empty()) waterAtVent[i] = released;
                transfer.waterInMagma += hot.intrusion.water + hot.lava.water + hot.felsic.water;
            }
            // This transfer can remove support by basal melting. The
            // Stefan front owns growth that adds pristine solid lid.
            planet.solidLid[i] = float(std::max(0.0, depth - basalMelt.volume / area));
            transfer.lidVolumeMelted += (depth - planet.solidLid[i]) * area;
            if (planet.solidLid[i] <= 0.0f && !planet.tectonics.damage.empty()) planet.tectonics.damage[i] = 0.0f;
            transfer.heatAtSurface += crystallizedIntrusion.enthalpy - basalMelt.enthalpy
                                    + crystallizedLava.enthalpy + crystallizedFelsic.enthalpy + reaction.conductedHeat;
            transfer.molten |= hot.intrusion.volume > 0.0 || hot.lava.volume > 0.0 || hot.felsic.volume > 0.0;
            const double solid = crystallizedIntrusion.volume + crystallizedLava.volume;
            if (solid > 0.0 || crystallizedFelsic.volume > 0.0) {
                const double oldBasalt = planet.basalt[i];
                planet.basalt[i] += solid;
                planet.felsic[i] += crystallizedFelsic.volume;
                if (solid > 0.0) planet.crustAge[i] *= float(oldBasalt / planet.basalt[i]);
                if (alteration) {
                    buryCrustWater(*alteration, area, crystallizedLava.volume);
                    alteration->shallowWater += crystallizedLava.water;
                    double& hostWater = emplacementDepth <= CrustHydrationDepthM ? alteration->shallowWater : alteration->buriedWater;
                    hostWater += crystallizedIntrusion.water;
                    transfer.waterCrystallized += crystallizedLava.water + crystallizedIntrusion.water;
                }
            }
            if (extrusive.volume > 0.05 * area) {
                planet.meltTime[i] = float(planet.time + dtYears);
                if (fraction * (1.0 - IntrusiveShare) * arrival[i].arcVolume > 0.05 * area) {
                    planet.basement[i] = Basement::Arc;
                } else if (planet.basement[i] == Basement::Arc) {
                    planet.basement[i] = Basement::Oceanic;
                }
            }
        }
    });

    double surfaceRelease = 0.0, recycledHeat = 0.0, recycledVolume = 0.0, recycledFelsic = 0.0;
    double meltedLidVolume = 0.0, felsicMade = 0.0;
    double waterMelted = 0.0, waterCrystallized = 0.0, waterExsolved = 0.0, waterToMantle = 0.0, waterInMagma = 0.0;
    double carbonExsolved = 0.0;
    bool hasMelt = false;
    for (const auto& transfer : transfers) {
        surfaceRelease += transfer.heatAtSurface;
        recycledHeat += transfer.heatToMantle;
        recycledVolume += transfer.volumeToMantle;
        recycledFelsic += transfer.felsicToMantle;
        meltedLidVolume += transfer.lidVolumeMelted;
        felsicMade += transfer.felsicMade;
        waterMelted += transfer.waterMelted;
        waterCrystallized += transfer.waterCrystallized;
        waterExsolved += transfer.waterExsolved;
        waterToMantle += transfer.waterToMantle;
        waterInMagma += transfer.waterInMagma;
        carbonExsolved += transfer.carbonExsolved;
        hasMelt |= transfer.molten;
    }
    if (!hasMelt) planet.magmaticCrust.clear();
    planet.ledger.interiorBasalt += recycledVolume - extracted;
    planet.ledger.interiorFelsic += recycledFelsic;
    planet.ledger.felsicFromBasalt += felsicMade;
    planet.ledger.differentiated += felsicMade;
    planet.ledger.dissolvedWater += waterToMantle - drawnDissolved;
    planet.ledger.trappedWater -= drawnTrapped;
    planet.ledger.boundWater += waterCrystallized;
    releaseBoundWater(planet, waterMelted, CrustWaterDestination::Magma);
    // Vapor is inferred from the global inventory. Reconcile this transfer
    // independently so a loss in a magmatic column cannot appear as vapor.
    const double available = planet.ledger.magmaticWater + drawnDissolved + drawnTrapped;
    const double accounted = waterInMagma + waterCrystallized + waterExsolved + waterToMantle;
    const double roundoff = std::numeric_limits<double>::epsilon() * (8.0 + 8.0 * cells);
    if (!std::isfinite(accounted) || std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("magmatic water stocks do not balance");
    planet.ledger.magmaticWater = waterInMagma;
    planet.surfaceWater += waterExsolved;
    if (waterExsolved > 0.0)
        for (size_t cell = 0; cell < waterAtVent.size(); ++cell)
            placeSphereSurfaceWater(planet, cell, waterAtVent[cell]);
    emitMantleCarbon(planet, carbonExsolved);
    planet.ledger.erupted += erupted;
    planet.state.lithosphereM = std::max(0.0, planet.state.lithosphereM - meltedLidVolume / planetArea);
    planet.state.magmaExtractionFlux = (fraction * requested.magma.enthalpy - recycledHeat) / (planetArea * seconds);
    planet.state.heatPipeFlux = surfaceRelease / (planetArea * seconds);
    planet.state.volcanicExtrusionKgM2s = erupted * BasaltDensity / (planetArea * seconds);
}

} // namespace derivean::sim
