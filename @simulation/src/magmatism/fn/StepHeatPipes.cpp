#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace derivean::magmatism {

HeatPipeResult stepHeatPipes(const HeatPipesContext& ctx, double dtYears, core::Workers* workers,
                             std::vector<ProvinceEruptionPulse>* outEruptions) {
    if (dtYears <= 0.0) return {};
    HeatPipeResult result{.executed = true};
    ctx.volcanicFeed.clear();
    const bool canExtract = ctx.lithosphereM > 0.0 && ctx.interiorBasalt > 0.0;
    const auto arc = std::exchange(ctx.tectonics.arcSupply, {});
    if (!canExtract && ctx.crust.magmaticCrust.empty()) return result;

    const auto& grid = ctx.grid;
    const int cells = grid.cells;
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const int cellsPerBlock = cells <= 16384 ? 256 : 512;
    const int blocks = (cells + cellsPerBlock - 1) / cellsPerBlock;
    // Both reductions use fixed spatial blocks and a fixed merge order.
    const auto forBlocks = [&](const auto& work) {
        const auto range = [&](int begin, int end) {
            for (int block = begin; block < end; ++block) {
                const int first = block * cellsPerBlock;
                work(block, first, std::min(first + cellsPerBlock, cells));
            }
        };
        if (workers && blocks > 1) workers->parallelFor(blocks, range);
        else range(0, blocks);
    };

    static thread_local HeatPipesWorkspace tlsHp;
    const double seconds = dtYears * astronomy::JulianYear;
    auto& fundedArc = tlsHp.fundedArc;
    auto& preArcWater = tlsHp.preArcWater;
    double totalPreAbsorbed = 0.0;
    if (canExtract && !arc.empty()) {
        totalPreAbsorbed = absorbArcSlabWater(ctx, arc, cellsPerBlock, blocks, workers, preArcWater, tlsHp.arcReceipts);
        fundedArc.assign(arc.begin(), arc.end());
        for (int i = 0; i < cells; ++i)
            fundedArc[std::size_t(i)].water = preArcWater.empty() ? 0.0 : preArcWater[std::size_t(i)];
    } else {
        fundedArc.clear();
        preArcWater.clear();
    }
    const MeltSupply requested = collectAndScaleMeltDemand(
        ctx, fundedArc, dtYears, seconds, planetArea, cellsPerBlock, blocks, workers, canExtract, tlsHp);
    auto& arrival = tlsHp.arrival;

    const double potential = ctx.mantlePotentialKelvin;

    const double extracted = std::min(ctx.interiorBasalt, requested.magma.volume);
    const double fraction = requested.magma.volume > 0.0 ? extracted / requested.magma.volume : 0.0;
    auto& arcWaterAbsorbed = tlsHp.arcWaterAbsorbed;
    const double totalArcWaterAbsorbed = totalPreAbsorbed > 0.0
        ? reconcileArcSlabWater(ctx, arrival, fraction, preArcWater, tlsHp.arcReceipts,
                                cellsPerBlock, blocks, workers, arcWaterAbsorbed)
        : (arcWaterAbsorbed.clear(), 0.0);
    if (requested.magma.volume <= 0.0 && ctx.crust.magmaticCrust.empty()) return result;

    const double mantleMass = planetArea * (mantle::mantleSolidMassKgM2(potential) + mantle::mantleMeltMassKgM2(potential));
    const double mantleCarbonShare = mantleMass > 0.0
        ? std::min(1.0, fraction * requested.carbonSourceVolume * petrology::BasaltDensity / mantleMass) : 0.0;
    const double drawnCarbon = ctx.mantleCarbonMol * mantleCarbonShare;
    const double carbonPerSourceVolume = requested.carbonSourceVolume > 0.0
        ? drawnCarbon / requested.carbonSourceVolume : 0.0;
    const double carbonBeforeMagma = magmaticCrustCarbonMol(ctx.crust);
    const double mantleWaterShare = std::min(1.0, fraction * requested.waterSourceVolume * petrology::BasaltDensity / mantleMass);
    const double drawnDissolved = ctx.water.dissolvedWater * mantleWaterShare;
    const double drawnTrapped = ctx.water.trappedWater * mantleWaterShare;
    const double waterPerSourceVolume = requested.waterSourceVolume > 0.0
        ? (drawnDissolved + drawnTrapped) / requested.waterSourceVolume : 0.0;

    const double diffusionDepth = std::sqrt(mantle::SilicateThermalDiffusivity * seconds);
    ctx.crust.magmaticCrust.resize(cells);
    if (ctx.crust.underplateAnomalyK.size() != std::size_t(cells))
        ctx.crust.underplateAnomalyK.resize(std::size_t(cells), 0.0f);
    if (extracted > 0.0) ctx.volcanicFeed.resize(cells);
    if (ctx.crust.alteredCrust.empty() && (waterPerSourceVolume > 0.0 || ctx.water.magmaticWater > 0.0 || !arc.empty()))
        ctx.crust.alteredCrust.resize(cells);
    auto& transfers = tlsHp.transfers;
    auto& waterAtVent = tlsHp.waterAtVent;
    auto& blockErupted = tlsHp.blockErupted;
    auto& blockActive = tlsHp.blockActive;
    transfers.assign(std::size_t(blocks), MeltTransfer{});
    waterAtVent.resize(ctx.ocean.marineCellM3.size());
    blockErupted.assign(std::size_t(blocks), 0.0);
    blockActive.resize(std::size_t(blocks));
    for (auto& v : blockActive) v.clear();

    forBlocks([&](int block, int begin, int end) {
        emplaceHeatPipesBlock(ctx, begin, end, arrival, arcWaterAbsorbed, fraction,
                              waterPerSourceVolume, carbonPerSourceVolume, dtYears, seconds, diffusionDepth,
                              transfers[block], waterAtVent, blockErupted[block], blockActive[std::size_t(block)]);
    });

    const double erupted = std::accumulate(blockErupted.begin(), blockErupted.end(), 0.0);
    double surfaceRelease = 0.0, recycledHeat = 0.0, recycledVolume = 0.0, recycledFelsic = 0.0, felsicMade = 0.0;
    double waterMelted = 0.0, waterCrystallized = 0.0, waterExsolved = 0.0, waterToMantle = 0.0, waterInMagma = 0.0;
    double carbonExsolved = 0.0, carbonToMantle = 0.0, carbonInMagma = 0.0;
    double ridgeVol = 0.0, arcVol = 0.0, plumeVol = 0.0;
    bool hasMelt = false;
    for (const auto& t : transfers) {
        surfaceRelease += t.heatAtSurface; recycledHeat += t.heatToMantle;
        recycledVolume += t.volumeToMantle; recycledFelsic += t.felsicToMantle; felsicMade += t.felsicMade;
        waterMelted += t.waterMelted; waterCrystallized += t.waterCrystallized; waterExsolved += t.waterExsolved;
        waterToMantle += t.waterToMantle; waterInMagma += t.waterInMagma;
        carbonExsolved += t.carbonExsolved; carbonToMantle += t.carbonToMantle; carbonInMagma += t.carbonInMagma;
        ridgeVol += t.ridgeVolume; arcVol += t.arcVolume; plumeVol += t.plumeVolume;
        hasMelt |= t.molten;
    }
    if (!hasMelt) ctx.crust.magmaticCrust.clear();
    ctx.interiorBasalt += recycledVolume - extracted;
    ctx.interiorFelsic += recycledFelsic;
    ctx.felsicFromBasalt += felsicMade;
    ctx.differentiated += felsicMade;
    ctx.water.dissolvedWater += waterToMantle - drawnDissolved;
    ctx.water.trappedWater -= drawnTrapped;
    ctx.water.boundWater += waterCrystallized;
    tectonics::releaseBoundWater(ctx.crust.alteredCrust, ctx.water, waterMelted, tectonics::CrustWaterDestination::Magma);

    const double available = ctx.water.magmaticWater + drawnDissolved + drawnTrapped + totalArcWaterAbsorbed;
    const double accounted = waterInMagma + waterCrystallized + waterExsolved + waterToMantle;
    const double roundoff = std::numeric_limits<double>::epsilon() * (8.0 + 8.0 * cells);
    if (!std::isfinite(accounted) || std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("magmatic water stocks do not balance");
    ctx.water.magmaticWater = waterInMagma;
    ctx.ocean.surfaceWater += waterExsolved;
    if (waterExsolved > 0.0)
        for (std::size_t cell = 0; cell < waterAtVent.size(); ++cell)
            if (waterAtVent[cell] > 0.0)
                ocean::placeSurfaceWater(ctx.ocean, ctx.freshwaterCellM3, ctx.freshwaterVolume, cell, waterAtVent[cell]);

    const double carbonAvailable = carbonBeforeMagma + drawnCarbon;
    const double carbonAccounted = carbonInMagma + carbonExsolved + carbonToMantle;
    if (!std::isfinite(carbonAccounted)
        || std::abs(carbonAccounted - carbonAvailable) > roundoff * std::max(carbonAccounted, carbonAvailable))
        throw std::logic_error("magmatic carbon stocks do not balance");
    result.carbon = {
        .mantleDrawnMol = drawnCarbon,
        .atmosphereAddedMol = carbonExsolved,
        .returnedToMantleMol = carbonToMantle,
    };
    ctx.erupted += erupted;
    result.magmaExtractionFlux = (fraction * requested.magma.enthalpy - recycledHeat) / (planetArea * seconds);
    result.heatPipeFlux = surfaceRelease / (planetArea * seconds);
    result.volcanicExtrusionKgM2s = erupted * petrology::BasaltDensity / (planetArea * seconds);
    const double km3PerYear = 1.0e9 * dtYears;
    result.ridgeMagmaKm3Yr = ridgeVol / km3PerYear;
    result.arcMagmaKm3Yr = arcVol / km3PerYear;
    result.plumeMagmaKm3Yr = plumeVol / km3PerYear;

    recordVolcanicEdificeFootprint(ctx, blockActive);
    if (outEruptions) {
        auto eruptions = clusterVolcanicProvinces(ctx, dtYears, blockActive);
        outEruptions->insert(outEruptions->end(), eruptions.begin(), eruptions.end());
    }
    return result;
}

} // namespace derivean::magmatism
