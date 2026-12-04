#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "carbon/fn/Carbon.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustWater.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace derivean::magmatism {

void stepHeatPipes(planet::Planet& planet, double dtYears, core::Workers* workers,
                   std::vector<ProvinceEruptionPulse>* outEruptions) {
    if (dtYears <= 0.0) return;
    planet.state.heatPipeFlux = 0.0;
    planet.state.magmaExtractionFlux = 0.0;
    planet.state.volcanicExtrusionKgM2s = 0.0;
    planet.state.ridgeMagmaKm3Yr = 0.0;
    planet.state.arcMagmaKm3Yr = 0.0;
    planet.state.plumeMagmaKm3Yr = 0.0;
    planet.volcanism.feed.clear();
    const bool canExtract = planet.state.lithosphereM > 0.0 && planet.ledger.interiorBasalt > 0.0;
    const auto arc = std::exchange(planet.tectonics.arcSupply, {});
    if (!canExtract && planet.crust.magmaticCrust.empty()) return;

    const auto& grid = *planet.grid;
    const int cells = grid.cells;
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const int cellsPerBlock = cells <= 8192 ? 256 : 1024;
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
    const MeltSupply requested = collectAndScaleMeltDemand(
        planet, arc, dtYears, seconds, planetArea, cellsPerBlock, blocks, workers, canExtract, tlsHp);
    if (requested.magma.volume <= 0.0 && planet.crust.magmaticCrust.empty()) return;
    auto& arrival = tlsHp.arrival;

    const double potential = planet.state.mantlePotentialKelvin;

    const double extracted = std::min(planet.ledger.interiorBasalt, requested.magma.volume);
    const double fraction = requested.magma.volume > 0.0 ? extracted / requested.magma.volume : 0.0;
    const double mantleMass = planetArea * (mantle::mantleSolidMassKgM2(potential) + mantle::mantleMeltMassKgM2(potential));
    const double mantleCarbonShare = mantleMass > 0.0
        ? std::min(1.0, fraction * requested.carbonSourceVolume * petrology::BasaltDensity / mantleMass) : 0.0;
    const double drawnCarbon = planet.carbon.mantleMol * mantleCarbonShare;
    const double carbonPerSourceVolume = requested.carbonSourceVolume > 0.0
        ? drawnCarbon / requested.carbonSourceVolume : 0.0;
    const double carbonBeforeMagma = magmaticCrustCarbonMol(planet);
    const double mantleWaterShare = std::min(1.0, fraction * requested.waterSourceVolume * petrology::BasaltDensity / mantleMass);
    const double drawnDissolved = planet.ledger.dissolvedWater * mantleWaterShare;
    const double drawnTrapped = planet.ledger.trappedWater * mantleWaterShare;
    const double waterPerSourceVolume = requested.waterSourceVolume > 0.0
        ? (drawnDissolved + drawnTrapped) / requested.waterSourceVolume : 0.0;

    auto& arcWaterAbsorbed = tlsHp.arcWaterAbsorbed;
    const double totalArcWaterAbsorbed = canExtract
        ? absorbArcSlabWater(planet, arrival, fraction, arcWaterAbsorbed)
        : (arcWaterAbsorbed.assign(std::size_t(cells), 0.0), 0.0);

    const double diffusionDepth = std::sqrt(mantle::SilicateThermalDiffusivity * seconds);
    planet.crust.magmaticCrust.resize(cells);
    if (extracted > 0.0) planet.volcanism.feed.resize(cells);
    if (planet.crust.alteredCrust.empty() && (waterPerSourceVolume > 0.0 || planet.ledger.magmaticWater > 0.0 || !arc.empty()))
        planet.crust.alteredCrust.resize(cells);
    auto& transfers = tlsHp.transfers;
    auto& waterAtVent = tlsHp.waterAtVent;
    auto& blockErupted = tlsHp.blockErupted;
    auto& blockActive = tlsHp.blockActive;
    transfers.assign(std::size_t(blocks), MeltTransfer{});
    waterAtVent.assign(planet.ocean.marineCellM3.size(), 0.0);
    blockErupted.assign(std::size_t(blocks), 0.0);
    blockActive.resize(std::size_t(blocks));
    for (auto& v : blockActive) v.clear();

    forBlocks([&](int block, int begin, int end) {
        emplaceHeatPipesBlock(planet, begin, end, arrival, arcWaterAbsorbed, fraction,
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
    if (!hasMelt) planet.crust.magmaticCrust.clear();
    planet.ledger.interiorBasalt += recycledVolume - extracted;
    planet.ledger.interiorFelsic += recycledFelsic;
    planet.ledger.felsicFromBasalt += felsicMade;
    planet.ledger.differentiated += felsicMade;
    planet.ledger.dissolvedWater += waterToMantle - drawnDissolved;
    planet.ledger.trappedWater -= drawnTrapped;
    planet.ledger.boundWater += waterCrystallized;
    tectonics::releaseBoundWater(planet, waterMelted, tectonics::CrustWaterDestination::Magma);

    const double available = planet.ledger.magmaticWater + drawnDissolved + drawnTrapped + totalArcWaterAbsorbed;
    const double accounted = waterInMagma + waterCrystallized + waterExsolved + waterToMantle;
    const double roundoff = std::numeric_limits<double>::epsilon() * (8.0 + 8.0 * cells);
    if (!std::isfinite(accounted) || std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("magmatic water stocks do not balance");
    planet.ledger.magmaticWater = waterInMagma;
    planet.ocean.surfaceWater += waterExsolved;
    if (waterExsolved > 0.0)
        for (std::size_t cell = 0; cell < waterAtVent.size(); ++cell)
            ocean::placeSurfaceWater(planet.ocean, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterVolume, cell, waterAtVent[cell]);

    const double carbonAvailable = carbonBeforeMagma + drawnCarbon;
    const double carbonAccounted = carbonInMagma + carbonExsolved + carbonToMantle;
    if (!std::isfinite(carbonAccounted)
        || std::abs(carbonAccounted - carbonAvailable) > roundoff * std::max(carbonAccounted, carbonAvailable))
        throw std::logic_error("magmatic carbon stocks do not balance");
    if (drawnCarbon > 0.0 && planet.carbon.mantleMol > 0.0)
        planet.carbon.equilibratingMol *= std::max(0.0, 1.0 - drawnCarbon / planet.carbon.mantleMol);
    planet.carbon.mantleMol = std::max(0.0, planet.carbon.mantleMol - drawnCarbon + carbonToMantle);
    if (carbonExsolved > 0.0) {
        constexpr double CarbonMolPerBar = 1.0e5 * planetArea / (physics::Gravity * chemistry::CarbonDioxideMolarKg);
        planet.state.co2Bar += carbonExsolved / CarbonMolPerBar;
        const auto boiling = radiation::surfaceBoilingPoint(
            {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
            planet::vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / planetArea));
        planet.state.surfacePressurePa = boiling.surfacePressurePa;
        planet.state.boilingKelvin = boiling.boilingKelvin;
    }
    planet.ledger.erupted += erupted;
    planet.state.magmaExtractionFlux = (fraction * requested.magma.enthalpy - recycledHeat) / (planetArea * seconds);
    planet.state.heatPipeFlux = surfaceRelease / (planetArea * seconds);
    planet.state.volcanicExtrusionKgM2s = erupted * petrology::BasaltDensity / (planetArea * seconds);
    const double km3PerYear = 1.0e9 * dtYears;
    planet.state.ridgeMagmaKm3Yr = ridgeVol / km3PerYear;
    planet.state.arcMagmaKm3Yr = arcVol / km3PerYear;
    planet.state.plumeMagmaKm3Yr = plumeVol / km3PerYear;

    if (outEruptions) {
        auto eruptions = clusterVolcanicProvinces(planet, dtYears, blockActive);
        outEruptions->insert(outEruptions->end(), eruptions.begin(), eruptions.end());
    }
}

} // namespace derivean::magmatism
