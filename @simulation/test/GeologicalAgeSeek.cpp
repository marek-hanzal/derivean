// Cohesive geological replay and material-budget suite (2812 lines). The
// reaction fixtures exercise the same evolving inventories as the seek test.
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcFractionation.hpp"
#include "petrology/fn/ArcPetrology.hpp"
#include "petrology/fn/ArcWedge.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/type/HeatContext.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "radiation/fn/CloudColumn.hpp"
#include "radiation/fn/CloudRadiation.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "petrology/fn/CrustFluidDarcy.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/CrustPetrology.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "petrology/fn/FelsicChannelProfile.hpp"
#include "petrology/fn/FelsicCreep.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidMultigrid.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/MantleWater.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/MarineCloud.hpp"
#include "carbon/fn/Carbon.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "petrology/fn/SedimentMelting.hpp"
#include "petrology/fn/SlabCarbonate.hpp"
#include "petrology/fn/SlabDehydration.hpp"
#include "radiation/fn/ShortwaveAtmosphere.hpp"
#include "radiation/fn/TemperateRadiation.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointEvents.hpp"
#include "planet/fn/CheckpointFabric.hpp"
#include "planet/fn/CheckpointVolcanic.hpp"
#include "geomorphology/fn/Hypsometry.hpp"
#include "channels/type/Channels.hpp"
#include "channels/type/RiverWater.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "ocean/fn/Marine.hpp"
#include "rheology/fn/Rheology.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "landform/type/Landform.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "ocean/fn/SeaLevel.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "GeologicalAgeSeek FAILED: %s\n", message);
    std::exit(1);
}

bool sameBudget(double actual, double expected) {
    return std::abs(actual - expected) <= 1.0e-12 * std::max(std::abs(actual), std::abs(expected));
}

void equalGeology(const planet::Planet& actual, const planet::Planet& expected) {
    require(waterBudgetError(actual) < 1.0e-12 && waterBudgetError(expected) < 1.0e-12,
            "actual column water reconciles with the global reservoir at each replay checkpoint");
    require(carbon::carbonBudgetError(planet::planetCarbonView(actual)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(actual)) < 1.0e-12 &&
            actual.state.co2Bar == expected.state.co2Bar && actual.carbon == expected.carbon,
            "carbon and calcium reconcile and follow the same committed history when seeking");
    require(actual.lid.strainRate == expected.lid.strainRate && actual.lid.viscosity == expected.lid.viscosity &&
            std::equal(actual.lid.velocity.begin(), actual.lid.velocity.end(),
                       expected.lid.velocity.begin(), expected.lid.velocity.end(), [](geometry::Vec3 a, geometry::Vec3 b) {
                           return a.x == b.x && a.y == b.y && a.z == b.z;
                       }),
            "warm-started plate velocities and strain follow the same committed history when seeking");
    require(actual.time == expected.time && actual.pendingYears == expected.pendingYears,
            "committed age and fractional interval agree");
    require(actual.hydrology.landformExchange == expected.hydrology.landformExchange && bool(actual.landform) == bool(expected.landform),
            "pending fluvial allocation and fine relief exist at the same committed age");
    if (actual.landform)
        require(actual.landform->years == expected.landform->years &&
                actual.landform->active == expected.landform->active &&
                actual.landform->relief == expected.landform->relief,
                "fine layers and their motion agree across geological seeks");
    require(actual.topography.elevation == expected.topography.elevation && actual.crust.felsic == expected.crust.felsic &&
            actual.crust.basalt == expected.crust.basalt && actual.crust.sediment == expected.crust.sediment &&
            actual.lid.solidLid == expected.lid.solidLid && actual.crust.primordialMafic == expected.crust.primordialMafic &&
            actual.crust.basaltSediment == expected.crust.basaltSediment &&
            actual.crust.magmaShare == expected.crust.magmaShare &&
            actual.ledger.eroded == expected.ledger.eroded &&
            actual.ledger.deposited == expected.ledger.deposited &&
            actual.ledger.felsicFromBasalt == expected.ledger.felsicFromBasalt &&
            actual.tectonics.slabBasalt == expected.tectonics.slabBasalt &&
            actual.tectonics.slabPullMass == expected.tectonics.slabPullMass &&
            actual.tectonics.slabWater == expected.tectonics.slabWater &&
            actual.tectonics.underthrust == expected.tectonics.underthrust &&
            actual.tectonics.arcSupply == expected.tectonics.arcSupply &&
            actual.volcanism.feed == expected.volcanism.feed &&
            actual.tectonics.damage == expected.tectonics.damage &&
            actual.tectonics.faultPlasticSlipM == expected.tectonics.faultPlasticSlipM &&
            actual.lid.shearRate == expected.lid.shearRate,
            "elevation, crust, slabs and deformation are identical");
    const double marine = std::accumulate(actual.ocean.marineCellM3.begin(), actual.ocean.marineCellM3.end(), 0.0);
    const double fresh = std::accumulate(actual.hydrology.freshwaterCellM3.begin(), actual.hydrology.freshwaterCellM3.end(), 0.0);
    const double running = actual.riverWater ? actual.riverWater->volumeM3 : 0.0;
    require(std::abs(marine + fresh + running - actual.ocean.surfaceWater) <= 1.0e-12 * actual.ledger.waterInventory,
            "the spatial liquid stocks close the condensed water budget");
    require(bool(actual.riverWater) == bool(expected.riverWater) &&
            (!actual.riverWater || (actual.riverWater->volumeM3 == expected.riverWater->volumeM3 &&
                                    actual.riverWater->banks.size() == expected.riverWater->banks.size() &&
                                    actual.riverWater->receipts.size() == expected.riverWater->receipts.size())),
            "running river channel water matches across replay");
    require(actual.ocean.marineCellM3 == expected.ocean.marineCellM3 &&
            actual.ocean.seaLevel == expected.ocean.seaLevel && actual.ocean.marineSourceCell == expected.ocean.marineSourceCell &&
            actual.ocean.marinePoolLevel == expected.ocean.marinePoolLevel && actual.hydrology.freshwaterLevel == expected.hydrology.freshwaterLevel &&
            actual.hydrology.freshwaterVolume == expected.hydrology.freshwaterVolume && actual.hydrology.freshwaterCellM3 == expected.hydrology.freshwaterCellM3 &&
            actual.ocean.oceanWet == expected.ocean.oceanWet && actual.climate.precipitation == expected.climate.precipitation &&
            actual.ocean.surfaceWater == expected.ocean.surfaceWater && actual.climate.surfaceKelvin == expected.climate.surfaceKelvin &&
            actual.state.mantlePotentialKelvin == expected.state.mantlePotentialKelvin &&
            actual.ledger.dissolvedWater == expected.ledger.dissolvedWater &&
            actual.ledger.trappedWater == expected.ledger.trappedWater &&
            actual.ledger.boundWater == expected.ledger.boundWater &&
            actual.ledger.slabWater == expected.ledger.slabWater &&
            actual.ledger.magmaticWater == expected.ledger.magmaticWater &&
            actual.state.surfacePressurePa == expected.state.surfacePressurePa &&
            actual.state.boilingKelvin == expected.state.boilingKelvin &&
            actual.state.surfaceThermalResponse == expected.state.surfaceThermalResponse &&
            actual.state.equilibratingMeltKgM2 == expected.state.equilibratingMeltKgM2 &&
            actual.state.magmaOceanClosed == expected.state.magmaOceanClosed,
            "water and climate come from the same published geology");
    require(actual.mantle.temp == expected.mantle.temp &&
            actual.mantle.velEast == expected.mantle.velEast &&
            actual.mantle.velNorth == expected.mantle.velNorth &&
            actual.mantle.divergence == expected.mantle.divergence &&
            actual.mantle.rmsSpeed == expected.mantle.rmsSpeed &&
            actual.mantle.peakSpeed == expected.mantle.peakSpeed &&
            actual.lid.peakLidSpeedMPerYear == expected.lid.peakLidSpeedMPerYear &&
            actual.lid.rmsLidSpeedMPerYear == expected.lid.rmsLidSpeedMPerYear &&
            actual.lid.divergence == expected.lid.divergence,
            "mantle motion and the resulting crust divergence follow the same geological history");
    require(actual.state.mantleHeatFlux == expected.state.mantleHeatFlux &&
            actual.state.heatPipeFlux == expected.state.heatPipeFlux &&
            actual.state.magmaExtractionFlux == expected.state.magmaExtractionFlux &&
            actual.state.volcanicExtrusionKgM2s == expected.state.volcanicExtrusionKgM2s &&
            std::equal(actual.crust.magmaticCrust.begin(), actual.crust.magmaticCrust.end(),
                       expected.crust.magmaticCrust.begin(), expected.crust.magmaticCrust.end(),
                       [](const tectonics::MagmaticCrust& a, const tectonics::MagmaticCrust& b) {
                           return a.intrusion.volume == b.intrusion.volume && a.intrusion.enthalpy == b.intrusion.enthalpy &&
                                  a.intrusion.water == b.intrusion.water &&
                                  a.lava.volume == b.lava.volume && a.lava.enthalpy == b.lava.enthalpy &&
                                  a.lava.water == b.lava.water && a.felsic.water == b.felsic.water &&
                                  a.felsic.volume == b.felsic.volume && a.felsic.enthalpy == b.felsic.enthalpy;
                       }), "retained magma and heat exchanges survive a geological seek exactly");
    require(std::equal(actual.crust.alteredCrust.begin(), actual.crust.alteredCrust.end(),
                       expected.crust.alteredCrust.begin(), expected.crust.alteredCrust.end(),
                       [](const tectonics::CrustAlteration& a, const tectonics::CrustAlteration& b) {
                           return a.shallowWater == b.shallowWater && a.buriedWater == b.buriedWater &&
                                  a.residue == b.residue;
                       }), "altered basalt carries the same water and residue across a geological seek");
    require(actual.impacts.craters.size() == expected.impacts.craters.size() &&
            actual.volcanism.vents.size() == expected.volcanism.vents.size(),
            "event history and vent set agree");
    for (size_t i = 0; i < actual.impacts.craters.size(); ++i) {
        const auto& a = actual.impacts.craters[i];
        const auto& b = expected.impacts.craters[i];
        require(a.id == b.id && length(a.unitDir - b.unitDir) == 0.0 && a.freshness == b.freshness,
                "impacts preserve their arrival and displacement");
    }
}

void checkCarbonRecycling(const planet::Planet& firstBasins) {
    require(firstBasins.carbon.dissolvedMol > 0.0 && firstBasins.carbon.oceanPH > 0.0,
            "the first liquid basins absorb atmospheric carbon");
    auto dry = firstBasins;
    dry.ocean.surfaceWater = 0.0;
    [&]() { auto _c = planet::planetCarbonContext(dry); return carbon::stepCarbon(_c, 0.0, nullptr); }();
    require(dry.carbon.dissolvedMol == 0.0 && dry.carbon.oceanPH == 0.0 &&
            sameBudget(carbon::atmosphericCarbonMol(planet::planetCarbonView(dry)), carbon::atmosphericCarbonMol(planet::planetCarbonView(firstBasins)) + firstBasins.carbon.dissolvedMol),
            "evaporation returns the dissolved gas inventory");

    // A unit pulse of carbonate in the crust enters the slab and is
    // discharged on a later interval. It carries the same calcium atoms.
    constexpr double carbonate = 1.0e18;
    dry.carbon.mantleMol -= carbonate;
    dry.carbon.silicateCalciumMol -= carbonate;
    dry.carbon.carbonateMol += carbonate;
    const double gasBefore = carbon::atmosphericCarbonMol(planet::planetCarbonView(dry));
    [&]() { auto _c = planet::planetCarbonContext(dry); return carbon::stepSlabCarbon(_c, 1.0, 1.0); }();
    require(dry.carbon.carbonateMol == 0.0 && dry.carbon.slabMol == carbonate &&
            carbon::atmosphericCarbonMol(planet::planetCarbonView(dry)) == gasBefore,
            "buried carbonate starts its transit before it releases carbon");
    [&]() { auto _c = planet::planetCarbonContext(dry); return carbon::stepSlabCarbon(_c, 0.0, 1.0); }();
    require(dry.carbon.slabMol == 0.0 && carbon::atmosphericCarbonMol(planet::planetCarbonView(dry)) > gasBefore &&
            carbon::carbonBudgetError(planet::planetCarbonView(dry)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(dry)) < 1.0e-12,
            "slab turnover returns carbon and calcium to their respective reservoirs");

    planet::Planet trace;
    trace.climate.surfaceKelvin = 298.15;
    trace.state.co2Bar = 5.0;
    trace.ledger.waterInventory = trace.ocean.surfaceWater = 1.0e-3;
    trace.carbon.calciumInventoryMol = trace.carbon.carbonateMol = 1.0e21;
    trace.carbon.inventoryMol = trace.carbon.carbonateMol + carbon::atmosphericCarbonMol(planet::planetCarbonView(trace));
    [&]() { auto _c = planet::planetCarbonContext(trace); return carbon::stepCarbon(_c, 1.0e7, nullptr); }();
    require(trace.carbon.dissolvedMol > 0.0 && std::abs(trace.carbon.calciteSaturation - 1.0) < 1.0e-7 &&
            carbon::carbonBudgetError(planet::planetCarbonView(trace)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(trace)) < 1.0e-12,
            "a trace of liquid equilibrates with calcite without moving the mineral reservoir in bulk");
    trace.hydrology.freshwaterVolume = trace.ocean.surfaceWater;
    [&]() { auto _c = planet::planetCarbonContext(trace); return carbon::stepCarbon(_c, 0.0, nullptr); }();
    require(trace.carbon.dissolvedMol == 0.0 && trace.carbon.oceanPH == 0.0 &&
            carbon::carbonBudgetError(planet::planetCarbonView(trace)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(trace)) < 1.0e-12,
            "water in isolated lakes cannot supply the marine carbonate reservoir");
}

void checkParallelLidConductance() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr double boundary = 2'000.0;
    constexpr float thick = 98'000.0f;
    std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), thick);
    require(sameBudget(rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM).inverseMetres(boundary), 1.0 / std::max(boundary, double(thick))),
            "a uniform lid keeps the original one-column resistance");
    double exact = 0.0, area = 0.0, thickness = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        planet.lid.solidLid[i] = i % 2 == 0 ? 0.0f : thick;
        const double column = planet.lid.solidLid[i];
        const double weight = planet.grid->area[i];
        exact += weight / std::max(boundary, column);
        area += weight;
        thickness += weight * column;
    }
    const double actual = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM).inverseMetres(boundary);
    require(sameBudget(actual, exact / area) && actual > 1.0 / std::max(boundary, thickness / area),
            "open and thick parallel columns preserve more heat flow than the mean lid");
    constexpr double seconds = 1.0e4 * astronomy::JulianYear;
    double before = planet.lid.solidLid[1];
    tectonics::stepLid(planet::planetLidStepView(planet), 1, petrology::PrimordialSolidusK, -1.0e13, seconds);
    tectonics::stepLid(planet::planetLidStepView(planet), 0, petrology::PrimordialSolidusK + 10.0, -1.0e13, seconds);
    require(planet.lid.solidLid[1] > before && planet.lid.solidLid[0] == 0.0f,
            "reverse heat flow grows an existing front without putting a lid over a hot open column");
}

void checkLidForceBalance() {
    const double coolLid = rheology::conductiveLidStrength(300.0, 100'000.0, 0.04, 1.0e-15).viscosityPaS;
    const double warmLid = rheology::conductiveLidStrength(1200.0, 100'000.0, 0.04, 1.0e-15).viscosityPaS;
    const double thinLid = rheology::conductiveLidStrength(300.0, 20'000.0, 0.04, 1.0e-15).viscosityPaS;
    require(coolLid > warmLid && coolLid > thinLid && thinLid > 0.0 &&
            rheology::conductiveLidStrength(300.0, 0.0, 0.04, 1.0e-15).viscosityPaS == 0.0,
            "the conductive geotherm and increasing confining pressure strengthen intact lids");
    require(std::sqrt(100'000.0 * coolLid / petrology::BasalDrag) > 2.0e6,
            "cold intact sheet can couple motion over continental distances");
    const auto quiet = rheology::conductiveLidStrength(300.0, 100'000.0, 0.04, 0.0);
    const auto yielding = rheology::conductiveLidStrength(300.0, 100'000.0, 0.04, 1.0e-14);
    require(quiet.viscosityPaS > 10.0 * coolLid && quiet.plasticStrainPerSecond == 0.0 &&
            yielding.viscosityPaS < coolLid && yielding.plasticStrainPerSecond > 0.0 &&
            yielding.plasticStrainPerSecond < 1.0e-14,
            "quiet rock resists deformation and only the yielding depth contributes damage");
    const auto ductileLow0 = rheology::conductiveLidStrength(1450.0, 100'000.0, 0.60, 1.0e-16);
    const auto ductileLow1 = rheology::conductiveLidStrength(1450.0, 100'000.0, 0.60, 1.0e-15);
    const auto ductileHigh0 = rheology::conductiveLidStrength(1450.0, 100'000.0, 0.60, 1.0e-11);
    const auto ductileHigh1 = rheology::conductiveLidStrength(1450.0, 100'000.0, 0.60, 1.0e-10);
    const double dislRatio = std::pow(10.0, 5.0 / 7.0);
    require(ductileLow0.plasticStrainPerSecond == 0.0 && ductileLow1.plasticStrainPerSecond == 0.0 &&
            ductileLow0.viscosityPaS / ductileLow1.viscosityPaS >= 1.0 &&
            ductileLow0.viscosityPaS / ductileLow1.viscosityPaS < dislRatio,
            "low-strain-rate composite creep blends Newtonian Coble diffusion with dislocation creep");
    require(ductileHigh0.plasticStrainPerSecond == 0.0 && ductileHigh1.plasticStrainPerSecond == 0.0 &&
            ductileHigh0.viscosityPaS / ductileHigh1.viscosityPaS > 0.70 * dislRatio &&
            ductileHigh0.viscosityPaS / ductileHigh1.viscosityPaS <= dislRatio + 0.05,
            "high-strain-rate unyielded warm rock approaches the n = 3.5 dislocation creep exponent");
    const double referenceRecovery = rheology::lidDamageRecoveryPerYear(288.0);
    // Bercovici & Ricard (2014) / Hiraga et al. (2010) Zener-pinned grain-growth rate in grain radius
    // R_0 = 0.5 mm at olivine BDT core T_core = 839 K (~56.5 Myr intact).
    require(referenceRecovery > 1.0 / 1.0e8 && referenceRecovery < 1.0 / 5.0e7 &&
            rheology::lidDamageRecoveryPerYear(200.0) < 0.2 * referenceRecovery &&
            rheology::lidDamageRecoveryPerYear(700.0) > 1000.0 * referenceRecovery,
            "cold deformation persists while a hot lid anneals much faster");
    const auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const grid::IcoGrid& grid = *planet.grid;
    constexpr double LengthSquared = 2.0e12;
    std::vector<double> lengthSquared(size_t(grid.cells), LengthSquared);
    std::vector<geometry::Vec3> target(size_t(grid.cells));
    for (size_t i = 0; i < target.size(); ++i)
        target[i] = cross(geometry::Vec3{0.071, -0.042, 0.035}, grid.centre[i]);

    auto velocity = target;
    std::vector<rheology::LidStrain> strain(target.size());
    const std::vector<rheology::LidColumnStress> uniformPressure(target.size(), {1.0e4, LengthSquared});
    rheology::solveLidMomentum(grid, lengthSquared, target, velocity, nullptr, strain, uniformPressure);
    for (size_t i = 0; i < velocity.size(); ++i) {
        require(length(velocity[i] - target[i]) < 4.0e-16,
                "a uniform gravitational column leaves rigid rotation free of internal force");
        require(strain[i].strain < 1.0e-20 && strain[i].shear < 1.0e-20, "rigid rotation creates no strain");
    }
    std::fill(velocity.begin(), velocity.end(), geometry::Vec3{});
    auto cachedVelocity = velocity;
    const auto geometry = rheology::prepareLidMomentumGeometry(grid, nullptr);
    require(rheology::lidMomentumForceError(grid, lengthSquared, target, velocity, nullptr, uniformPressure, {}, *geometry) > 1.0,
            "the nonlinear force check detects unbalanced basal drag at rest");
    rheology::solveLidMomentum(grid, lengthSquared, target, velocity, nullptr);
    rheology::solveLidMomentum(grid, lengthSquared, target, cachedVelocity, nullptr, {}, {}, {}, geometry.get());
    require(rheology::lidMomentumForceError(grid, lengthSquared, target, cachedVelocity, nullptr, {}, {}, *geometry) <= 1.0,
            "the direct force check agrees with the assembled membrane residual");
    for (size_t i = 0; i < velocity.size(); ++i)
        require(length(velocity[i] - target[i]) < 3.0e-4 && length(velocity[i] - cachedVelocity[i]) == 0.0,
                "cached geometry recovers the same rigid rotation from rest");

    const auto& contact = grid.edges.front();
    std::fill(lengthSquared.begin(), lengthSquared.end(), 0.0);
    lengthSquared[contact.left] = lengthSquared[contact.right] = LengthSquared;
    rheology::solveLidMomentum(grid, lengthSquared, target, velocity, nullptr, strain);
    for (size_t i = 0; i < velocity.size(); ++i) {
        const geometry::Vec3 result = lengthSquared[i] > 0.0 ? target[i] : geometry::Vec3{};
        require(length(velocity[i] - result) < 4.0e-16 && strain[i].strain == 0.0,
                "an isolated solid edge follows basal drag without tractions from open melt");
    }
    std::fill(lengthSquared.begin(), lengthSquared.end(), LengthSquared);
    std::fill(velocity.begin(), velocity.end(), geometry::Vec3{});
    const geometry::Vec3 left = grid.centre[contact.left], right = grid.centre[contact.right];
    velocity[contact.left] = (contact.normal - left * dot(contact.normal, left)) * 0.05;
    velocity[contact.right] = (right * dot(contact.normal, right) - contact.normal) * 0.05;
    std::vector<double> compression(grid.edges.size());
    rheology::lidContactCompression(grid, lengthSquared, velocity, compression, *geometry, nullptr);
    require(compression[0] > 0.0, "the membrane exposes normal stress in a closing solid contact");
    for (auto& v : velocity) v = v * -1.0;
    rheology::lidContactCompression(grid, lengthSquared, velocity, compression, *geometry, nullptr);
    require(compression[0] == 0.0, "extension supplies no compressive underthrust force");

    // Verify geometric multigrid hierarchy mathematical invariants on L3 (642 cells).
    {
        const grid::IcoGrid mgGrid = grid::makeIcoGrid(3);
        std::vector<rheology::TangentFrame> frames(size_t(mgGrid.cells));
        for (int i = 0; i < mgGrid.cells; ++i) {
            const geometry::Vec3 u = mgGrid.centre[size_t(i)];
            const geometry::Vec3 axis = std::abs(u.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
            const geometry::Vec3 x = normalized(cross(axis, u));
            frames[size_t(i)] = {x, cross(u, x)};
        }
        const rheology::LidMultigridHierarchy mg = rheology::buildLidMultigridHierarchy(mgGrid, frames);
        const geometry::Vec3 omega{0.071, -0.042, 0.035};
        // 1. Rigid-rotation prolongation exactness across all levels L0 -> L3 (exact double MG operator).
        for (int l = 0; l < mg.topLevel(); ++l) {
            const grid::IcoGrid& cGrid = mg.gridAt(l);
            const grid::IcoGrid& fGrid = mg.gridAt(l + 1);
            const auto& tr = mg.transitions[size_t(l)];
            std::vector<rheology::TangentVector> uc(size_t(cGrid.cells));
            for (int i = 0; i < cGrid.cells; ++i)
                uc[size_t(i)] = frames[size_t(i)].coordinates(cross(omega, cGrid.centre[size_t(i)]));
            for (int m = 0; m < int(tr.midpoints.size()); ++m) {
                const int fIdx = cGrid.cells + m;
                const auto& mp = tr.midpoints[size_t(m)];
                const rheology::TangentVector got = mp.ru.apply(uc[size_t(mp.u)]) + mp.rv.apply(uc[size_t(mp.v)]);
                const rheology::TangentVector exact = frames[size_t(fIdx)].coordinates(cross(omega, fGrid.centre[size_t(fIdx)]));
                const rheology::TangentVector diff = got - exact;
                require(std::sqrt(dot(diff, diff)) < 1.0e-14,
                        "multigrid prolongation reproduces 3D rigid rotations exactly");
            }
        }
        // 2. Zero-fill-in Galerkin identity: v_c^T A_c v_c == (P v_c)^T A_f (P v_c).
        std::vector<rheology::Block2x2> fDiag(size_t(mgGrid.cells));
        std::vector<rheology::Block2x2> fEdges(mgGrid.edges.size());
        for (int i = 0; i < mgGrid.cells; ++i) {
            const double d = 10.0 + double(i % 7) * 1.3;
            fDiag[size_t(i)] = {d, 0.15, 0.15, d * 1.1};
        }
        for (size_t e = 0; e < mgGrid.edges.size(); ++e) {
            const double w = 0.25 + 0.05 * double(e % 5);
            fEdges[e] = {-w, 0.02, -0.01, -w * 0.9};
            const auto& ed = mgGrid.edges[e];
            fDiag[size_t(ed.left)].add({w + 0.1, 0.0, 0.0, w + 0.1});
            fDiag[size_t(ed.right)].add({w + 0.1, 0.0, 0.0, w + 0.1});
        }
        rheology::LidMultigridWorkspace mgWs;
        rheology::setupLidMultigrid(mg, fDiag, fEdges, mgWs, nullptr);
        const auto quadForm = [](const grid::IcoGrid& g, std::span<const rheology::Block2x2> diag,
                                 std::span<const rheology::Block2x2> edges, std::span<const rheology::TangentVector> v) {
            double q = 0.0;
            for (int i = 0; i < g.cells; ++i) q += dot(v[size_t(i)], diag[size_t(i)].apply(v[size_t(i)]));
            for (size_t e = 0; e < g.edges.size(); ++e) {
                const auto& ed = g.edges[e];
                q += 2.0 * dot(v[size_t(ed.left)], edges[e].apply(v[size_t(ed.right)]));
            }
            return q;
        };
        for (int l = 0; l < mg.topLevel(); ++l) {
            const grid::IcoGrid& cGrid = mg.gridAt(l);
            const grid::IcoGrid& fGrid = mg.gridAt(l + 1);
            const auto& tr = mg.transitions[size_t(l)];
            std::vector<rheology::TangentVector> vc(size_t(cGrid.cells));
            for (int i = 0; i < cGrid.cells; ++i)
                vc[size_t(i)] = {std::sin(double(i + 1) * 0.7), std::cos(double(i + 1) * 1.1)};
            std::vector<rheology::TangentVector> vf(size_t(fGrid.cells));
            for (int i = 0; i < cGrid.cells; ++i) vf[size_t(i)] = vc[size_t(i)];
            for (int m = 0; m < int(tr.midpoints.size()); ++m) {
                const auto& mp = tr.midpoints[size_t(m)];
                vf[size_t(cGrid.cells + m)] = mp.ru.apply(vc[size_t(mp.u)]) + mp.rv.apply(vc[size_t(mp.v)]);
            }
            const auto cDiag = std::span<const rheology::Block2x2>(mgWs.levels[size_t(l)].diag);
            const auto cEdges = std::span<const rheology::Block2x2>(mgWs.levels[size_t(l)].edges);
            const auto nextDiag = (l + 1 == mg.topLevel()) ? std::span<const rheology::Block2x2>(fDiag)
                                                           : std::span<const rheology::Block2x2>(mgWs.levels[size_t(l + 1)].diag);
            const auto nextEdges = (l + 1 == mg.topLevel()) ? std::span<const rheology::Block2x2>(fEdges)
                                                            : std::span<const rheology::Block2x2>(mgWs.levels[size_t(l + 1)].edges);
            const double qc = quadForm(cGrid, cDiag, cEdges, vc);
            const double qf = quadForm(fGrid, nextDiag, nextEdges, vf);
            require(std::abs(qc - qf) <= 1.0e-13 * std::max(1.0, std::abs(qf)),
                    "Galerkin coarse operator satisfies v_c^T A_c v_c == (P v_c)^T A_f (P v_c)");
        }
        // 3. 1-vs-N thread determinism for solveLidMomentum on L4.
        const grid::IcoGrid l4 = grid::makeIcoGrid(4);
        const auto l4Geom = rheology::prepareLidMomentumGeometry(l4, nullptr);
        std::vector<double> l4Len(size_t(l4.cells));
        std::vector<geometry::Vec3> l4Target(size_t(l4.cells));
        for (int i = 0; i < l4.cells; ++i) {
            const geometry::Vec3 c = l4.centre[size_t(i)];
            l4Len[size_t(i)] = 1.0e11 * (1.0 + 4.0 * c.z * c.z);
            l4Target[size_t(i)] = cross(geometry::Vec3{0.05, -0.03, 0.02 * c.x}, c);
        }
        std::vector<geometry::Vec3> vSerial(size_t(l4.cells)), vParallel(size_t(l4.cells));
        core::Workers pool(4);
        rheology::solveLidMomentum(l4, l4Len, l4Target, vSerial, nullptr, {}, {}, {}, l4Geom.get());
        rheology::solveLidMomentum(l4, l4Len, l4Target, vParallel, &pool, {}, {}, {}, l4Geom.get());
        for (size_t i = 0; i < vSerial.size(); ++i)
            require(vSerial[i].x == vParallel[i].x && vSerial[i].y == vParallel[i].y && vSerial[i].z == vParallel[i].z,
                    "multigrid lid momentum solve is bit-identical across thread counts");
    }
}

void checkCommittedMantleSpeed(const planet::Planet& planet) {
    const auto& mantle = planet.mantle;
    const auto& basis = mantle.spectralBasis();
    double weightedSquared = 0.0;
    double peakSquared = 0.0;
    for (int j = 0; j < basis.nLat; ++j) {
        for (int i = 0; i < basis.nLon; ++i) {
            const size_t node = size_t(j * basis.nLon + i);
            const double u = mantle.velEast[node];
            const double v = mantle.velNorth[node];
            const double squared = u * u + v * v;
            weightedSquared += basis.weight[j] * squared;
            peakSquared = std::max(peakSquared, squared);
        }
    }
    const double measuredRms = std::sqrt(weightedSquared / (2.0 * basis.nLon));
    require(measuredRms > 0.0 && sameBudget(measuredRms, mantle.rmsSpeed) &&
            sameBudget(std::sqrt(peakSquared), mantle.peakSpeed),
            "mantle velocities and diagnostics use the committed thermal state's area-weighted Stokes flow scale");
}

void checkLidDisplacementClock(const planet::Planet& checkpoint) {
    const auto measuredPeak = [](const planet::Planet& planet) {
        double squared = 0.0;
        for (size_t i = 0; i < planet.lid.solidLid.size(); ++i)
            if (planet.lid.solidLid[i] > 0.0f) squared = std::max(squared, dot(planet.lid.velocity[i], planet.lid.velocity[i]));
        return std::sqrt(squared);
    };
    require(checkpoint.lid.peakLidSpeedMPerYear == measuredPeak(checkpoint), "committed clock carries the solved peak lid speed");
    require(checkpoint.state.magmaOceanClosed && checkpoint.state.mantleHeatFlux <= 1.0 &&
            vaporWaterVolume(checkpoint) <= 0.01 * checkpoint.ledger.waterInventory,
            "mature lid clock fixture uses the ordinary geological cadence");
    auto fast = checkpoint;
    fast.nextStepYears = 0.0;
    const auto firstSolid = std::ranges::find_if(fast.lid.solidLid, [](float depth) { return depth > 0.0f; });
    require(firstSolid != fast.lid.solidLid.end(), "mature lid clock fixture has a solid plate");
    const size_t cell = size_t(firstSolid - fast.lid.solidLid.begin());
    const geometry::Vec3 up = fast.grid->centre[cell];
    const geometry::Vec3 tangent = normalized(cross(up, std::abs(up.z) < 0.9 ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0}));
    const double span = std::min(std::numbers::pi * geometry::PlanetRadius / (fast.mantle.spectralBasis().truncation + 1),
                                 2.0 * petrology::SlabArcOffsetM);
    const double speed = std::max({2.0 * fast.lid.peakLidSpeedMPerYear, 2.0 * fast.mantle.peakSpeed, span / 2.0e6});
    fast.lid.velocity[cell] = tangent * speed;
    fast.lid.peakLidSpeedMPerYear = measuredPeak(fast);
    fast.lid.rmsLidSpeedMPerYear = speed;
    const double effectivePeak = std::max(fast.mantle.peakSpeed, std::min({fast.lid.peakLidSpeedMPerYear, 3.0 * fast.lid.rmsLidSpeedMPerYear, 0.75}));
    const double interval = span / effectivePeak;
    const auto split = seekPlanet(fast, fast.time + 0.5 * interval);
    const double endpoint = fast.time + interval;
    const double target = std::nextafter(endpoint, std::numeric_limits<double>::infinity());
    const auto direct = seekPlanet(fast, target);
    require(split.time == fast.time && direct.time == endpoint &&
            direct.lid.peakLidSpeedMPerYear == measuredPeak(direct),
            "faster solid motion tightens the next coupled step and updates from the next solve");
    equalGeology(seekPlanet(split, target), direct);

    // Single-cell outlier spike above 3x RMS must be capped by 3 * rmsLidSpeedMPerYear.
    auto spike = fast;
    spike.lid.peakLidSpeedMPerYear = 0.60;
    spike.lid.rmsLidSpeedMPerYear = std::max(0.08, spike.mantle.peakSpeed / 2.5);
    const double spikeEffective = std::max(spike.mantle.peakSpeed, std::min({spike.lid.peakLidSpeedMPerYear, 3.0 * spike.lid.rmsLidSpeedMPerYear, 0.75}));
    const double spikeInterval = span / spikeEffective;
    const auto spikeSplit = seekPlanet(spike, spike.time + 0.5 * spikeInterval);
    const auto spikeDirect = seekPlanet(spike, std::nextafter(spike.time + spikeInterval, std::numeric_limits<double>::infinity()));
    require(spikeSplit.time == spike.time && spikeDirect.time == spike.time + spikeInterval,
            "single-cell velocity outlier is bounded by 3x RMS lid speed on the coupled clock");
}

void checkEarlyThermalReplay(const planet::Planet& molten) {
    constexpr double interval = 10.0e6;
    const auto ten = seekPlanet(molten, interval);
    const auto twenty = seekPlanet(ten, 2.0 * interval);
    const auto direct = evolvePlanet(molten.seed, 2.0 * interval, molten.grids.spec);
    require(direct.climate.surfaceKelvin < molten.climate.surfaceKelvin &&
            direct.state.equilibratingMeltKgM2 < molten.state.equilibratingMeltKgM2,
            "the first 20 Myr exercise actual surface cooling and mantle solidification");
    equalGeology(twenty, direct);
    checkCommittedMantleSpeed(ten);
    checkCommittedMantleSpeed(direct);

    auto live = molten;
    require(stepPlanet(live, interval), "the live clock commits the first thermal interval");
    equalGeology(live, ten);
    require(stepPlanet(live, interval), "the live clock commits the second thermal interval");
    equalGeology(live, direct);
}

void checkMagmaGasEquilibrium(const planet::Planet& planet) {
    constexpr double area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double steam = vaporWaterVolume(planet) * physics::LiquidEquivalentDensity / area;
    const auto pressure = radiation::gasPressures({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5}, steam);
    const double melt = planet.state.equilibratingMeltKgM2;
    const double dissolved = planet.carbon.equilibratingMol * chemistry::CarbonDioxideMolarKg / area;
    constexpr double OxidizedUpperMantleShare = 0.166; // above ~410 km diamond-saturation redox boundary (Hirschmann 2012)
    const double equilibrium = 4.4e-12 * pressure.carbonPa * (OxidizedUpperMantleShare * melt);
    require(melt > 0.0 && dissolved > 0.0 && std::abs(dissolved - equilibrium) <= 1.0e-11 * equilibrium &&
            carbon::carbonBudgetError(planet::planetCarbonView(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
            "the first thermal state closes water and dissolved carbon against shared gas partial pressures");

    const auto cooling = carbon::magmaCarbonAt(planet::planetCarbonView(planet), 0.5 * melt);
    require(sameBudget(cooling.liquidShare, 1.0 / (1.0 + 0.002)),
            "the candidate crystal uptake competes with the connected melt for the same carbon");
    auto sealed = planet;
    sealed.state.magmaOceanClosed = true;
    require(carbon::magmaCarbonAt(planet::planetCarbonView(sealed), melt).mobileKgM2 == 0.0,
            "sealed mantle bypasses rapid magma-ocean gas exchange");
}

void checkMantleConvectionSpeed() {
    const double reference = mantle::mantleConvectionSpeed(1600.0, 288.0);
    require(sameBudget(reference, 0.04), "the reference mantle convection scale is 4 cm per year");
    require(mantle::mantleConvectionSpeed(1800.0, 288.0) > reference &&
            mantle::mantleConvectionSpeed(1600.0, 1300.0) < reference,
            "mantle convection responds to mantle and boundary temperature");
    require(mantle::mantleConvectionSpeed(1600.0, 1600.0) == 0.0 &&
            mantle::mantleConvectionSpeed(1600.0, 1700.0) == 0.0,
            "an isothermal or stably stratified column supplies no convective motion");
}

std::pair<planet::Planet, planet::Planet> condensationCheckpoints(const planet::Planet& molten) {
    // Bracket the transition by state, then locate the last dry and first
    // wet committed snapshots. Keep the test independent of model age.
    auto dry = molten;
    auto wet = molten;
    double dryAge = molten.time;
    for (double age = 1.0e5; age <= 1.0e9; age *= 2.0) {
        wet = seekPlanet(dry, age);
        if (wet.ocean.surfaceWater > 0.0) break;
        dry = std::move(wet);
        dryAge = age;
    }
    require(wet.ocean.surfaceWater > 0.0, "the cooling planet reaches liquid-water conditions");
    while (wet.time - dryAge > 1.0) {
        const double age = std::midpoint(dryAge, wet.time);
        auto bridge = seekPlanet(dry, age);
        if (bridge.ocean.surfaceWater > 0.0) {
            wet = std::move(bridge);
        } else {
            dry = std::move(bridge);
            dryAge = age;
        }
    }
    const double committedDryAge = dry.time;
    const double committedWetAge = wet.time;
    return {seekPlanet(dry, committedDryAge), seekPlanet(wet, committedWetAge)};
}

int wetCells(const planet::Planet& planet) {
    int count = 0;
    for (int i = 0; i < planet.grid->cells; ++i)
        if (planet.ocean.oceanWet[i] || planet.ocean.marinePoolLevel[i] > planet.topography.elevation[i]) ++count;
    return count;
}

void checkConductiveColumnLoad() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr double crust = 6000.0, lid = 90'000.0;
    constexpr double contrast = 1200.0, root = lid - crust;
    planet.crust.basalt[0] = crust * planet.grid->area[0];
    planet.lid.solidLid[0] = lid;
    planet.state.surfaceThermalResponse = 0.0;
    planet.climate.surfaceKelvin = petrology::PrimordialSolidusK;
    const auto warm = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    planet.climate.surfaceKelvin -= contrast;
    const auto cold = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    const double basaltMid = 0.5 * crust;
    const double basaltThermal = crust * petrology::BasaltDensity * petrology::LithosphereExpansion * contrast * (1.0 - basaltMid / lid);
    const double rootExtra = petrology::AsthenosphereDensity * petrology::LithosphereExpansion * contrast * root * root / (2.0 * lid);
    const double extra = rootExtra + basaltThermal;
    const double sinkingExtra = petrology::MantleDensity * petrology::LithosphereExpansion * contrast * root * root / (2.0 * lid) + basaltThermal;
    const double warmPressure = 0.5 * physics::Gravity * petrology::BasaltDensity * (1.0 - petrology::BasaltDensity / petrology::AsthenosphereDensity) * crust * crust;
    const double coldPressure = warmPressure +
        physics::Gravity * (basaltThermal * (crust - basaltMid) - rootExtra * root / 3.0
                            - extra * (petrology::BasaltDensity * crust + 0.5 * extra) / petrology::AsthenosphereDensity);
    require(sameBudget(warm.crustM, crust) && warm.crustM == cold.crustM &&
            sameBudget(warm.airyM - cold.airyM, extra / petrology::AsthenosphereDensity) && warm.airyM > 0.0 && cold.airyM < 0.0 &&
            sameBudget(cold.sinking.excessKgM2, sinkingExtra + (petrology::BasaltDensity - petrology::MantleDensity) * crust),
            "a cold plate reaches negative buoyancy through the mantle root with its rock volume conserved");
    require(sameBudget(warm.potential, warmPressure) && sameBudget(cold.potential, coldPressure),
            "the same compensated mass and depth moment set gravitational pressure");

    planet.lid.solidLid[0] = 2500.0f;
    planet.crust.felsic[0] = 500.0 * planet.grid->area[0];
    planet.crust.magmaticCrust.resize(size_t(planet.grid->cells));
    planet.crust.magmaticCrust[0].intrusion.volume = 7000.0 * planet.grid->area[0];
    const auto thin = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    require(sameBudget(thin.sinkingLidM, 2000.0) && sameBudget(thin.sinking.basaltShare, 2000.0 / crust),
            "a thin lid carries the enclosed basalt even when deeper magma stays in place");
}

void checkTrack1ContinentalStructure() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const grid::IcoGrid& grid = *planet.grid;
    const double area0 = grid.area[0];
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = 1600.0;
    planet.climate.surfaceKelvin = 288.0;
    std::fill(planet.crust.magmaShare.begin(), planet.crust.magmaShare.end(), 0.0f);
    std::fill(planet.mantleTemp.begin(), planet.mantleTemp.end(), 0.0f);

    // 1. Buried mafic basement densifies uniformly at 1.15-1.95 GPa (Green & Ringwood 1967;
    //    Ito & Kennedy 1971; Jull & Kelemen 2001) matching SphereCrust.cpp, while unburied
    //    oceanic basalt stays at reference BasaltDensity (2990 kg/m³).
    planet.crust.felsic[0] = 0.0;
    planet.crust.basalt[0] = 35'000.0 * area0;
    planet.lid.solidLid[0] = 90'000.0f;
    const auto oceanicThick = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    require(sameBudget(oceanicThick.crustM, 35'000.0),
            "unburied oceanic basalt stays at reference BasaltDensity below 1.15 GPa onset");

    const double onsetFelsicM = 0.90e9 / (physics::Gravity * petrology::FelsicDensity);
    planet.crust.felsic[0] = onsetFelsicM * area0;
    planet.crust.basalt[0] = 10'000.0 * area0;
    planet.crust.cratonKeel.assign(size_t(grid.cells), 0.0f);
    const auto buriedOnset = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    require(std::abs(buriedOnset.crustM - (onsetFelsicM + 10'000.0)) < 1.0,
            "mafic basement below the 1.15 GPa garnet-granulite onset stays uncompressed at BasaltDensity");

    const double eclogiteFelsicM = 1.95e9 / (physics::Gravity * petrology::FelsicDensity);
    planet.crust.felsic[0] = eclogiteFelsicM * area0;
    const auto buriedEclogite = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    const double expectedEclogiteBasaltM = 10'000.0 * (petrology::BasaltDensity / buriedEclogite.basaltDensityKgM3);
    require(buriedEclogite.basaltDensityKgM3 > petrology::MantleDensity &&
            buriedEclogite.basaltDensityKgM3 <= petrology::ResidualDensity &&
            std::abs(buriedEclogite.crustM - (eclogiteFelsicM + expectedEclogiteBasaltM)) < 1.0,
            "mafic basement buried at 1.95 GPa densifies mass-conservingly above MantleDensity via Perple_X MaficReaction");

    // 2. Tapered subcrustal cratonic depletion (Jordan 1978; Schutt & Lesher 2006; Fleitout &
    //    Froidevaux 1982): offsets cold-root density across the full subcrustal root with non-inverted
    //    (1 - d/root) stratigraphy so deep cold shields trend toward isopycnicity.
    planet.crust.basalt[0] = 0.0;
    planet.crust.felsic[0] = 35'000.0 * area0;
    planet.lid.solidLid[0] = 200'000.0f;
    planet.crust.cratonKeel[0] = 0.0f;
    const auto deepNoKeel = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    planet.crust.cratonKeel[0] = 1.0f;
    const auto deepWithKeel = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    require(deepWithKeel.airyM > deepNoKeel.airyM + 500.0 &&
            deepWithKeel.sinking.thermalExcessKgM2 < deepNoKeel.sinking.thermalExcessKgM2 &&
            deepWithKeel.sinking.thermalExcessKgM2 >= 0.0 &&
            deepWithKeel.potential > deepNoKeel.potential,
            "tapered cratonic root depletion offsets thermal cooling without inverted stratigraphy");

    // 3. Burial diagenesis (>4 km sediment compacts into crystalline rock with exact mass conservation),
    //    MaxLithosphereDepthM = 300 km ceiling, and lower-crustal Poiseuille channel flow conservation.
    auto ex = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& eg = *ex.grid;
    ex.state.surfaceThermalResponse = 0.0;
    ex.state.mantlePotentialKelvin = 1600.0;
    ex.climate.surfaceKelvin = 288.0;
    std::fill(ex.crust.magmaShare.begin(), ex.crust.magmaShare.end(), 0.0f);
    std::fill(ex.mantleTemp.begin(), ex.mantleTemp.end(), 0.0f);
    std::fill(ex.lid.solidLid.begin(), ex.lid.solidLid.end(), 80'000.0f);
    ex.lid.solidLid[0] = 600'000.0f; // extreme runaway lid must clamp <= 300 km
    ex.crust.cratonKeel.assign(size_t(eg.cells), 0.0f);
    ex.crust.cratonKeel[0] = 1.0f;
    const double sedFelsic = 8'000.0 * (petrology::SedimentDensity / petrology::FelsicDensity) * eg.area[0];
    const double sedBasalt = 2'000.0 * (petrology::SedimentDensity / petrology::BasaltDensity) * eg.area[0];
    ex.crust.sediment[0] = sedFelsic;
    ex.crust.basaltSediment[0] = sedBasalt;
    ex.ledger.initialFelsic += sedFelsic;
    ex.ledger.interiorBasalt -= sedBasalt;
    // Overthickened orogen next to continental neighbour exercises conservative Poiseuille flow.
    const size_t nb = size_t(eg.neighbors[0][0]);
    ex.crust.felsic[0] = 70'000.0 * eg.area[0];
    ex.crust.felsic[nb] = 30'000.0 * eg.area[nb];
    ex.ledger.initialFelsic += ex.crust.felsic[0] + ex.crust.felsic[nb];
    const double beforeTotalFelsic = std::accumulate(ex.crust.felsic.begin(), ex.crust.felsic.end(), 0.0)
        + std::accumulate(ex.crust.sediment.begin(), ex.crust.sediment.end(), 0.0);
    const auto totalBasaltOf = [](const planet::Planet& p) {
        double sum = std::accumulate(p.crust.basalt.begin(), p.crust.basalt.end(), 0.0)
            + std::accumulate(p.crust.basaltSediment.begin(), p.crust.basaltSediment.end(), 0.0)
            + p.ledger.interiorBasalt;
        for (const auto& alt : p.crust.alteredCrust) sum += alt.residue + alt.granulite;
        return sum;
    };
    const double beforeTotalBasalt = totalBasaltOf(ex);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(ex), 10.0e6);
    const double afterTotalFelsic = std::accumulate(ex.crust.felsic.begin(), ex.crust.felsic.end(), 0.0)
        + std::accumulate(ex.crust.sediment.begin(), ex.crust.sediment.end(), 0.0);
    const double afterTotalBasalt = totalBasaltOf(ex);
    require(ex.lid.solidLid[0] <= 300'000.0f + 1.0f,
            "asthenospheric shear ceiling caps runaway conductive lithosphere roots at <= 300 km");
    require(ex.crust.sediment[0] < sedFelsic && ex.crust.basaltSediment[0] < sedBasalt &&
            ex.crust.felsic[nb] > 30'000.0 * eg.area[nb] + 1.0 &&
            sameBudget(beforeTotalFelsic, afterTotalFelsic) &&
            sameBudget(beforeTotalBasalt, afterTotalBasalt) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(ex)) < 1.0e-12,
            "burial diagenesis and lower-crustal channel flow compact deep sediment and spread overthickened orogens conservatively");

    // 4. Hypsometry measurement and gate contract check.
    geomorphology::Hypsometry ideal{};
    ideal.hasOcean = true;
    ideal.landShare = 0.28;
    ideal.bands[0] = 0.26;
    ideal.bands[1] = 0.14;
    ideal.bands[2] = 0.20;
    ideal.bands[3] = 0.22;
    ideal.bands[4] = 0.10;
    ideal.bands[5] = 0.05;
    ideal.bands[6] = 0.03;
    ideal.meanLandM = 850.0;
    ideal.landQuartilesM[0] = 180.0;
    ideal.landQuartilesM[1] = 520.0;
    ideal.landQuartilesM[2] = 1400.0;
    ideal.landP95M = 3400.0;
    ideal.landMaxM = 5800.0;
    ideal.meanOceanM = -3650.0;
    ideal.shelfShareOfOcean = 0.06;
    ideal.endorheicShare = 0.18;
    ideal.plains = 0.25;
    ideal.lowlands = 0.20;
    ideal.hills = 0.20;
    ideal.plateaus = 0.20;
    ideal.mountains = 0.15;
    require(geomorphology::checkHypsometry(ideal).passed, "Earth-like hypsometry satisfies checkHypsometry");
    ideal.landQuartilesM[1] = 2600.0;
    require(!geomorphology::checkHypsometry(ideal).passed, "plateau-world median land height (2600 m) fails checkHypsometry");
}

void checkBalik1PhysicsKernels() {
    // 1.1 AirThermodynamics (McBride 2002; IAPWS R14-08/SR1-86; Ding & Pierrehumbert 2016)
    const radiation::AirColumnGas earthAir = radiation::airColumnGas({40.0, 21'000.0});
    const auto ptEarth = radiation::airPointThermodynamics(earthAir, 101'325.0, 288.15, 20.0);
    require(ptEarth.heatCapacityJkgK > 995.0 && ptEarth.heatCapacityJkgK < 1020.0 &&
            ptEarth.densityKgM3 > 1.18 && ptEarth.densityKgM3 < 1.26 &&
            ptEarth.pseudoadiabatKelvinPerM > 0.0035 && ptEarth.pseudoadiabatKelvinPerM < ptEarth.dryLapseKelvinPerM,
            "AirThermodynamics recovers Earth Cp, density, and moist pseudoadiabat < dry adiabat");
    const radiation::AirColumnGas co2Air = radiation::airColumnGas({10.0e5, 0.0});
    const auto ptCo2 = radiation::airPointThermodynamics(co2Air, 10.0e5, 288.15, 0.0);
    require(ptCo2.heatCapacityJkgK < ptEarth.heatCapacityJkgK - 100.0 &&
            radiation::airPressureAtHeight(101'325.0, 288.15, ptEarth.gasConstantJkgK, 0.0065, 5000.0, 216.0) < 60'000.0 &&
            radiation::airTemperatureAtHeight(288.15, 0.0065, 20'000.0, 216.0) == 216.0,
            "AirThermodynamics tracks CO2 heat capacity, hydrostatic pressure decay, and tropopause floor");

    // 1.2 Mantle depletion shift & basaltic capacity cap (Nielsen & Hopper 2004; Xie & Tackley 2004)
    require(petrology::peridotiteDepletionShiftK(petrology::PrimordialBasaltFraction) == 0.0 &&
            petrology::peridotiteDepletionShiftK(0.12) > 20.0 && petrology::peridotiteDepletionShiftK(0.0) > 85.0,
            "peridotiteDepletionShiftK increases monotonically with extracted basalt fraction");
    const auto fertileMelt = mantle::decompressionMelting(1650.0, 30'000.0, 0.0, 0.0, petrology::PrimordialBasaltFraction);
    const auto depletedMelt = mantle::decompressionMelting(1650.0, 30'000.0, 0.0, 0.0, 0.10);
    const auto barrenMelt = mantle::decompressionMelting(1650.0, 30'000.0, 0.0, 0.0, 0.0);
    require(fertileMelt.meltColumnM > depletedMelt.meltColumnM && depletedMelt.meltColumnM > 0.0 &&
            barrenMelt.meltColumnM == 0.0,
            "mantle basalt depletion reduces decompression melting and stops at barren peridotite");

    // 1.3 BasaltCarbonSolubility LUT (Duan & Zhang 2006; Pan et al. 1991)
    require(petrology::basaltCarbonCapacityMolPerKg(0.0) == 0.0 &&
            petrology::basaltCarbonCapacityMolPerKg(1.0e5) > 0.0 &&
            petrology::basaltCarbonCapacityMolPerKg(1.0e8) > petrology::basaltCarbonCapacityMolPerKg(1.0e5) &&
            petrology::basaltCarbonCapacityMolPerKg(1.0e9) > petrology::basaltCarbonCapacityMolPerKg(5.0e8) &&
            petrology::basaltCarbonCapacityMolPerKg(2.0e9) > petrology::basaltCarbonCapacityMolPerKg(1.0e9),
            "BasaltCarbonSolubility LUT rises monotonically from 1 bar through 2 GPa");

    // 1.4 Pressure-dependent craton root buoyancy (Schutt & Lesher 2006; Hernlund et al. 2008)
    const double rho3 = tectonics::mantleRootDensityAnomalyKgM3(30.0, 3.0e9);
    const double rho5 = tectonics::mantleRootDensityAnomalyKgM3(30.0, 5.0e9);
    require(rho3 < -25.0 && rho3 > -38.0 && rho5 < rho3 && rho5 > -48.0,
            "Schutt-Lesher cratonic root buoyancy strengthens from ~30 kg/m3 at 3 GPa to ~42 kg/m3 at 5 GPa");

    // 1.6 CrustFluidDarcy (Ingebritsen & Manning 1999; Lyubetskaya & Ague 2010)
    const double hostRock = 5'000.0 * 1.0e10;
    const double hydroStock = petrology::CrustFluidPorosity * hostRock;
    const petrology::CrustFluidPath shallowPath{5'000.0, 1.0e10, hostRock, 50.0e6, 145.0e6};
    const petrology::CrustFluidPath deepPath{30'000.0, 1.0e10, hostRock, 300.0e6, 870.0e6};
    require(petrology::crustFluidDischargeM3(shallowPath, hydroStock, 1.0e3 * astronomy::JulianYear) == 0.0 &&
            petrology::crustFluidDischargeM3(shallowPath, hydroStock + 1.0e12, 1.0e3 * astronomy::JulianYear) >
            petrology::crustFluidDischargeM3(deepPath, hydroStock + 1.0e12, 1.0e3 * astronomy::JulianYear) &&
            petrology::crustFluidDischargeM3(deepPath, hydroStock + 1.0e12, 1.0e3 * astronomy::JulianYear) > 0.0,
            "CrustFluidDarcy holds hydrostatic pore stock and drains shallow crust faster than deep crust");
}

void checkFlexuralLoad() {
    auto planet = evolveStandardPlanet(42, 0.0);
    const auto& grid = *planet.grid;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.lithosphereM = 85'000.0;
    planet.climate.surfaceKelvin = 288.0;
    planet.ocean.surfaceWater = 0.0;
    planet.ocean.oceanWet.assign(size_t(grid.cells), 0);
    std::fill(planet.crust.magmaShare.begin(), planet.crust.magmaShare.end(), 0.0f);
    std::fill(planet.mantleTemp.begin(), planet.mantleTemp.end(), 0.0f);
    std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), float(planet.state.lithosphereM));
    planet.crust.alteredCrust.assign(size_t(grid.cells), {});
    isostasy::updateElevation(planet::planetElevationContext(planet));
    const double floor = planet.topography.elevation.front();

    // 1. External surface load (unconsolidated sediment pile) obeys Airy uniformly and
    //    forms an elastically supported rise with a peripheral flexural moat when localized.
    const double baseAiry = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0).airyM;
    constexpr double thickness = 1000.0;
    const double sedFelsicM = thickness * (petrology::SedimentDensity / petrology::FelsicDensity);
    for (int i = 0; i < grid.cells; ++i) planet.crust.sediment[size_t(i)] = sedFelsicM * grid.area[size_t(i)];
    const double airyHeight = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0).airyM - baseAiry;
    isostasy::updateElevation(planet::planetElevationContext(planet));
    require(std::abs(planet.topography.elevation.front() - floor - airyHeight) < 0.01,
            "a uniform external surface load gives its Airy elevation at finite rigidity");

    std::fill(planet.crust.sediment.begin() + 1, planet.crust.sediment.end(), 0.0);
    isostasy::updateElevation(planet::planetElevationContext(planet));
    const double localRise = planet.topography.elevation.front() - floor;
    double heightIntegral = 0.0;
    for (int i = 0; i < grid.cells; ++i)
        heightIntegral += (planet.topography.elevation[size_t(i)] - floor) * grid.area[size_t(i)] / grid.area[0];
    require(localRise > airyHeight + 1.0 && localRise < thickness &&
                planet.topography.elevation[size_t(grid.neighbors[0][0])] < floor &&
                std::abs(heightIntegral - airyHeight) < 0.05,
            "localized external load retains thickness above a flexural moat shared with neighbours");

    // 2. W4-C1: Adding +10 km of dense basal eclogite (3490 kg/m³) produces net SUBSIDENCE
    //    (Airy subsidence long-wavelength, smoothly flexed locally), NEVER uplift.
    std::fill(planet.crust.sediment.begin(), planet.crust.sediment.end(), 0.0);
    constexpr double eclogiteM = 10'000.0;
    const double eclogiteBasaltEq = eclogiteM * (petrology::ResidualDensity / petrology::BasaltDensity);
    for (int i = 0; i < grid.cells; ++i)
        planet.crust.alteredCrust[size_t(i)].residue = eclogiteBasaltEq * grid.area[size_t(i)];
    const double expectedEclogiteAiry = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0).airyM - baseAiry;
    isostasy::updateElevation(planet::planetElevationContext(planet));
    require(std::abs(planet.topography.elevation.front() - floor - expectedEclogiteAiry) < 0.05 && expectedEclogiteAiry < -150.0,
            "uniform 10 km dense basal eclogite subsides to its Airy equilibrium");
    for (int i = 1; i < grid.cells; ++i) planet.crust.alteredCrust[size_t(i)].residue = 0.0;
    isostasy::updateElevation(planet::planetElevationContext(planet));
    require(planet.topography.elevation.front() < floor - 50.0,
            "localized 10 km dense basal eclogite strictly subsides and never builds a mountain");
    planet.crust.alteredCrust[0].residue = 0.0;

    // 3. W4-C1: Localized Moho felsic root flexes smoothly (no uncompensated +20 km spike).
    planet.crust.felsic[0] = 40'000.0 * grid.area[0];
    const double felsicAiry = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0).airyM - baseAiry;
    isostasy::updateElevation(planet::planetElevationContext(planet));
    require(planet.topography.elevation.front() - floor > 0.0 && planet.topography.elevation.front() - floor <= felsicAiry + 1.0,
            "localized 40 km Moho felsic root flexes smoothly without exceeding its Airy height");
    planet.crust.felsic[0] = 0.0;

    // 4. W4-C1: Broken-plate subduction trench depresses donor without dragging down the overriding arc,
    //    and forms a subtle seaward flexural outer-rise bulge beyond the trench.
    planet.tectonics.slabPullMass.assign(size_t(grid.cells), {});
    const int overrideCell = grid.neighbors[0][0];
    const int edgeIdx = grid.cellEdges[0][0];
    planet.tectonics.slabPullMass[0][0] = 4.0e12 * grid.edges[size_t(edgeIdx)].length;
    auto parallelPlanet = planet;
    isostasy::updateElevation(planet::planetElevationContext(planet));
    const double trenchDrop = floor - planet.topography.elevation[0];
    const double arcDrop = floor - planet.topography.elevation[size_t(overrideCell)];
    double maxOuterRise = 0.0;
    for (int i = 1; i < grid.cells; ++i) {
        if (i == overrideCell) continue;
        maxOuterRise = std::max(maxOuterRise, double(planet.topography.elevation[size_t(i)]) - floor);
    }
    require(trenchDrop > 500.0 && arcDrop < 0.25 * trenchDrop && maxOuterRise > 0.5,
            "broken-plate subduction trench depresses donor asymmetrically with a seaward outer-rise bulge");

    const auto serialElevation = planet.topography.elevation;
    const auto serialCurvature = planet.topography.curvature;
    core::Workers workers(4);
    isostasy::updateElevation(planet::planetElevationContext(parallelPlanet), &workers);
    require(serialElevation == parallelPlanet.topography.elevation && serialCurvature == parallelPlanet.topography.curvature,
            "parallel flexure preserves the exact serial elevation and curvature");

    // 5. W4-C1: Submarine restoring buoyancy (Watts 2001 Eq. 3.16) gives exact 1-shot submarine Airy
    //    without kNorm^2 double-counting, caps trench drawdown at <= 6500 m, and cold cratons flex
    //    more stiffly (Te 60-100 km) than warm decoupled orogens (Te 5-15 km).
    {
        auto sea = evolveStandardPlanet(42, 0.0);
        sea.state.surfaceThermalResponse = 0.0;
        sea.state.lithosphereM = 85'000.0;
        sea.climate.surfaceKelvin = 288.0;
        sea.ocean.seaLevel = 0.0;
        sea.ocean.surfaceWater = 1.0e18;
        sea.ocean.oceanWet.assign(size_t(grid.cells), 1);
        std::fill(sea.crust.magmaShare.begin(), sea.crust.magmaShare.end(), 0.0f);
        std::fill(sea.mantleTemp.begin(), sea.mantleTemp.end(), 0.0f);
        std::fill(sea.lid.solidLid.begin(), sea.lid.solidLid.end(), 85'000.0f);
        isostasy::updateElevation(planet::planetElevationContext(sea));
        const double seaFloor = sea.topography.elevation[0];
        const double airyDry = tectonics::columnLoadAt(planet::planetColumnLoadView(sea), 0).airyM;
        const double testRefDatum = tectonics::referenceDatumM();
        const double expectedSubElev = testRefDatum + (airyDry - (physics::SeawaterDensity / petrology::AsthenosphereDensity) * (0.0 - testRefDatum))
            / ((petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity);
        require(std::abs(seaFloor - expectedSubElev) < 0.05,
                "submarine uniform floor reaches exact 1-shot Watts submarine Airy elevation without kNorm^2 bias");
        // Huge slab pull saturates at the physical per-trench-metre ceiling MaxNetSlabPullNPerM * edgeLen
        // (Schellart 2004; Conrad & Lithgow-Bertelloni 2002) and conserves exact integrated vertical force.
        sea.tectonics.slabPullMass.assign(size_t(grid.cells), {});
        sea.tectonics.slabPullMass[0][0] = 1.0e16 * grid.edges[size_t(edgeIdx)].length;
        isostasy::updateElevation(planet::planetElevationContext(sea));
        const double maxSubTrench = seaFloor - sea.topography.elevation[0];
        const double subKNorm = (petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity;
        double integratedForceM3 = 0.0;
        for (int i = 0; i < grid.cells; ++i)
            integratedForceM3 += grid.area[size_t(i)] * subKNorm * (seaFloor - double(sea.topography.elevation[size_t(i)]));
        const double expectedForceM3 = (tectonics::MaxNetSlabPullNPerM * grid.edges[size_t(edgeIdx)].length)
            / (petrology::AsthenosphereDensity * physics::Gravity);
        require(maxSubTrench > 200.0 && maxSubTrench <= 6550.0
                    && std::abs(integratedForceM3 - expectedForceM3) / expectedForceM3 < 1.0e-3,
                "submarine trench load caps at MaxNetSlabPullNPerM * edgeLen and conserves exact integrated vertical force");

        // Cold craton (high Te) supports a localized sediment load more rigidly than a warm decoupled orogen.
        auto craton = planet;
        craton.time = astronomy::PresentAge;
        craton.tectonics.slabPullMass.clear();
        std::fill(craton.crust.felsic.begin(), craton.crust.felsic.end(), 35'000.0 * grid.area[0]);
        craton.crust.cratonKeel.assign(size_t(grid.cells), 1.0f);
        std::fill(craton.lid.solidLid.begin(), craton.lid.solidLid.end(), 140'000.0f);
        auto orogen = craton;
        orogen.crust.cratonKeel.assign(size_t(grid.cells), 0.0f);
        std::fill(orogen.lid.solidLid.begin(), orogen.lid.solidLid.end(), 45'000.0f);
        isostasy::updateElevation(planet::planetElevationContext(craton));
        isostasy::updateElevation(planet::planetElevationContext(orogen));
        const double cratonBase = craton.topography.elevation[0], orogenBase = orogen.topography.elevation[0];
        craton.crust.sediment[0] = orogen.crust.sediment[0] = 2000.0 * (petrology::SedimentDensity / petrology::FelsicDensity) * grid.area[0];
        isostasy::updateElevation(planet::planetElevationContext(craton));
        isostasy::updateElevation(planet::planetElevationContext(orogen));
        const double cratonRise = craton.topography.elevation[0] - cratonBase;
        const double orogenRise = orogen.topography.elevation[0] - orogenBase;
        require(cratonRise > orogenRise + 50.0,
                "cold coupled craton supports a localized surface load more rigidly than a warm decoupled orogen");
    }
    planet.tectonics.slabPullMass.clear();
}

void checkSlabContact() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    const auto& neighbors = grid.neighbors[0];
    const auto& wetFace = grid.edges[grid.cellEdges[0][0]];
    constexpr double years = 2.0e6;
    constexpr double continental = 15'000.0;
    constexpr double sourceLid = 90'000.0, peerLid = 20'000.0;
    planet.climate.surfaceKelvin = 300.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.ledger.dissolvedWater = 0.0;
    planet.ledger.trappedWater = 0.0;
    planet.lid.solidLid[0] = sourceLid;
    planet.lid.solidLid[neighbors[0]] = peerLid;
    constexpr double area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double startingMeanLid = (sourceLid * grid.area[0] + peerLid * grid.area[neighbors[0]]) / area;
    planet.state.lithosphereM = startingMeanLid;
    planet.crust.magmaShare[0] = planet.crust.magmaShare[neighbors[0]] = 0.0f;
    planet.crust.felsic[0] = continental * grid.area[0];
    planet.crust.basalt[0] = 5000.0 * grid.area[0];
    planet.tectonics.slabBasalt[0][0] = 1.0;
    planet.tectonics.slabBasalt[0][1] = 2.0e12;
    planet.ledger.interiorBasalt -= planet.crust.basalt[0] + planet.tectonics.slabBasalt[0][1] + 1.0;
    planet.ledger.initialFelsic += planet.crust.felsic[0];
    planet.crust.alteredCrust.resize(size_t(grid.cells));
    planet.crust.alteredCrust[0] = {1.0e13, 2.0e13, 0.0};
    planet.ledger.boundWater = 3.0e13;
    const double vapor = vaporWaterVolume(planet);
    const auto load = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    const double massExcess = load.sinking.excessKgM2;
    require(load.airyM > 0.0 && massExcess > 0.0,
            "a retained felsic cap can float over a negatively buoyant sinking package");
    planet.lid.velocity[0] = wetFace.normal * (wetFace.left == 0 ? 0.1 : -0.1);

    const auto started = tectonics::subductCrust(planet::planetSubductionContext(planet), years);
    const auto queued = planet.tectonics.slabWater[0][0];
    const double basaltRemaining = planet.crust.basalt[0] / (5000.0 * grid.area[0]);
    const double lidRemaining = continental + (sourceLid - continental) * basaltRemaining;
    require(basaltRemaining < 1.0 && std::abs(planet.lid.solidLid[0] - lidRemaining) < 0.005 &&
            planet.crust.felsic[0] == continental * grid.area[0] && planet.lid.solidLid[neighbors[0]] == peerLid &&
            sameBudget(planet.state.lithosphereM, startingMeanLid - (sourceLid - planet.lid.solidLid[0]) * grid.area[0] / area),
            "sinking debits the thermal root and the crossing basalt while buoyant crust keeps its lid");
    require(started[neighbors[0]].basalt > 0.0 && started[neighbors[0]].water == 0.0 && started[neighbors[1]].basalt > 0.0 &&
            started[neighbors[1]].water == 0.0 && planet.ocean.surfaceWater == 0.0 && planet.ledger.trappedWater == 0.0 &&
            queued.shallow > 0.0 && queued.buried > 0.0 &&
            sameBudget(queued.shallow + queued.buried, planet.ledger.slabWater) &&
            sameBudget(vapor, vaporWaterVolume(planet)) && waterBudgetError(planet) < 1.0e-12,
            "newly subducted hydration stays in its own slab while the older dry contact drains");

    const double queuedMass = planet.tectonics.slabPullMass[0][0];
    require(sameBudget(queuedMass, (1.0 - basaltRemaining) * grid.area[0] * massExcess) &&
            planet.tectonics.slabPullMass[0][1] == 0.0, "only the admitted column's negative buoyancy joins the contact");
    const geometry::Vec3 up = grid.centre[0];
    const geometry::Vec3 towardFace = wetFace.normal * (wetFace.left == 0 ? 1.0 : -1.0);
    const geometry::Vec3 towardTrench = normalized(towardFace - up * dot(towardFace, up));
    const geometry::Vec3 pull = tectonics::slabPullForceAt(*planet.grid, planet.lid, planet.tectonics, planet.state.lithosphereM, 0);
    const double wantedForce = queuedMass * physics::Gravity * 0.14;
    require(length(pull - towardTrench * wantedForce) <= 1.0e-12 * wantedForce &&
            length(tectonics::slabPullForceAt(*planet.grid, planet.lid, planet.tectonics, planet.state.lithosphereM, neighbors[0])) == 0.0,
            "the downgoing host takes the tangential pull toward its contact");
    std::vector<geometry::Vec3> forces(size_t(grid.cells)), target(size_t(grid.cells)), response(size_t(grid.cells));
    std::vector<double> screening(size_t(grid.cells));
    screening[0] = screening[neighbors[0]] = 2.0e12;
    forces[0] = pull;
    rheology::solveLidMomentum(grid, screening, target, response, nullptr, {}, {}, forces);
    const geometry::Vec3 expected = pull * (astronomy::JulianYear / (grid.area[0] * petrology::BasalDrag));
    require(length(response[0] - expected) <= 1.0e-12 * length(expected) && length(response[neighbors[0]]) == 0.0,
            "force assembly converts the integrated Newtons into basal-drag velocity once");
    std::vector<double> halfDrag(size_t(grid.cells), 0.5);
    std::vector<geometry::Vec3> scaledResponse(size_t(grid.cells));
    rheology::solveLidMomentum(grid, screening, target, scaledResponse, nullptr, {}, {}, forces, nullptr, halfDrag);
    require(length(scaledResponse[0] - expected * 2.0) <= 1.0e-12 * length(expected * 2.0),
            "differential basal drag scales force-driven plate speed inversely");

    planet.lid.velocity[0] = {};
    const auto supplied = tectonics::subductCrust(planet::planetSubductionContext(planet), years);
    const double fraction = -std::expm1(-years / 24.0e6);
    const double returned = fraction * (0.96 * queued.shallow + 0.92 * queued.buried);
    const double retained = fraction * (queued.shallow + queued.buried) - returned;
    require(supplied[neighbors[0]].basalt > 0.0 && sameBudget(supplied[neighbors[0]].water, returned) &&
            supplied[neighbors[1]].basalt > 0.0 && supplied[neighbors[1]].water == 0.0 &&
            supplied[neighbors[2]] == tectonics::ArcSupply{}, "water and rock arrive through the same contact after transit");
    require(sameBudget(planet.ocean.surfaceWater, returned) && sameBudget(planet.ledger.trappedWater, retained) &&
            sameBudget(planet.ledger.slabWater, (1.0 - fraction) * (queued.shallow + queued.buried)) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
            "slab drainage conserves water through surface return and mantle retention");
    require(sameBudget(planet.tectonics.slabPullMass[0][0], queuedMass * (1.0 - fraction)),
            "attached pull weakens as the old slab leaves its upper mantle transit");
    auto refrozen = planet;
    refrozen.lid.solidLid[0] = 0.0f;
    refrozen.climate.surfaceKelvin = 500.0;
    refrozen.state.surfaceThermalResponse = 0.0;
    tectonics::solvePlateRheology(planet::planetTectonicsContext(refrozen), years, {}, nullptr);
    require(refrozen.lid.solidLid[0] > 0.0f && length(tectonics::slabPullForceAt(*refrozen.grid, refrozen.lid, refrozen.tectonics, refrozen.state.lithosphereM, 0)) == 0.0 &&
            refrozen.tectonics.slabBasalt == planet.tectonics.slabBasalt &&
            refrozen.ledger.slabWater == planet.ledger.slabWater,
            "a refrozen host stays detached while its former slab continues in transit");
    planet.lid.solidLid[0] = 0.0f;
    require(length(tectonics::slabPullForceAt(*planet.grid, planet.lid, planet.tectonics, planet.state.lithosphereM, 0)) == 0.0, "an open column has no mechanical attachment");
    tectonics::subductCrust(planet::planetSubductionContext(planet), years);
    require(planet.tectonics.slabPullMass[0][0] == 0.0, "opening the lid detaches its slab");
}

void checkPartialSlabLayers() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    const auto& face = grid.edges[grid.cellEdges[0][0]];
    const int peer = grid.neighbors[0][0];
    const double area = grid.area[0];
    constexpr double years = 2.0e6;
    constexpr double basaltM = 3000.0, sedimentM = 300.0, residueM = 26'000.0;
    planet.climate.surfaceKelvin = 300.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.lid.solidLid[peer] = 2000.0f;
    planet.crust.magmaShare[0] = planet.crust.magmaShare[peer] = 0.0f;
    const double basalt = basaltM * area;
    const double felsicSediment = 0.6 * sedimentM * area * petrology::SedimentDensity / petrology::FelsicDensity;
    const double basaltSediment = 0.4 * sedimentM * area * petrology::SedimentDensity / petrology::BasaltDensity;
    const double compactedSedM = petrology::compactSedimentColumn(felsicSediment / area, basaltSediment / area, 0.0).compactedThicknessM;
    planet.lid.solidLid[0] = float(basaltM + compactedSedM + 0.5 * residueM);
    const double residue = residueM * area * petrology::ResidualDensity / petrology::BasaltDensity;
    planet.crust.basalt[0] = basalt;
    planet.crust.sediment[0] = felsicSediment;
    planet.crust.basaltSediment[0] = basaltSediment;
    planet.crust.alteredCrust.resize(size_t(grid.cells));
    planet.crust.alteredCrust[0].residue = residue;
    planet.tectonics.slabBasalt[0][0] = 1.0;
    planet.ledger.interiorBasalt -= basalt + basaltSediment + residue + 1.0;
    planet.ledger.initialFelsic += felsicSediment;
    planet.lid.velocity[0] = face.normal * (face.left == 0 ? 0.1 : -0.1);
    const double expectedShare = (double(planet.lid.solidLid[0]) - basaltM - compactedSedM) / residueM;
    const auto load = tectonics::columnLoadAt(planet::planetColumnLoadView(planet), 0);
    require(load.sinking.excessKgM2 > 5.0e5 && std::abs(expectedShare - 0.5) < 1.0e-6 &&
            sameBudget(load.sinking.residueShare, expectedShare),
            "the measured solid part of dense residue can carry the shallower rock");

    const double initLidM = double(planet.lid.solidLid[0]);
    tectonics::subductCrust(planet::planetSubductionContext(planet), years);
    const double buoyancy = std::clamp(load.sinking.excessKgM2 / (petrology::MantleDensity * initLidM), 0.0, 1.0);
    const double swept = -std::expm1(-years * 0.1 * face.length * buoyancy / area);
    const double originalDeep = std::exp(-years / 24.0e6);
    require(sameBudget(planet.crust.basalt[0], basalt * (1.0 - swept)) &&
            sameBudget(planet.crust.sediment[0], felsicSediment * (1.0 - swept)) &&
            sameBudget(planet.crust.basaltSediment[0], basaltSediment * (1.0 - swept)) &&
            sameBudget(planet.crust.alteredCrust[0].residue, residue * (1.0 - expectedShare * swept)) &&
            sameBudget(planet.tectonics.slabBasalt[0][0], originalDeep + swept * (basalt + basaltSediment + expectedShare * residue)) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12,
            "both sediment provenances and only the supported dense residue leave with the swept slab area");
}

void checkForcedUnderthrust() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    const int edgeIndex = grid.cellEdges[0][0];
    const int peer = grid.neighbors[0][0];
    const auto& edge = grid.edges[edgeIndex];
    constexpr double years = 1.0e6;
    planet.climate.surfaceKelvin = 300.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = 1600.0;
    planet.lid.solidLid[0] = 60'000.0f;
    planet.lid.solidLid[peer] = 60'000.0f;
    planet.crust.magmaShare[0] = planet.crust.magmaShare[peer] = 0.0f;
    const double basalt = 40'000.0 * grid.area[0];
    planet.crust.basalt[0] = basalt;
    planet.crust.basalt[peer] = 52'000.0 * grid.area[peer];
    planet.ledger.interiorBasalt -= basalt + planet.crust.basalt[peer];
    planet.crust.alteredCrust.resize(size_t(grid.cells));
    planet.crust.alteredCrust[0] = {1.0e12, 2.0e12, 0.0};
    planet.ledger.dissolvedWater = planet.ledger.trappedWater = 0.0;
    planet.ledger.boundWater = 3.0e12;
    const double carbonate = 0.01 * std::min(planet.carbon.mantleMol, planet.carbon.silicateCalciumMol);
    planet.carbon.mantleMol -= carbonate;
    planet.carbon.silicateCalciumMol -= carbonate;
    planet.carbon.carbonateMol = carbonate;
    planet.lid.velocity[0] = edge.normal * (edge.left == 0 ? 0.01 : -0.01);
    std::vector<double> compression(grid.edges.size());
    compression[edgeIndex] = 1.0e10;
    tectonics::subductCrust(planet::planetSubductionContext(planet), years, nullptr, compression);
    require(planet.tectonics.underthrust.empty() && planet.crust.basalt[0] == basalt,
            "underthrusting needs enough normal force to overcome the hinge");

    compression[edgeIndex] = 1.0e14;
    const auto beforeBurial = tectonics::subductCrust(planet::planetSubductionContext(planet), years, nullptr, compression);
    require(planet.tectonics.underthrust.size() == 1 && planet.tectonics.underthrust.front().donor == 0 &&
            planet.tectonics.underthrust.front().path.signedAttachedKg < 0.0 && planet.crust.basalt[0] < basalt &&
            length(tectonics::slabPullForceAt(*planet.grid, planet.lid, planet.tectonics, planet.state.lithosphereM, 0)) == 0.0 && planet.tectonics.slabBasalt[0][0] == 0.0 &&
            std::ranges::all_of(beforeBurial, [](const tectonics::ArcSupply& matter) { return matter == tectonics::ArcSupply{}; }) &&
            planet.ledger.slabWater > 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
            "forced shallow entry carries actual rock and water before granting pull or feeding an arc");
    const auto shallow = tectonics::slabPathInventory(planet.tectonics.underthrust.front().path);
    require(shallow.carbonateMol > 0.0 && planet.carbon.slabMol == 0.0 &&
            carbon::carbonBudgetError(planet::planetCarbonView(planet)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(planet)) < 1.0e-12,
            "the carbonate burden waits in the shallow path and remains in both inventories");

    auto detached = planet;
    std::vector<uint8_t> opened(size_t(grid.cells));
    opened[peer] = 1;
    tectonics::subductCrust(planet::planetSubductionContext(detached), years, nullptr, {}, opened);
    require(detached.tectonics.underthrust.empty() && detached.ledger.slabWater == 0.0 &&
            detached.ledger.trappedWater > 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(detached)) < 1.0e-12 && waterBudgetError(detached) < 1.0e-12,
            "remelting a contact returns the shallow stock to the mantle without duplicating it on refreeze");

    auto stalled = planet;
    stalled.lid.velocity[0] = {};
    std::vector<double> zeroCompression(grid.edges.size());
    tectonics::subductCrust(planet::planetSubductionContext(stalled), 1.0, nullptr, zeroCompression);
    const auto stalledOneYear = stalled.tectonics.underthrust.empty()
        ? tectonics::SlabPathMaterial{}
        : tectonics::slabPathInventory(stalled.tectonics.underthrust.front().path);
    require(stalled.tectonics.underthrust.size() == 1 &&
            stalledOneYear.basalt > 0.99 * shallow.basalt &&
            stalled.crust.basalt[0] > planet.crust.basalt[0] &&
            stalled.ledger.interiorBasalt == planet.ledger.interiorBasalt &&
            stalled.carbon.mantleMol == planet.carbon.mantleMol &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(stalled)) < 1.0e-12 && waterBudgetError(stalled) < 1.0e-12 &&
            carbon::carbonBudgetError(planet::planetCarbonView(stalled)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(stalled)) < 1.0e-12,
            "a 1-year trench stall preserves the shallow slab instead of teleporting it to the mantle");

    tectonics::subductCrust(planet::planetSubductionContext(stalled), 5.0e6, nullptr, zeroCompression);
    require(stalled.tectonics.underthrust.empty() &&
            std::abs(stalled.crust.basalt[0] - basalt) <= 1.0e-9 * basalt &&
            std::abs(double(stalled.lid.solidLid[0]) - 60'000.0) <= 1.0 &&
            stalled.ledger.slabWater == 0.0 &&
            std::abs(stalled.ledger.boundWater - 3.0e12) <= 1.0e-9 * 3.0e12 &&
            std::abs(stalled.carbon.carbonateMol - carbonate) <= 1.0e-9 * carbonate &&
            stalled.ledger.interiorBasalt == planet.ledger.interiorBasalt &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(stalled)) < 1.0e-12 && waterBudgetError(stalled) < 1.0e-12 &&
            carbon::carbonBudgetError(planet::planetCarbonView(stalled)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(stalled)) < 1.0e-12,
            "an unforced buoyant shallow slab exhumes back to its donor plate with full rock, water and carbonate");

    auto held = planet;
    held.lid.velocity[0] = {};
    const double initialFarM = held.tectonics.underthrust.front().path.pending.front().farM;
    const double initialBasaltK = held.tectonics.underthrust.front().path.pending.front().intake.basaltKelvin;
    std::vector<double> holdCompression(grid.edges.size());
    holdCompression[edgeIndex] = 2.0e12;
    tectonics::subductCrust(planet::planetSubductionContext(held), 2.0e6, nullptr, holdCompression);
    require(held.tectonics.underthrust.size() == 1 &&
            held.tectonics.underthrust.front().path.pending.front().farM == initialFarM &&
            held.tectonics.underthrust.front().path.pending.front().intake.basaltKelvin > initialBasaltK &&
            held.crust.basalt[0] == planet.crust.basalt[0] &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(held)) < 1.0e-12 && waterBudgetError(held) < 1.0e-12 &&
            carbon::carbonBudgetError(planet::planetCarbonView(held)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(held)) < 1.0e-12,
            "trench compression above buoyancy holds a stalled shallow slab in place while it conducts heat");

    bool arrived = false;
    for (int step = 0; step < 32 && !arrived; ++step) {
        tectonics::subductCrust(planet::planetSubductionContext(planet), years, nullptr, compression);
        arrived = planet.tectonics.slabBasalt[0][0] > 0.0;
        if (step < 20) require(!arrived, "the first stock moves only by the accumulated accepted closure");
    }
    require(arrived && planet.tectonics.slabWater[0][0].shallow > 0.0 &&
            planet.carbon.slabMol > 0.0 && carbon::carbonBudgetError(planet::planetCarbonView(planet)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(planet)) < 1.0e-12 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
            "only stock that reaches depth enters the existing basalt and water transit");
}

void checkArcProjection() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(6, 6, 7));
    const auto& grid = *planet.grid;
    const auto& edge = grid.edges[grid.cellEdges[0][0]];
    const geometry::Vec3 toward = edge.normal * (edge.left == 0 ? 1.0 : -1.0);
    constexpr double basalt = 6.0e12, shallow = 4.0e10, buried = 1.0e10;
    constexpr double years = 2.0e6;
    planet.tectonics.slabWater.resize(size_t(grid.cells));
    planet.tectonics.slabWater[0][0] = {shallow, buried};
    planet.ledger.slabWater = shallow + buried;
    planet.tectonics.slabBasalt[0][0] = basalt;
    planet.ledger.interiorBasalt -= basalt;

    const auto arc = tectonics::subductCrust(planet::planetSubductionContext(planet), years);
    const double fraction = -std::expm1(-years / 24.0e6);
    double rock = 0.0, water = 0.0;
    geometry::Vec3 centre{};
    for (size_t i = 0; i < arc.size(); ++i) {
        if (arc[i].basalt > 0.0)
            require(dot(grid.centre[i], toward) > 0.0, "arc supply remains on the overriding side");
        rock += arc[i].basalt;
        water += arc[i].water;
        centre = centre + grid.centre[i] * arc[i].basalt;
        require(arc[i].water == planet.hydrology.freshwaterCellM3[i],
                "the returned fluid enters actual surface water in the wedge footprint");
    }
    const double offset = geometry::PlanetRadius * std::asin(dot(normalized(centre), toward));
    require(std::abs(offset - 227'500.0) < 1000.0 && offset > 0.5 * edge.distance &&
            sameBudget(rock, fraction * basalt) && sameBudget(water, fraction * (0.96 * shallow + 0.92 * buried)),
            "material reaches the wedge at the physical trench offset and closes both balances");
}

void checkSlabWaterExhaustion() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr double initialWater = 3.0e12;
    constexpr double residenceYears = 24.0e6;
    planet.ledger.dissolvedWater = 0.0;
    planet.ledger.trappedWater = 0.0;
    planet.tectonics.slabBasalt[0][0] = 1.0e15;
    planet.ledger.interiorBasalt -= planet.tectonics.slabBasalt[0][0];
    planet.tectonics.slabWater.resize(planet.grid->cells);
    planet.tectonics.slabWater[0][0] = {1.0e12, 2.0e12};
    planet.ledger.slabWater = std::nextafter(initialWater, 0.0);

    auto invalid = planet;
    invalid.ledger.slabWater *= 0.5;
    bool rejected = false;
    try {
        tectonics::subductCrust(planet::planetSubductionContext(invalid), residenceYears);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    require(rejected && invalid.ocean.surfaceWater == 0.0 && invalid.ledger.trappedWater == 0.0,
            "a slab water mismatch beyond rounding fails before crediting either destination");

    for (int step = 0; step < 40; ++step) {
        tectonics::subductCrust(planet::planetSubductionContext(planet), residenceYears);
        require(planet.ledger.slabWater == tectonics::slabWaterVolume(planet.tectonics),
                "the slab ledger follows physical stocks through repeated drainage");
    }
    require(planet.ledger.slabWater < 1.0e-4 &&
            sameBudget(planet.ocean.surfaceWater + planet.ledger.trappedWater + planet.ledger.slabWater, initialWater) &&
            waterBudgetError(planet) < 1.0e-12,
            "draining almost all of the slab water preserves the original allocation");
}

void checkMantleFeedback() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& crust = *planet.grid;
    const auto& mantle = planet.mantle.spectralBasis();
    const geometry::Vec3 gradient = normalized(geometry::Vec3{1.0, 1.0, 1.0});
    constexpr double boundary = 30'000.0;
    constexpr double nominalLid = 60'000.0;
    constexpr double nominal = petrology::SilicateConductivity / std::max(boundary, nominalLid);
    for (int cell = 0; cell < crust.cells; ++cell) {
        const double conductivity = nominal * (1.0 + 0.25 * dot(gradient, crust.centre[cell]));
        planet.lid.solidLid[cell] = float(petrology::SilicateConductivity / conductivity);
        planet.tectonics.slabBasalt[cell][0] = 6'000.0 * crust.area[cell];
    }
    std::vector<double> conductance, cooling;
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(planet), boundary, conductance, cooling);
    require(conductance.size() == size_t(mantle.nLat * mantle.nLon) && cooling.size() == conductance.size(),
            "every mantle node receives lid conductance and slab cooling");
    double integratedSlabFlux = 0.0;
    double maxSlabFlux = 0.0;
    for (int j = 0; j < mantle.nLat; ++j) {
        for (int i = 0; i < mantle.nLon; ++i) {
            const size_t node = size_t(j * mantle.nLon + i);
            const geometry::Vec3 sample{mantle.cosLat[j] * mantle.cosLon[i], mantle.cosLat[j] * mantle.sinLon[i], mantle.mu[j]};
            require(std::abs(conductance[node] / nominal - (1.0 + 0.25 * dot(gradient, sample))) < 0.006,
                    "the conductance from the actual lid maps to the same geographic mantle point");
            require(cooling[node] >= 0.0,
                    "attached slabs project non-negative down-dip cooling flux onto the mantle grid");
            maxSlabFlux = std::max(maxSlabFlux, cooling[node]);
            integratedSlabFlux += mantle.weight[j] * (2.0 * std::numbers::pi / mantle.nLon) * cooling[node];
        }
    }
    require(maxSlabFlux > 0.0 && integratedSlabFlux > 0.0,
            "attached slabs project positive down-dip cooling flux across the mantle grid");

    auto uniform = planet.mantle;
    auto withoutLid = planet.mantle;
    const std::vector<double> equivalent(conductance.size(), nominal);
    mantle::stepMantle(uniform, {equivalent, 1300.0}, {}, planet.time, 1.0e6);
    mantle::stepMantle(withoutLid, {}, {}, planet.time, 1.0e6);
    require(uniform.temp == withoutLid.temp,
            "uniform conductive loss preserves the evolution of existing thermal anomalies");
    std::fill(planet.mantle.temp.begin(), planet.mantle.temp.end(), 0.0);
    mantle::stepMantle(planet.mantle, {conductance, 1300.0}, {}, planet.time, 1.0e6);
    const auto outlets = std::ranges::minmax_element(conductance);
    const auto insulated = size_t(outlets.min - conductance.begin());
    const auto exposed = size_t(outlets.max - conductance.begin());
    require(planet.mantle.temp[insulated] > 0.0 && planet.mantle.temp[exposed] < 0.0,
            "the same incoming mantle temperature retains more heat under the thicker lid");
}

void checkCrustHydration() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const double area = planet.grid->area[0];
    planet.crust.basalt[0] = 1000.0 * area;
    planet.ledger.interiorBasalt -= planet.crust.basalt[0];
    planet.lid.solidLid[0] = 10'000.0f;
    planet.climate.surfaceKelvin = 290.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.surfacePressurePa = 101325.0;
    std::fill(planet.topography.elevation.begin(), planet.topography.elevation.end(), 500.0f);
    planet.topography.elevation[0] = 0.0f;

    tectonics::stepCrustWater(planet::planetCrustWaterContext(planet), 1.0e5);
    require(planet.crust.alteredCrust.empty() && planet.ledger.boundWater == 0.0,
            "dry exposed basalt takes up no water");
    const double liquid = 10.0 * area;
    planet.ocean.surfaceWater = planet.ocean.marineCellM3[0] = liquid;
    // The fixture moves water from the steam and melt inventory into a basin.
    planet.ledger.dissolvedWater = 0.0;
    ocean::solveSeaLevel({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory,
        planet.crust.primordialMafic.empty() ? std::span<const double>(planet.crust.felsic) : std::span<const double>{}});
    tectonics::stepCrustWater(planet::planetCrustWaterContext(planet), 1.0e5);
    require(planet.ledger.boundWater > 0.0 && planet.ledger.boundWater <= liquid &&
            sameBudget(planet.ledger.boundWater + planet.ocean.surfaceWater, liquid) &&
            planet.crust.alteredCrust[0].shallowWater == planet.ledger.boundWater && tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12,
            "hydrating basalt withdraws only the basin's available liquid and retains it in rock");
}

void checkCrustWaterRelease() {
    planet::Planet planet;
    planet.ledger.waterInventory = 1000.0;
    planet.ledger.dissolvedWater = 5.0;
    planet.ledger.trappedWater = 10.0;
    planet.ocean.surfaceWater = 20.0;
    planet.crust.alteredCrust = {{40.0, 80.0, 0.0}, {8.0, 12.0, 0.0}};
    planet.ledger.boundWater = 140.0;

    const tectonics::SlabWater released = tectonics::takeCrustWater(planet.crust.alteredCrust[0], 0.5);
    tectonics::releaseBoundWater(planet.crust.alteredCrust, planet::planetWaterLedger(planet), released.shallow + released.buried, tectonics::CrustWaterDestination::Surface);
    const tectonics::SlabWater sunk = tectonics::takeCrustWater(planet.crust.alteredCrust[1], 0.5);
    tectonics::releaseBoundWater(planet.crust.alteredCrust, planet::planetWaterLedger(planet), sunk.shallow + sunk.buried, tectonics::CrustWaterDestination::Mantle);
    require(planet.ocean.surfaceWater == 80.0 && planet.ledger.trappedWater == 20.0 &&
            planet.ledger.boundWater == 70.0 && waterBudgetError(planet) < 1.0e-12,
            "both destinations receive exactly the water removed from the hydrated columns");

    auto invalid = planet;
    invalid.ledger.boundWater -= 1.0;
    require(sameBudget(waterBudgetError(invalid), 1.0e-3),
            "an incorrect bound ledger is visible even with vapor inferred from the remainder");
    const auto exhaust = [](planet::Planet& source) {
        double water = 0.0;
        for (auto& column : source.crust.alteredCrust) {
            const tectonics::SlabWater removed = tectonics::takeCrustWater(column, 1.0);
            water += removed.shallow + removed.buried;
        }
        return water;
    };
    const double remaining = exhaust(invalid);
    bool rejected = false;
    try {
        tectonics::releaseBoundWater(invalid.crust.alteredCrust, planet::planetWaterLedger(invalid), remaining, tectonics::CrustWaterDestination::Surface);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    require(rejected && invalid.ocean.surfaceWater == planet.ocean.surfaceWater && invalid.ledger.boundWater == 69.0,
            "a release that exceeds the cached stock by more than rounding transfers no water");

    planet.ledger.boundWater = std::nextafter(planet.ledger.boundWater, 0.0);
    const double exhausted = exhaust(planet);
    tectonics::releaseBoundWater(planet.crust.alteredCrust, planet::planetWaterLedger(planet), exhausted, tectonics::CrustWaterDestination::Surface);
    require(planet.ocean.surfaceWater == 150.0 && planet.ledger.boundWater == 0.0 && waterBudgetError(planet) < 1.0e-12,
            "rounding at exhaustion preserves the withdrawn water and the zero stock");
    planet.ocean.surfaceWater = 1000.0;
    require(sameBudget(waterBudgetError(planet), 0.025),
            "explicit reservoirs cannot exceed the inventory when all vapor is gone");
}

double storedMagmaticHeat(const planet::Planet& planet) {
    return std::accumulate(planet.crust.magmaticCrust.begin(), planet.crust.magmaticCrust.end(), 0.0,
                           [](double sum, const tectonics::MagmaticCrust& rock) {
                               return sum + rock.intrusion.enthalpy + rock.lava.enthalpy + rock.felsic.enthalpy;
                           });
}

void checkHydratedArcMelting() {
    auto dry = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr int overriding = 0;
    constexpr double years = 1.0e6;
    dry.climate.surfaceKelvin = 600.0;
    dry.state.surfaceThermalResponse = 0.0;
    dry.state.mantlePotentialKelvin = 1550.0;
    dry.state.magmaOceanClosed = true;
    dry.state.lithosphereM = 20'000.0;
    dry.ledger.dissolvedWater = 0.0;
    dry.ledger.trappedWater = 0.0;
    dry.lid.solidLid[overriding] = 20'000.0f;
    dry.crust.magmaShare[overriding] = 0.0f;
    std::fill(dry.mantle.temp.begin(), dry.mantle.temp.end(), 0.0);
    std::fill(dry.mantle.divergence.begin(), dry.mantle.divergence.end(), 0.0);
    dry.tectonics.arcSupply.resize(size_t(dry.grid->cells));
    const double slab = 100.0 * dry.grid->area[overriding];
    const double arcWater = 0.01 * slab * petrology::BasaltDensity / physics::LiquidEquivalentDensity;
    dry.ocean.surfaceWater = 10.0 * arcWater;
    dry.ocean.marineCellM3[overriding] = dry.ocean.surfaceWater;
    dry.tectonics.arcSupply[overriding].basalt = slab;
    auto wet = dry;
    wet.tectonics.arcSupply[overriding].water = arcWater;

    const double basaltBefore = dry.ledger.interiorBasalt;
    const double felsicBefore = dry.ledger.interiorFelsic;
    planet::applyHeatPipeResult(dry, magmatism::stepHeatPipes(planet::planetHeatPipesContext(dry), years));
    planet::applyHeatPipeResult(wet, magmatism::stepHeatPipes(planet::planetHeatPipesContext(wet), years));
    require(dry.crust.magmaticCrust.empty() && dry.state.magmaExtractionFlux == 0.0 &&
            dry.ledger.interiorBasalt == basaltBefore && wet.ledger.interiorBasalt < basaltBefore &&
            wet.state.magmaExtractionFlux > 0.0 && !wet.crust.magmaticCrust.empty(),
            "with no decompression, only the hydrated contact draws rock and heat from the mantle");
    const auto& magma = wet.crust.magmaticCrust[overriding];
    const double acquired = magma.intrusion.volume + magma.lava.volume + wet.crust.basalt[overriding];
    constexpr double areaTime = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius * years * astronomy::JulianYear;
    const double wetTrackedWater = wet.ocean.surfaceWater + wet.ledger.magmaticWater + wet.ledger.boundWater + wet.ledger.dissolvedWater;
    require(acquired > 0.0 && sameBudget(wet.ledger.interiorBasalt + acquired, basaltBefore) &&
            sameBudget(storedMagmaticHeat(wet) + areaTime * wet.state.heatPipeFlux, areaTime * wet.state.magmaExtractionFlux) &&
            wet.ledger.interiorFelsic == felsicBefore && wet.crust.felsic[overriding] == 0.0 && magma.felsic.volume == 0.0 &&
            wet.ocean.surfaceWater <= dry.ocean.surfaceWater && sameBudget(wetTrackedWater, dry.ocean.surfaceWater) &&
            waterBudgetError(wet) < 1.0e-12 && tectonics::rockBudgetError(planet::planetRockBudgetInput(wet)) < 1.0e-12,
            "hydrated wedge melting transfers mafic volume and enthalpy without duplicating water or granting felsic rock");
    require(wet.tectonics.arcSupply.empty() && dry.tectonics.arcSupply.empty(),
            "the magmatic step consumes the preceding interval's arc throughput once");
}

void checkCrustFaceTransport() {
    planet::Planet planet;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(3));
    const grid::IcoGrid& grid = *planet.grid;
    const int from = 100;
    const int to = grid.neighbors[from][0];
    const int contact = grid.cellEdges[from][0];
    const grid::IcoEdge& edge = grid.edges[contact];
    const geometry::Vec3 radial = grid.centre[from];
    const double direction = edge.left == from ? 1.0 : -1.0;
    const geometry::Vec3 normal = edge.normal * direction;
    const geometry::Vec3 tangent = normalized(normal - radial * dot(normal, radial));
    const auto felsicThickness = [&](geometry::Vec3 point) { return 6000.0 + 1000.0 * dot(tangent, point - radial); };
    std::vector<double> integratedNormal(grid.cells);
    for (const auto& face : grid.edges) {
        const double integral = face.length * dot(tangent, face.normal);
        integratedNormal[face.left] += integral;
        integratedNormal[face.right] -= integral;
    }
    planet.crust.felsic.resize(grid.cells);
    planet.crust.basalt.resize(grid.cells);
    planet.crust.sediment.resize(grid.cells);
    planet.crust.basaltSediment.resize(grid.cells);
    planet.crust.crustAge.assign(grid.cells, 2.0e6f);
    planet.lid.divergence.resize(grid.cells);
    planet.tectonics.damage.resize(grid.cells);
    planet.crust.alteredCrust.resize(grid.cells);
    for (int i = 0; i < grid.cells; ++i) {
        // The cell mean of a Cartesian linear profile follows from its
        // boundary flux because each Cartesian coordinate is a degree-one harmonic.
        planet.crust.felsic[i] = felsicThickness({}) * grid.area[i] - 500.0 * geometry::PlanetRadius * integratedNormal[i];
        planet.crust.basalt[i] = 3500.0 * grid.area[i];
    }
    const double water = 40.0 * grid.area[from];
    planet.crust.alteredCrust[from] = {water, 0.5 * water, 0.0};
    planet.tectonics.damage[from] = 0.5f;
    const double initialFrom = planet.crust.felsic[from], initialTo = planet.crust.felsic[to];
    constexpr double years = 1.0e6;
    const double sweptArea = 0.15 * grid.area[from];
    const geometry::Vec3 face = normalized(grid.triangles[edge.triA].circumcentre + grid.triangles[edge.triB].circumcentre);
    const geometry::Vec3 centre = face - normal * (sweptArea / (2.0 * edge.length * geometry::PlanetRadius));
    const double movedFelsic = sweptArea * felsicThickness(centre);
    const double movedSolid = movedFelsic + 3500.0 * sweptArea;
    std::vector<double> flux(grid.edges.size());
    flux[contact] = direction * sweptArea / years;

    tectonics::moveCrust(planet::planetCrustTransportContext(planet), flux, years, nullptr);

    require(movedFelsic > initialFrom / grid.area[from] * sweptArea &&
            sameBudget(planet.crust.felsic[from], initialFrom - movedFelsic) &&
            sameBudget(planet.crust.felsic[to], initialTo + movedFelsic),
            "a linear crust profile moves its swept strip exactly once across the shared face");
    require(sameBudget(planet.crust.alteredCrust[from].shallowWater, 0.85 * water) &&
            sameBudget(planet.crust.alteredCrust[to].shallowWater, 0.15 * water) &&
            sameBudget(planet.crust.alteredCrust[to].buriedWater, 0.075 * water) &&
            planet.crust.crustAge[to] == 3.0e6f &&
            std::abs(planet.tectonics.damage[to] - 0.5 * movedSolid / (planet.crust.felsic[to] + planet.crust.basalt[to])) < 1.0e-7,
            "bound water and age follow basalt while deformation history follows the transported solid");
}

void checkLidDamageCarrier() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    const int source = 0;
    const int edgeIndex = grid.cellEdges[source][0];
    const int receiver = grid.neighbors[source][0];
    const auto& edge = grid.edges[edgeIndex];
    constexpr double depth = 2000.0;
    constexpr double years = 1.0e6;
    planet.lid.solidLid[source] = planet.lid.solidLid[receiver] = depth;
    planet.tectonics.damage[source] = 0.5f;
    planet.crust.primordialMafic[source] = 0.0;
    std::vector<double> flux(grid.edges.size());
    tectonics::moveCrust(planet::planetCrustTransportContext(planet), flux, years, nullptr);
    require(planet.tectonics.damage[source] == 0.5f && planet.crust.basalt[source] == 0.0,
            "a stationary solid mantle retains damage without any crust");
    const double swept = 0.1 * grid.area[source];
    flux[edgeIndex] = (edge.left == source ? 1.0 : -1.0) * swept / years;
    tectonics::moveCrust(planet::planetCrustTransportContext(planet), flux, years, nullptr);
    require(planet.tectonics.damage[source] == 0.5f &&
            std::abs(planet.tectonics.damage[receiver] - 0.5 * swept / (grid.area[receiver] + swept)) < 1.0e-7,
            "a swept solid lid carries its damage even when no basalt can move");
    const double before = planet.lid.solidLid[source];
    const double fusion = petrology::MantleDensity * petrology::SilicateFusionJkg;
    tectonics::stepLid(planet::planetLidStepView(planet), source, petrology::PrimordialSolidusK, -fusion * before, years * astronomy::JulianYear);
    require(planet.lid.solidLid[source] == 2.0 * before && planet.tectonics.damage[source] == 0.5f,
            "basal conductive thickening preserves shallow brittle fault damage");
    tectonics::stepLid(planet::planetLidStepView(planet), source, petrology::PrimordialSolidusK, 2.0 * fusion * before, years * astronomy::JulianYear);
    require(planet.lid.solidLid[source] == 0.0f && planet.tectonics.damage[source] == 0.0f,
            "loss of the solid material removes its mechanical memory");
}

void checkSteadyMeltDegassing() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr int vent = 0;
    constexpr double years = 1.0e6;
    constexpr double potential = 1450.0;
    planet.climate.surfaceKelvin = 600.0;
    planet.state.surfacePressurePa = 1013.25;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = potential;
    planet.state.equilibratingMeltKgM2 = mantle::mantleMeltMassKgM2(potential);
    planet.state.magmaOceanClosed = true;
    planet.state.lithosphereM = 20'000.0;
    planet.lid.solidLid[vent] = 20'000.0f;
    planet.ledger.dissolvedWater = 0.0;
    planet.ledger.trappedWater = planet.ledger.waterInventory;
    std::fill(planet.mantle.temp.begin(), planet.mantle.temp.end(), 280.0);
    std::fill(planet.mantle.divergence.begin(), planet.mantle.divergence.end(), 1.0e-8);
    planet.lid.divergence[vent] = 1.0e-8f;
    // Commit 08534c09 replaced fixed 35% ridge extrusion with dikeExtrusiveShare,
    // which freezes dikes through an undamaged 20 km lid; mark the spreading vent damaged.
    planet.tectonics.damage[vent] = 1.0f;

    planet::applyHeatPipeResult(planet, magmatism::stepHeatPipes(planet::planetHeatPipesContext(planet), years));
    const double exposed = planet.ocean.surfaceWater + vaporWaterVolume(planet);
    const double held = magmaticWaterVolume(planet);
    require(planet.state.equilibratingMeltKgM2 == 0.0 && exposed > 0.0 && held > 0.0 &&
            mantleWaterVolume(planet) < planet.ledger.waterInventory &&
            sameBudget(exposed + held + planet.ledger.boundWater + mantleWaterVolume(planet), planet.ledger.waterInventory) &&
            waterBudgetError(planet) < 1.0e-12,
            "local decompression releases real water while a globally solid mantle has no new bulk melt");

    const auto& grid = *planet.grid;
    const int contact = grid.cellEdges[vent][0];
    const int neighbor = grid.neighbors[vent][0];
    const auto& edge = grid.edges[contact];
    std::vector<double> flux(grid.edges.size());
    flux[contact] = (edge.left == vent ? 1.0 : -1.0) * 0.25 * grid.area[vent] / years;
    tectonics::moveCrust(planet::planetCrustTransportContext(planet), flux, years, nullptr);
    const auto& transported = planet.crust.magmaticCrust[neighbor];
    require(sameBudget(transported.intrusion.water + transported.lava.water + transported.felsic.water, 0.25 * held) &&
            sameBudget(magmaticWaterVolume(planet), held),
            "crustal transport moves the dissolved water with its magma");
    const double initialLidVolume = grid.area[vent] * 20'000.0;
    const double lidVolume = grid.area[vent] * planet.lid.solidLid[vent] + grid.area[neighbor] * planet.lid.solidLid[neighbor];
    require(planet.lid.solidLid[vent] == 15'000.0f && planet.lid.solidLid[neighbor] > 0.0f &&
            std::abs(lidVolume - initialLidVolume) <= 1e-7 * initialLidVolume,
            "outgoing material thins the lid and the receiving column gains the same volume");

    std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), 0.0f);
    planet.state.lithosphereM = 0.0;
    planet::applyHeatPipeResult(planet, magmatism::stepHeatPipes(planet::planetHeatPipesContext(planet), years));
    require(planet.crust.magmaticCrust.empty() && planet.ledger.magmaticWater == 0.0 &&
            sameBudget(planet.ledger.dissolvedWater, held) && waterBudgetError(planet) < 1.0e-12,
            "water in magma returned through an open column stays in the geologic inventory");
    const auto partition = mantle::mantleWaterAt(planetMantleWaterInput(planet), potential);
    constexpr double columnMass = physics::LiquidEquivalentDensity / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    require(partition.meltKgM2 == 0.0 && partition.isolatedKgM2 == 0.0 &&
            sameBudget(partition.trappedKgM2, mantleWaterVolume(planet) * columnMass),
            "a sealed mantle with zero bulk melt retains recycled water in its solid stock");
}

void checkPassiveRidgeMelting() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    constexpr int ridge = 0;
    constexpr double years = 1.0e6;
    constexpr double opening = 2.0e-8;
    planet.climate.surfaceKelvin = 600.0;
    planet.state.mantlePotentialKelvin = 1640.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.magmaOceanClosed = true;
    planet.state.lithosphereM = 9'000.0;
    planet.lid.solidLid[ridge] = 9'000.0f;
    std::fill(planet.mantle.temp.begin(), planet.mantle.temp.end(), 0.0);
    std::fill(planet.mantle.divergence.begin(), planet.mantle.divergence.end(), 0.0);
    planet.lid.divergence[ridge] = float(opening);
    const double committedOpening = planet.lid.divergence[ridge];

    auto cold = planet;
    cold.state.mantlePotentialKelvin = 1300.0;
    const auto coldStock = cold.ledger.interiorBasalt;
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(cold), years);
    planet::applyHeatPipeResult(cold, magmatism::stepHeatPipes(planet::planetHeatPipesContext(cold), years));
    require(cold.crust.basalt[ridge] == 0.0 && cold.ledger.interiorBasalt == coldStock &&
            cold.ledger.erupted == 0.0 && cold.crust.magmaticCrust.empty(),
            "opening a cold column below the peridotite solidus produces zero basalt");

    const double planetBasaltFrac = magmatism::mantleBasaltFraction(planet.ledger.initialBasalt, planet.ledger.interiorBasalt, planet.state.mantlePotentialKelvin);
    const auto column = mantle::decompressionMelting(planet.state.mantlePotentialKelvin, planet.lid.solidLid[ridge], 0.0, 0.0, planetBasaltFrac);
    const auto erodedLid = mantle::decompressionMelting(planet.state.mantlePotentialKelvin, 5'000.0, 0.0, 0.0, planetBasaltFrac);
    const auto warmer = mantle::decompressionMelting(planet.state.mantlePotentialKelvin + 80.0, planet.lid.solidLid[ridge], 0.0, 0.0, planetBasaltFrac);
    require(column.meltColumnM > 0.0 && column.waterEquivalentColumnM > column.meltColumnM &&
            column.waterEquivalentColumnM <= column.sourceDepthM &&
            column.meltPotentialK < planet.state.mantlePotentialKelvin &&
            warmer.meltColumnM > column.meltColumnM && erodedLid.meltColumnM > column.meltColumnM,
            "the dry adiabat responds to heat, available melt depth and latent cooling");
    // Intact undamaged lithosphere (damage == 0) produces zero phantom ridge melt (Hirschmann 2010),
    // while an active localized rift (damage == 1) decompresses using the actual lid/roof and carries melt, heat and water.
    if (planet.tectonics.damage.empty()) planet.tectonics.damage.assign(size_t(planet.grid->cells), 0.0f);
    const auto intactSupply = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(planet), ridge, {}, years);
    require(intactSupply.magma.volume == 0.0 && intactSupply.ridgeOpenVolume == 0.0,
            "undamaged intact plate produces zero phantom passive ridge melt");
    planet.tectonics.damage[ridge] = 1.0f;
    const auto supply = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(planet), ridge, {}, years);
    const auto riftColumn = mantle::decompressionMelting(planet.state.mantlePotentialKelvin, supply.ridgeOpenRoofM, 0.0, 0.0, planetBasaltFrac);
    const auto expected = planet.grid->area[ridge] * years * committedOpening * (petrology::MantleDensity / petrology::BasaltDensity)
                        * riftColumn.meltColumnM;
    require(supply.ridgeOpenRoofM > 0.0 && supply.ridgeOpenRoofM <= planet.lid.solidLid[ridge] &&
            sameBudget(supply.magma.volume, expected) && supply.magma.enthalpy > 0.0 && supply.waterSourceVolume > 0.0 &&
            sameBudget(supply.ridgeOpenVolume, expected),
            "localized passive rifting uses the self-consistent axial roof and carries melt, heat and water");

    // External-audit ridge probe: an intact 100 km lid with 6 km basalt and weak
    // positive divergence produces zero melt and zero lava.
    auto thickProbe = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    thickProbe.state.lithosphereM = 100'000.0;
    thickProbe.state.mantlePotentialKelvin = 1570.0;
    thickProbe.state.surfaceThermalResponse = 0.0;
    thickProbe.climate.surfaceKelvin = 288.0;
    thickProbe.lid.solidLid[0] = 100'000.0f;
    thickProbe.crust.basalt[0] = thickProbe.grid->area[0] * 6'000.0;
    thickProbe.lid.divergence[0] = 1.0e-8f;
    std::fill(thickProbe.mantle.temp.begin(), thickProbe.mantle.temp.end(), 0.0);
    std::fill(thickProbe.mantle.divergence.begin(), thickProbe.mantle.divergence.end(), 0.0);
    const auto thickSupply = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(thickProbe), 0, {}, years);
    planet::applyHeatPipeResult(thickProbe, magmatism::stepHeatPipes(planet::planetHeatPipesContext(thickProbe), years));
    require(thickSupply.magma.volume == 0.0 && thickProbe.ledger.erupted == 0.0,
            "weak divergence beneath an intact 100 km lid produces zero melt and zero lava");

    // Ultraslow localized spreading (~1.0 mm/yr on authoritative L5) is shut off by axial conductive cooling
    // (2*kappa/U0 > 100 km; Bown & White 1994; Montési & Behn 2007), whereas fast localized
    // spreading (~4 cm/yr) opens a Moho-limited axial rift that delivers finite dike lava.
    auto ridgeGrid = evolveStandardPlanet(42, 0.0);
    const double cellArea = ridgeGrid.grid->area[0];
    ridgeGrid.state.lithosphereM = 100'000.0;
    ridgeGrid.state.mantlePotentialKelvin = 1605.0;
    ridgeGrid.state.surfaceThermalResponse = 0.0;
    ridgeGrid.climate.surfaceKelvin = 288.0;
    ridgeGrid.lid.solidLid[0] = 100'000.0f;
    ridgeGrid.crust.basalt[0] = cellArea * 7'000.0;
    ridgeGrid.tectonics.damage[0] = 1.0f;
    ridgeGrid.lid.divergence[0] = float(0.001 / std::sqrt(cellArea));
    std::fill(ridgeGrid.mantle.temp.begin(), ridgeGrid.mantle.temp.end(), 0.0);
    std::fill(ridgeGrid.mantle.divergence.begin(), ridgeGrid.mantle.divergence.end(), 0.0);
    require(magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(ridgeGrid), 0, {}, years).magma.volume == 0.0,
            "ultraslow localized spreading freezes its axial upwelling zone conductively");

    ridgeGrid.lid.divergence[0] = float(0.04 / std::sqrt(cellArea));
    const auto fastSupply = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(ridgeGrid), 0, {}, years);
    const double expectedMoho = (ocean::surfaceOverburden(
        ridgeGrid.state.surfacePressurePa, ridgeGrid.ocean, ridgeGrid.grid->area, ridgeGrid.topography.elevation,
        ridgeGrid.hydrology.freshwaterCellM3, ridgeGrid.hydrology.freshwaterLevel, 0) / physics::Gravity + 7'000.0 * petrology::BasaltDensity) / petrology::MantleDensity;
    require(fastSupply.ridgeOpenVolume > 0.0 && fastSupply.ridgeDikeRoofM >= petrology::CrustHydrationDepthM &&
            std::abs(fastSupply.ridgeOpenRoofM - expectedMoho) < 1.0,
            "fast localized spreading caps axial decompression at the local Moho pressure depth");
    auto fastRun = ridgeGrid;
    planet::applyHeatPipeResult(fastRun, magmatism::stepHeatPipes(planet::planetHeatPipesContext(fastRun), years));
    auto fastHalf = ridgeGrid;
    planet::applyHeatPipeResult(fastHalf, magmatism::stepHeatPipes(planet::planetHeatPipesContext(fastHalf), 0.5 * years));
    const double fullExtFrac = fastRun.ledger.erupted / fastSupply.magma.volume;
    const double halfExtFrac = fastHalf.ledger.erupted / (0.5 * fastSupply.magma.volume);
    require(fastRun.ledger.erupted > 0.0 && fastRun.ledger.erupted < fastSupply.magma.volume &&
            std::abs(fullExtFrac - halfExtFrac) < 1.0e-9,
            "fast axial ridge melt erupts via dt-invariant buoyant dike ascent while retaining gabbroic intrusion");

    // Dike ascent freezes weak flux through a cold 100 km lid, erupts through a thin hot ridge,
    // and stalls dry basalt beneath a thick low-density sediment blanket (Taisne & Jaupart 2009).
    const std::array coldTall{petrology::DikeRoofLayer{6'000.0, petrology::BasaltDensity, 400.0},
                              petrology::DikeRoofLayer{94'000.0, petrology::MantleDensity, 900.0}};
    const std::array hotThin{petrology::DikeRoofLayer{6'000.0, petrology::BasaltDensity, 900.0}};
    const std::array thickSed{petrology::DikeRoofLayer{4'000.0, petrology::SedimentDensity, 400.0},
                              petrology::DikeRoofLayer{6'000.0, petrology::BasaltDensity, 950.0}};
    const double tallShare = petrology::dikeExtrusiveShare({1.0e10, 5.0e11, 0.0, 1550.0, years * astronomy::JulianYear, petrology::MantleDensity}, coldTall);
    const double thinShare = petrology::dikeExtrusiveShare({1.0e9, 6.0e12, 0.0, 1550.0, years * astronomy::JulianYear, petrology::MantleDensity}, hotThin);
    const double sedShare = petrology::dikeExtrusiveShare({1.0e9, 6.0e12, 0.0, 1550.0, years * astronomy::JulianYear, petrology::MantleDensity}, thickSed);
    require(tallShare == 0.0 && thinShare > 0.0 && thinShare < 1.0 && sedShare == 0.0,
            "dike ascent freezes weak flux through thick cold lids, erupts at thin ridges, and arrests under thick sediment");
    auto closed = planet;
    closed.lid.divergence[ridge] = 0.0f;
    require(magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(closed), ridge, {}, years).magma.volume == 0.0,
            "a hot column with neither mantle ascent nor accepted opening carries no melt to the lid");
    closed.state.mantlePotentialKelvin = 1800.0;
    closed.lid.solidLid[ridge] = 40'000.0f;
    std::fill(closed.mantle.divergence.begin(), closed.mantle.divergence.end(), opening);
    require(magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(closed), ridge, {}, years).magma.volume == 0.0,
            "ordinary mantle ascent under a closed lid has no separate thermal plume budget");
    constexpr double plumeAnomaly = 180.0;
    std::fill(closed.mantle.temp.begin(), closed.mantle.temp.end(), plumeAnomaly);
    const auto active = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(closed), ridge, {}, years);
    const double closedBasaltFrac = magmatism::mantleBasaltFraction(closed.ledger.initialBasalt, closed.ledger.interiorBasalt, closed.state.mantlePotentialKelvin);
    const auto activeColumn = mantle::decompressionMelting(closed.state.mantlePotentialKelvin + plumeAnomaly,
                                                   closed.lid.solidLid[ridge], 1.0, 0.0, closedBasaltFrac);
    const double sourceM = closed.grid->area[ridge] * years * opening * activeColumn.sourceFluxDepthM;
    const double heat = sourceM * petrology::MantleDensity * petrology::SilicateHeatCapacity * plumeAnomaly;
    require(active.magma.volume > 0.0 && active.magma.volume == active.buoyantVolume && active.waterSourceVolume > 0.0 &&
            sameBudget(active.magma.enthalpy, heat) &&
            sameBudget(active.waterSourceVolume / active.magma.volume, activeColumn.waterEquivalentColumnM / activeColumn.meltColumnM),
            "hot ascent below a stagnant lid carries its finite excess heat with the same share of rock and tracers");
    auto coolClosed = closed;
    coolClosed.state.mantlePotentialKelvin = 1350.0;
    coolClosed.lid.solidLid[ridge] = 100'000.0f;
    require(magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(coolClosed), ridge, {}, years).magma.volume == 0.0,
            "the same active mantle flow cannot melt beneath a cold thick lid");
    planet::applyHeatPipeResult(closed, magmatism::stepHeatPipes(planet::planetHeatPipesContext(closed), years));
    require(closed.state.heatPipeFlux > 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(closed)) < 1e-12 && waterBudgetError(closed) < 1e-12,
            "active mantle magma heats the surface and debits the same finite inventories");

    auto shared = planet;
    std::fill(shared.mantle.temp.begin(), shared.mantle.temp.end(), plumeAnomaly);
    std::fill(shared.mantle.divergence.begin(), shared.mantle.divergence.end(), 2.0 * committedOpening);
    const auto combined = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(shared), ridge, {}, years);
    std::fill(shared.mantle.divergence.begin(), shared.mantle.divergence.end(), committedOpening);
    const auto ridgeOnly = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(shared), ridge, {}, years);
    shared.lid.divergence[ridge] = 0.0f;
    const auto plumeOnly = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(shared), ridge, {}, years);
    require(ridgeOnly.magma.volume > 0.0 && plumeOnly.magma.volume > 0.0 &&
            sameBudget(combined.buoyantVolume, plumeOnly.magma.volume) &&
            sameBudget(combined.magma.volume, ridgeOnly.magma.volume + plumeOnly.magma.volume) &&
            sameBudget(combined.magma.enthalpy, ridgeOnly.magma.enthalpy + plumeOnly.magma.enthalpy) &&
            sameBudget(combined.waterSourceVolume, ridgeOnly.waterSourceVolume + plumeOnly.waterSourceVolume) &&
            sameBudget(combined.carbonSourceVolume, ridgeOnly.carbonSourceVolume + plumeOnly.carbonSourceVolume),
            "ridge and active melt share the mantle flow without paying twice for the same ascent");

    const double interior = planet.ledger.interiorBasalt;
    constexpr double areaTime = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius * years * astronomy::JulianYear;
    planet::applyHeatPipeResult(planet, magmatism::stepHeatPipes(planet::planetHeatPipesContext(planet), years));
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(planet), years);
    require(planet.ledger.interiorBasalt == interior - supply.magma.volume &&
            sameBudget(storedMagmaticHeat(planet) + areaTime * planet.state.heatPipeFlux, supply.magma.enthalpy) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
            "one magmatic emplacement debits the finite source and closes energy and water");
}

void checkUnstableLid() {
    constexpr double crust = 35'000.0;
    constexpr double thick = 800'000.0;
    constexpr double duration = 8.0e6 * astronomy::JulianYear;
    constexpr double contrast = 1200.0;
    const double basal = rheology::basalLidViscosity();
    const double first = tectonics::unstableLidAfter(thick, crust, contrast, basal, duration);
    const double later = tectonics::unstableLidAfter(thick, crust, contrast, basal, 2.0 * duration);
    require(crust < later && later < first && first < thick &&
            tectonics::unstableLidAfter(thick, crust, 0.0, basal, duration) == thick &&
            tectonics::unstableLidAfter(55'000.0, crust, contrast, basal, duration) == 55'000.0,
            "supercritical cold roots lose depth over time while warm and thin lids stay stable");
    constexpr double deepCrust = 90'000.0;
    constexpr double softRootViscosity = 1.0e20;
    const double thinned = tectonics::unstableLidAfter(400'000.0, deepCrust, contrast, softRootViscosity, duration);
    const double mantleRoot = thinned - deepCrust;
    const double densitySpan = petrology::MantleDensity * petrology::LithosphereExpansion * contrast * mantleRoot / thinned;
    const double rayleigh = densitySpan * physics::Gravity * mantleRoot * mantleRoot * mantleRoot / (softRootViscosity * 1e-6);
    require(thinned < 400'000.0 && rayleigh >= 100.0,
            "an unstable root approaches its neutral depth without crossing it under thick crust");

    constexpr double cratonThick = 200'000.0;
    const double fertileAtCraton = tectonics::unstableLidAfter(cratonThick, crust, contrast, basal, duration);
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    planet.climate.surfaceKelvin = petrology::PrimordialSolidusK - contrast;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    planet.mantleTemp[0] = 0.0f;
    planet.lid.viscosity[0] = 9.0f;
    planet.lid.solidLid[0] = float(cratonThick);
    planet.crust.felsic[0] = crust * planet.grid->area[0];
    planet.crust.cratonKeel[0] = 1.0f;
    planet.ledger.initialFelsic += planet.crust.felsic[0];
    const double crustBefore = planet.crust.felsic[0];
    const double rootMidPressurePa = physics::Gravity * (crust * petrology::FelsicDensity + 0.5 * petrology::MantleDensity * (cratonThick - crust));
    const double cratonChem = 0.5 * tectonics::mantleRootDensityAnomalyKgM3(30.0, rootMidPressurePa);
    const double cratonFirst = tectonics::unstableLidAfter(cratonThick, crust, contrast, rheology::lidRootViscosity(1.0), duration, cratonChem);
    auto hotter = planet;
    hotter.state.mantlePotentialKelvin += 100.0;
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(planet), duration / astronomy::JulianYear);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(hotter), duration / astronomy::JulianYear);
    constexpr double area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    require(planet.lid.solidLid[0] == float(cratonFirst) && planet.lid.solidLid[0] > float(fertileAtCraton) &&
            hotter.lid.solidLid[0] < planet.lid.solidLid[0] &&
            planet.crust.felsic[0] == crustBefore && hotter.crust.felsic[0] == crustBefore &&
            sameBudget(planet.state.lithosphereM, planet.grid->area[0] * planet.lid.solidLid[0] / area) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12,
            "mantle foundering changes the conductive resistance while depleted cratonic keels resist dripping");
}

void checkMaficFoundering() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    constexpr double years = 8.0e6;
    constexpr double felsic = 65'000.0, basalt = 5000.0;
    planet.climate.surfaceKelvin = 350.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    planet.mantleTemp[0] = planet.mantleTemp[1] = 0.0f;
    planet.lid.solidLid[0] = planet.lid.solidLid[1] = 150'000.0f;
    planet.crust.felsic[0] = felsic * grid.area[0];
    planet.crust.felsic[1] = felsic * grid.area[1];
    planet.crust.basalt[1] = basalt * grid.area[1];
    planet.ledger.initialFelsic += planet.crust.felsic[0] + planet.crust.felsic[1];
    planet.ledger.interiorBasalt -= planet.crust.basalt[1];
    auto wet = planet;
    const double depth = 2000.0;
    wet.ocean.surfaceWater = wet.ocean.marineCellM3[1] = depth * grid.area[1];
    require(sameBudget(ocean::surfaceOverburden(wet.state.surfacePressurePa, wet.ocean, wet.grid->area, wet.topography.elevation,
                                                wet.hydrology.freshwaterCellM3, wet.hydrology.freshwaterLevel, 1) - wet.state.surfacePressurePa,
                       physics::Gravity * physics::LiquidEquivalentDensity * depth) &&
            ocean::surfaceOverburden(wet.state.surfacePressurePa, wet.ocean, wet.grid->area, wet.topography.elevation,
                                     wet.hydrology.freshwaterCellM3, wet.hydrology.freshwaterLevel, 0) == wet.state.surfacePressurePa,
            "water pressure comes from the loaded column's stored volume");

    const auto felsicBefore = planet.crust.felsic;
    const double basaltBefore = planet.crust.basalt[1];
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(planet), years);
    require(planet.crust.felsic == felsicBefore && planet.crust.basalt[1] < basaltBefore && planet.crust.basalt[1] > 0.0 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12,
            "the dense mafic part of a thick root can sink while thick felsic columns keep all their rock");
}

void checkUniformMagmaEmplacement() {
    // Uniform positive divergence is a transfer fixture: on L5 the mantle
    // nodes cannot scatter to every whole cell, even before any cooling.
    auto planet = evolveStandardPlanet(42, 0.0);
    planet.climate.surfaceKelvin = 600.0;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = 1800.0;
    planet.state.lithosphereM = 2000.0;
    planet.state.magmaOceanClosed = true;
    std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), 2000.0f);
    std::fill(planet.crust.magmaShare.begin(), planet.crust.magmaShare.end(), 0.0f);
    std::fill(planet.mantle.temp.begin(), planet.mantle.temp.end(), 0.0);
    std::fill(planet.mantle.divergence.begin(), planet.mantle.divergence.end(), 1.0e-8);
    std::fill(planet.lid.divergence.begin(), planet.lid.divergence.end(), 1.0e-8f);
    planet.tectonics.damage.assign(size_t(planet.grid->cells), 1.0f);

    const double initialMantle = planet.ledger.interiorBasalt;
    planet::applyHeatPipeResult(planet, magmatism::stepHeatPipes(planet::planetHeatPipesContext(planet), 1.0e5));
    const auto acquired = [&](size_t i) {
        const double melt = planet.crust.magmaticCrust.empty() ? 0.0
            : planet.crust.magmaticCrust[i].intrusion.volume + planet.crust.magmaticCrust[i].lava.volume;
        return planet.crust.basalt[i] + melt;
    };
    double stock = 0.0;
    double minimum = acquired(0) / planet.grid->area[0];
    double maximum = minimum;
    for (size_t i = 0; i < planet.crust.basalt.size(); ++i) {
        const double volume = acquired(i);
        const double thickness = volume / planet.grid->area[i];
        minimum = std::min(minimum, thickness);
        maximum = std::max(maximum, thickness);
        stock += volume;
    }
    require(maximum > 0.0 && sameBudget(minimum, maximum),
            "uniform magma emplacement deposits equal thickness on differently sized cells");
    require(sameBudget(stock, initialMantle - planet.ledger.interiorBasalt) && tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12,
            "uniform emplacement debits the same finite basalt stock that crust receives");
}

void checkGravitationalSpreading() {
    auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& grid = *planet.grid;
    const geometry::Vec3 pole = normalized(geometry::Vec3{0.47, 0.12, -0.68});
    double initialMoment = 0.0, rock = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double latitude = dot(pole, grid.centre[i]);
        planet.crust.felsic[i] = (30'000.0 + 10'000.0 * latitude) * grid.area[i];
        rock += planet.crust.felsic[i];
        initialMoment += latitude * planet.crust.felsic[i];
    }
    planet.ledger.initialFelsic += rock;
    planet.climate.surfaceKelvin = petrology::PrimordialSolidusK;
    planet.state.surfaceThermalResponse = 0.0;
    planet.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), 90'000.0f);
    std::fill(planet.mantle.temp.begin(), planet.mantle.temp.end(), 0.0f);
    std::fill(planet.mantle.velEast.begin(), planet.mantle.velEast.end(), 0.0f);
    std::fill(planet.mantle.velNorth.begin(), planet.mantle.velNorth.end(), 0.0f);
    std::fill(planet.mantle.divergence.begin(), planet.mantle.divergence.end(), 0.0f);

    tectonics::stepTectonics(planet::planetTectonicsContext(planet), 8.0e6, {}, nullptr);

    double moment = 0.0, workAgainstGravity = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double latitude = dot(pole, grid.centre[i]);
        moment += latitude * planet.crust.felsic[i];
        workAgainstGravity += grid.area[i] * dot(planet.lid.velocity[i], pole - grid.centre[i] * latitude);
    }
    require(workAgainstGravity < 0.0 && moment > 0.0 && moment < initialMoment &&
            *std::max_element(planet.lid.strainRate.begin(), planet.lid.strainRate.end()) > 0.0f,
            "the same solved velocity and strain drive downslope crust motion without mantle flow");
    require(sameBudget(std::accumulate(planet.crust.felsic.begin(), planet.crust.felsic.end(), 0.0), rock) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12, "gravitational spreading carries the original felsic rock without loss");
}

void checkHydratedCrustMelt() {
    auto warm = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    warm.climate.surfaceKelvin = 450.0;
    warm.state.surfaceThermalResponse = 0.0;
    warm.state.surfacePressurePa = 101325.0;
    warm.state.mantlePotentialKelvin = 1030.0;
    std::fill(warm.mantle.temp.begin(), warm.mantle.temp.end(), 0.0);
    warm.lid.solidLid[0] = 40'000.0f;
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double area = warm.grid->area[0];
    warm.state.lithosphereM = warm.lid.solidLid[0] * area / planetArea;
    const double basalt = 38'000.0 * area;
    const double intrusion = 1000.0 * area;
    warm.crust.basalt[0] = basalt;
    warm.ledger.interiorBasalt -= basalt + intrusion;
    warm.crust.magmaticCrust.resize(size_t(warm.grid->cells));
    warm.crust.alteredCrust.resize(size_t(warm.grid->cells));
    const double intrusionHeat = intrusion * petrology::BasaltDensity * (petrology::SilicateFusionJkg
        + petrology::SilicateHeatCapacity * (1450.0 - warm.climate.surfaceKelvin));
    warm.crust.magmaticCrust[0].intrusion = {intrusion, intrusionHeat};
    warm.ledger.dissolvedWater = 0.0;
    warm.ledger.trappedWater = 0.0;

    auto dry = warm;
    // A sparse hydrated component sits in the mostly dry basalt at depth.
    constexpr double hydratedVolumeFraction = 0.001;
    const double hydratedBasalt = basalt * hydratedVolumeFraction;
    constexpr double waterPerM3 = petrology::BasaltDensity * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity;
    const double water = hydratedBasalt * waterPerM3;
    warm.crust.alteredCrust[0].buriedWater = water;
    warm.ledger.boundWater = water;
    auto cold = warm;
    cold.crust.magmaticCrust[0].intrusion = {};
    cold.ledger.interiorBasalt += intrusion;
    auto coolerIntrusion = warm;
    coolerIntrusion.state.mantlePotentialKelvin = 1160.0;
    coolerIntrusion.crust.magmaticCrust[0].intrusion.enthalpy = intrusion * petrology::BasaltDensity * (petrology::SilicateFusionJkg
        + petrology::SilicateHeatCapacity * (1000.0 - coolerIntrusion.climate.surfaceKelvin));

    constexpr double years = 1.0e6;
    planet::applyHeatPipeResult(warm, magmatism::stepHeatPipes(planet::planetHeatPipesContext(warm), years));
    planet::applyHeatPipeResult(dry, magmatism::stepHeatPipes(planet::planetHeatPipesContext(dry), years));
    planet::applyHeatPipeResult(cold, magmatism::stepHeatPipes(planet::planetHeatPipesContext(cold), years));
    planet::applyHeatPipeResult(coolerIntrusion, magmatism::stepHeatPipes(planet::planetHeatPipesContext(coolerIntrusion), years));
    const double felsic = warm.ledger.felsicFromBasalt;
    const double felsicEquivalent = felsic * petrology::FelsicDensity / petrology::BasaltDensity;
    const double residue = warm.crust.alteredCrust[0].residue;
    require(felsic > 0.0 && dry.ledger.felsicFromBasalt == 0.0 && cold.ledger.felsicFromBasalt == 0.0,
            "producing new felsic rock requires both buried hydration and an intrusion");
    require(coolerIntrusion.ledger.felsicFromBasalt == 0.0,
            "an intrusion cooler than the basalt cannot drive its melting");
    require(sameBudget(residue, felsicEquivalent * (1.0 / petrology::MaximumFelsicMelt - 1.0)) &&
            residue + felsicEquivalent < hydratedBasalt,
            "a partial extraction spends only its proportion of the fertile hydrated basalt and leaves dense residue");
    const double unbound = warm.ocean.surfaceWater + magmaticWaterVolume(warm);
    require(unbound > 0.0 && sameBudget(unbound, (residue + felsicEquivalent) * waterPerM3) &&
            sameBudget(unbound + warm.ledger.boundWater, water) && waterBudgetError(warm) < 1.0e-12 &&
            warm.ledger.boundWater == warm.crust.alteredCrust[0].buriedWater &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(warm)) < 1.0e-12 && tectonics::rockBudgetError(planet::planetRockBudgetInput(dry)) < 1.0e-12 && tectonics::rockBudgetError(planet::planetRockBudgetInput(cold)) < 1.0e-12,
            "felsic melt, basalt residue and released bound water close the rock and water balances");
    constexpr double areaTime = planetArea * years * astronomy::JulianYear;
    const double heat = storedMagmaticHeat(warm) + areaTime * (warm.state.heatPipeFlux - warm.state.magmaExtractionFlux);
    require(warm.state.heatPipeFlux < dry.state.heatPipeFlux && sameBudget(heat, intrusionHeat),
            "felsic melt uses the cooling intrusion's heat and leaves only the remainder for the surface");
}

void checkPostTheiaYearZeroAndEnergyBalance(const planet::Planet& molten) {
    const double melt = mantle::mantleMeltMassKgM2(molten.state.mantlePotentialKelvin);
    const double solid = mantle::mantleSolidMassKgM2(molten.state.mantlePotentialKelvin);
    const double meltFrac = melt / (melt + solid);
    require(molten.state.mantlePotentialKelvin >= 3900.0 && molten.state.mantlePotentialKelvin <= 4100.0 &&
            meltFrac >= 0.94 && molten.ledger.initialFelsic == 0.0 && molten.ledger.interiorFelsic == 0.0 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(molten)) < 1.0e-12 && waterBudgetError(molten) < 1.0e-12 &&
            carbon::carbonBudgetError(planet::planetCarbonView(molten)) < 1.0e-12,
            "Year Zero represents a post-Theia fully molten mantle with zero pre-existing felsic bank");

    // End-to-end coupled energy audit across open magma ocean, surface solidification,
    // and heat-pipe emplacement: mantle + surface + stored magmatic enthalpy must
    // balance absorbed shortwave + radiogenic heating - outgoing longwave radiation.
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    planet::Planet p = molten;
    auto auditWindow = [&](int steps, double dtYears, const char* label, bool requireHeatPipes = false) {
        double cumDelta = 0.0, cumExpected = 0.0, maxStepRelErr = 0.0;
        bool sawHeatPipes = false;
        const double e0 = mantle::mantleEnthalpyJm2(p.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(p)
                        + storedMagmaticHeat(p) / planetArea;
        for (int i = 0; i < steps; ++i) {
            const double dtSec = dtYears * astronomy::JulianYear;
            const double eBefore = mantle::mantleEnthalpyJm2(p.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(p)
                                 + storedMagmaticHeat(p) / planetArea;
            planet::applyHeatPipeResult(p, magmatism::stepHeatPipes(planet::planetHeatPipesContext(p), dtYears));
            const auto flux = stepPlanetHeat(p, p.time + 0.5 * dtYears, dtSec, rheology::lidConductance(p.grid.get(), p.lid.solidLid, p.state.lithosphereM));
            mantle::rescaleMantleStokesVelocity(p.mantle, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin);
            p.time += dtYears;
            tectonics::stepTectonics(planet::planetTectonicsContext(p), dtYears, {flux.conductive * dtSec, flux.mantleBoundaryM}, nullptr);
            if (p.state.heatPipeFlux > 0.0 || storedMagmaticHeat(p) > 0.0) sawHeatPipes = true;
            const double eAfter = mantle::mantleEnthalpyJm2(p.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(p)
                                + storedMagmaticHeat(p) / planetArea;
            const double dE = eAfter - eBefore;
            const double expected = (flux.absorbed + flux.radiogenic - flux.outgoing) * dtSec;
            maxStepRelErr = std::max(maxStepRelErr, std::abs(dE - expected) / std::max(1.0, std::abs(eBefore)));
            cumDelta += dE;
            cumExpected += expected;
        }
        const double cumRelErr = std::abs(cumDelta - cumExpected) / std::max(1.0, std::abs(e0));
        require(maxStepRelErr < 1.0e-6 && cumRelErr < 1.0e-6 &&
                (!requireHeatPipes || sawHeatPipes) &&
                waterBudgetError(p) < 1.0e-12 && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1.0e-12, label);
    };
    auditWindow(10, 5.0e3, "open magma ocean conserves coupled mantle+surface+magma energy");
    auditWindow(50, 20.0e3, "magma ocean closure and rainout conserve coupled energy");
    auditWindow(10, 1.0e6, "early solid heat-pipe cooling conserves coupled energy", true);

    // Full geological evolution seals the magma ocean within a few Myr (not tens of Myr)
    // while outgassing the bulk of the planetary water inventory to the Hadean ocean.
    const planet::Planet hadean = seekPlanet(molten, 5.0 * chronology::Myr);
    require(hadean.state.magmaOceanClosed &&
            hadean.ocean.surfaceWater > 0.70 * hadean.ledger.waterInventory &&
            waterBudgetError(hadean) < 1.0e-12 && carbon::carbonBudgetError(planet::planetCarbonView(hadean)) < 1.0e-12,
            "full Hadean cooling seals the magma ocean within 5 Myr with an Earth-like ocean inventory");
}

void checkAuthoritativeLidMechanics() {
    // 1. Authoritative Standard grid solves plate mechanics natively via exact O(N) GMG-PCG.
    const grid::IcoGrid grid5 = grid::makeIcoGrid(grid::PlanetaryGridSpec::standard().tectonicLevel);
    const auto geo5 = rheology::prepareLidMomentumGeometry(grid5, nullptr);
    require(geo5 != nullptr, "authoritative Standard mechanics prepares native GMG-PCG hierarchy");

    // 2. Rigid-rotation invariance on authoritative Standard GMG-PCG:
    // uniform solid lid forced by omega x x must reproduce omega x x with zero strain.
    planet::Planet rigid = evolveStandardPlanet(42, 0.0);
    rigid.climate.surfaceKelvin = 300.0;
    rigid.state.surfaceThermalResponse = 0.0;
    rigid.state.mantlePotentialKelvin = 1600.0;
    std::fill(rigid.lid.solidLid.begin(), rigid.lid.solidLid.end(), 50'000.0f);
    std::fill(rigid.crust.magmaShare.begin(), rigid.crust.magmaShare.end(), 0.0f);
    std::fill(rigid.crust.basalt.begin(), rigid.crust.basalt.end(), 0.0);
    std::fill(rigid.crust.primordialMafic.begin(), rigid.crust.primordialMafic.end(), 0.0);
    std::fill(rigid.crust.felsic.begin(), rigid.crust.felsic.end(), 0.0);
    const geometry::Vec3 omega{0.015, -0.025, 0.010};
    const spectral::SpectralBasis& rb = rigid.mantle.spectralBasis();
    const int nLat = rb.nLat, nLon = rb.nLon;
    for (int j = 0; j < nLat; ++j) {
        const double cosLat = rb.cosLat[size_t(j)];
        const double sinLat = rb.mu[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const double cosLon = rb.cosLon[size_t(i)];
            const double sinLon = rb.sinLon[size_t(i)];
            const geometry::Vec3 u{cosLat * cosLon, cosLat * sinLon, sinLat};
            const geometry::Vec3 east{-sinLon, cosLon, 0.0};
            const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            const geometry::Vec3 v = cross(omega, u);
            const size_t idx = size_t(j * nLon + i);
            rigid.mantle.velEast[idx] = dot(v, east);
            rigid.mantle.velNorth[idx] = dot(v, north);
            rigid.mantle.temp[idx] = 0.0;
        }
    }
    tectonics::solvePlateRheology(planet::planetTectonicsContext(rigid), 0.0, {}, nullptr);
    double maxVelErr = 0.0, maxStrain = 0.0;
    for (int i = 0; i < rigid.grid->cells; ++i) {
        const geometry::Vec3 expected = cross(omega, rigid.grid->centre[size_t(i)]);
        maxVelErr = std::max(maxVelErr, length(rigid.lid.velocity[size_t(i)] - expected));
        maxStrain = std::max(maxStrain, double(rigid.lid.strainRate[size_t(i)]));
    }
    require(maxVelErr < 1.0e-4 && maxStrain < 1.0e-10,
            "authoritative L5 GMG-PCG mechanics preserves rigid-body plate rotations without spurious strain");

    // 3. Spatially uniform mantle temperature produces exact zero convective flow
    //    (floating-point transform roundoff must never be normalized into 6 cm/yr motion).
    mantle::MantleState uniformMantle = mantle::makeMantle(42, 21);
    std::fill(uniformMantle.temp.begin(), uniformMantle.temp.end(), 1.0);
    mantle::setMantleConvectionSpeed(uniformMantle, 0.06);
    require(uniformMantle.rmsSpeed == 0.0 && uniformMantle.peakSpeed == 0.0 &&
            std::all_of(uniformMantle.velEast.begin(), uniformMantle.velEast.end(), [](double v) { return v == 0.0; }) &&
            std::all_of(uniformMantle.velNorth.begin(), uniformMantle.velNorth.end(), [](double v) { return v == 0.0; }),
            "uniform mantle temperature yields exact zero lateral flow");

    // 4. Isolated solid L5 cell with zero local traction stays at rest when surrounding
    //    cells are open magma (solver must neither bridge melt nor leak open-magma drag).
    planet::Planet isolated = rigid;
    std::fill(isolated.lid.solidLid.begin(), isolated.lid.solidLid.end(), 0.0f);
    isolated.lid.solidLid[0] = 30'000.0f;
    std::fill(isolated.lid.velocity.begin(), isolated.lid.velocity.end(), geometry::Vec3{});
    // Zero mantle velocity at the cell-0 sample corners, strong nonzero flow elsewhere.
    const auto& s0 = (*isolated.mantleCellSamples)[0];
    std::fill(isolated.mantle.velEast.begin(), isolated.mantle.velEast.end(), 0.10);
    std::fill(isolated.mantle.velNorth.begin(), isolated.mantle.velNorth.end(), 0.0);
    for (int idx : s0.nodes) isolated.mantle.velEast[size_t(idx)] = 0.0;
    tectonics::solvePlateRheology(planet::planetTectonicsContext(isolated), 0.0, {}, nullptr);
    require(length(isolated.lid.velocity[0]) == 0.0,
            "isolated solid L5 cell with zero local basal traction does not move from open-magma neighbors");

    // 5. Bit-exact 1 vs 4 worker determinism on authoritative L5 evolution.
    core::Workers pool(4);
    const planet::Planet serial = evolveStandardPlanet(42, 6.0e6, nullptr);
    const planet::Planet parallel = evolveStandardPlanet(42, 6.0e6, &pool);
    bool sameVel = serial.lid.velocity.size() == parallel.lid.velocity.size();
    for (size_t i = 0; sameVel && i < serial.lid.velocity.size(); ++i)
        sameVel = serial.lid.velocity[i].x == parallel.lid.velocity[i].x &&
                  serial.lid.velocity[i].y == parallel.lid.velocity[i].y &&
                  serial.lid.velocity[i].z == parallel.lid.velocity[i].z;
    require(serial.time == parallel.time && sameVel &&
            serial.crust.felsic == parallel.crust.felsic && serial.crust.basalt == parallel.crust.basalt &&
            serial.topography.elevation == parallel.topography.elevation &&
            serial.tectonics.underthrust == parallel.tectonics.underthrust,
            "authoritative L5 mechanics is bit-identical across 1 and 4 workers");
}

void checkBalik2PhysicsKernels() {
    // 2.1 Inherited fault plastic slip weakening (Li & Gurnis 2024) and localizedOpening (Buck et al. 2005).
    require(std::abs(rheology::inheritedFaultStrengthShare(0.0) - 1.0) < 1.0e-12 &&
            std::abs(rheology::inheritedFaultStrengthShare(rheology::FaultWeakeningSlipM) - 0.04) < 1.0e-12 &&
            rheology::inheritedFaultStrengthShare(0.5 * rheology::FaultWeakeningSlipM) < 0.6,
            "inheritedFaultStrengthShare weakens brittle yield smoothly across 6 km characteristic slip");
    const auto intactStrength = rheology::conductiveLidStrength(288.0, 70'000.0, 0.55, 1.0e-15, 0.0, 0.0, 1500.0, 0.0, 0.0, 0.0, 1.0);
    const auto faultedStrength = rheology::conductiveLidStrength(288.0, 70'000.0, 0.55, 1.0e-15, 0.0, 0.0, 1500.0, 0.0, 0.0, 0.0, 0.10);
    require(faultedStrength.viscosityPaS < intactStrength.viscosityPaS &&
            faultedStrength.plasticStrainPerSecond > intactStrength.plasticStrainPerSecond,
            "inherited fault slip weakens brittle yield in conductiveLidStrength without touching ductile interiors");
    {
        const grid::IcoGrid grid = grid::makeIcoGrid(2);
        const auto geo = rheology::prepareLidMomentumGeometry(grid, nullptr);
        std::vector<double> lenSq(size_t(grid.cells), 1.0e11);
        std::vector<double> plastic(size_t(grid.cells), 1.0);
        std::vector<geometry::Vec3> rotVel(size_t(grid.cells));
        const geometry::Vec3 omega{0.02, -0.01, 0.015};
        for (int i = 0; i < grid.cells; ++i) rotVel[size_t(i)] = cross(omega, grid.centre[size_t(i)]);
        std::vector<double> comp(grid.edges.size()), locClose(grid.edges.size()), locOpen(grid.edges.size());
        rheology::lidContactCompression(grid, lenSq, rotVel, comp, *geo, nullptr, plastic, locClose, nullptr, false, locOpen);
        double maxOpenRot = 0.0;
        for (double v : locOpen) maxOpenRot = std::max(maxOpenRot, v);
        require(maxOpenRot < 1.0e-12, "localizedOpening is zero under rigid-body plate rotation");
    }

    // 2.2 P-T MORB dehydration (Hacker 2008).
    const auto capLow = petrology::crustMineralWaterCapacityFraction(0.5e9, 300.0 + 273.15);
    const auto capArc = petrology::crustMineralWaterCapacityFraction(3.0e9, 700.0 + 273.15);
    const auto capAboveSol = petrology::crustMineralWaterCapacityFraction(3.0e9, 750.0 + 273.15);
    require(capLow.has_value() && std::abs(*capLow - 0.053) < 1.0e-6 &&
            capArc.has_value() && *capArc < 0.001 && !capAboveSol.has_value(),
            "Hacker (2008) MORB water capacity matches cold/sub-arc limits and masks above wet solidus");
    {
        tectonics::SlabPath path;
        tectonics::SlabPathIntake intake{};
        intake.material.basalt = 7.0e12;
        intake.material.shallowWater = 2.0e12 * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.015;
        intake.material.buriedWater = 5.0e12 * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.010;
        intake.material.carbonateMol = 1.0e14;
        intake.basaltTopPressurePa = 0.05e9;
        intake.basaltBasePressurePa = 0.05e9 + physics::Gravity * petrology::BasaltDensity * 7'000.0;
        intake.basaltKelvin = 400.0;
        intake.basaltTemperatureSpanK = 150.0;
        intake.shallowBasaltShare = 2.0 / 7.0;
        intake.thermalThicknessM = 70'000.0;
        const double totalWaterIn = intake.material.shallowWater + intake.material.buriedWater;
        const auto adv = tectonics::advanceSlabPath(path, 300'000.0, intake, 6.0e6, 1600.0);
        const auto rem = tectonics::slabPathInventory(path);
        const double totalWaterOut = adv.delivered.shallowWater + adv.delivered.buriedWater
            + adv.delivered.shallowFluidWater + adv.delivered.buriedFluidWater
            + rem.shallowWater + rem.buriedWater + rem.shallowFluidWater + rem.buriedFluidWater;
        require(std::abs(totalWaterOut - totalWaterIn) <= 1.0e-12 * totalWaterIn &&
                (adv.delivered.shallowFluidWater + adv.delivered.buriedFluidWater) > 0.80 * (adv.delivered.shallowWater + adv.delivered.buriedWater + adv.delivered.shallowFluidWater + adv.delivered.buriedFluidWater),
                "dehydrateSlabMafic conserves water to machine precision and liberates pore fluid in warm sub-arc slabs");
        // 2.3 P-T carbonate dissolution (Lan et al. 2023).
        require(adv.dissolvedCarbonateMol > 0.0 &&
                std::abs((adv.dissolvedCarbonateMol + adv.delivered.carbonateMol + rem.carbonateMol) - 1.0e14) < 1.0e2,
                "Lan et al. (2023) carbonate dissolution in tectonics::advanceSlabPath conserves carbon exactly");
    }
    require(petrology::slabCarbonateMolPerKgWater(3.0e9, 700.0 + 273.15) > petrology::slabCarbonateMolPerKgWater(1.0e9, 400.0 + 273.15) &&
            petrology::slabCarbonateMolPerKgWater(3.0e9, 700.0 + 273.15) > 0.10,
            "slabCarbonateMolPerKgWater increases with P and T across subduction conditions");

    // 2.4 Subducted pelitic sediment melting (Hermann & Spandler 2008).
    const auto coldSed = petrology::sedimentMelt(3.0e9, 650.0 + 273.15, 1.0e12, 1.0e11);
    const auto warmSed = petrology::sedimentMelt(3.5e9, 850.0 + 273.15, 1.0e12, 5.0e11);
    const auto drySed = petrology::sedimentMelt(3.5e9, 850.0 + 273.15, 1.0e12, 1.0e9);
    require(coldSed.volumeM3 == 0.0 && warmSed.volumeM3 > 0.0 && warmSed.volumeM3 < 1.0e12 &&
            warmSed.waterM3 > 0.0 && warmSed.waterM3 <= 5.0e11 && warmSed.kelvin < 850.0 + 273.15 &&
            drySed.volumeM3 > 0.0 && drySed.volumeM3 < warmSed.volumeM3,
            "sedimentMelt honors solidus, latent cooling, and fluid-supply bounds (Hermann & Spandler 2008)");

    // 2.5 Elastic slab bending rigidity & dip-consistent circular hinge radius (Lallemand et al. 2008;
    //     Buffett & Rowley 2006; Wu et al. 2008). Omitted dipRad and explicit SlabDefaultDipRad must agree identically.
    const double defaultRadius = tectonics::slabBendRadiusM();
    const double explicitDefaultRadius = tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad);
    const double bendDefault = tectonics::slabBendingForceNPerM(15'000.0, 30'000.0);
    const double bendExplicit = tectonics::slabBendingForceNPerM(15'000.0, 30'000.0, petrology::SlabDefaultDipRad);
    const double hingeDefault = tectonics::slabHingeResistanceNPerM(15'000.0, 30'000.0);
    const double hingeExplicit = tectonics::slabHingeResistanceNPerM(15'000.0, 30'000.0, petrology::SlabDefaultDipRad);
    const double pullDefault = tectonics::activeSlabPullThresholdKgPerM(15'000.0, 30'000.0);
    const double pullExplicit = tectonics::activeSlabPullThresholdKgPerM(15'000.0, 30'000.0, petrology::SlabDefaultDipRad);
    const double radius45 = tectonics::slabBendRadiusM(45.0 * (std::numbers::pi / 180.0));
    const double radius70 = tectonics::slabBendRadiusM(70.0 * (std::numbers::pi / 180.0));
    require(defaultRadius == explicitDefaultRadius &&
            bendDefault == bendExplicit && hingeDefault == hingeExplicit && pullDefault == pullExplicit &&
            radius45 > 330'000.0 && radius45 < 355'000.0 && radius70 > 145'000.0 && radius70 < 160'000.0 &&
            tectonics::lithosphericFlexuralRigidity(20'000.0) > 1.0e22 &&
            std::abs(tectonics::slabPathDistanceM(tectonics::slabPathBurialM(123'456.0)) - 123'456.0) < 1.0e-6,
            "tectonics::slabBendRadiusM, bending/hinge forces, and slabPathDistanceM are dip-consistent");

    // 2.6 Symmetric passive-ridge temperature spread without plumes (Dalton et al. 2014):
    //     +160 K warm ambient mantle melts more than 0 K, and -160 K cold ambient mantle melts less than 0 K.
    {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const int cell = 0;
        const double area = p.grid->area[size_t(cell)];
        p.state.mantlePotentialKelvin = 1620.0;
        p.climate.surfaceKelvin = 288.0;
        p.lid.solidLid.assign(size_t(p.grid->cells), 12'000.0f);
        p.lid.divergence.assign(size_t(p.grid->cells), 1.0e-7f);
        p.tectonics.damage.assign(size_t(p.grid->cells), 1.0f);
        p.crust.felsic.assign(size_t(p.grid->cells), 0.0);
        p.crust.basalt.assign(size_t(p.grid->cells), 5000.0 * area);
        p.crust.sediment.assign(size_t(p.grid->cells), 0.0);
        p.crust.basaltSediment.assign(size_t(p.grid->cells), 0.0);
        p.mantle.plumes.clear();
        const auto runWithAnomaly = [&](double bgK) {
            std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), bgK);
            std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0);
            const auto supply = magmatism::mantleMeltSupply(planetMeltSupplyContext(p), cell, {}, 1.0e6);
            return supply.ridgeOpenVolume;
        };
        const double vWarm = runWithAnomaly(+160.0);
        const double vNeutral = runWithAnomaly(0.0);
        const double vCold = runWithAnomaly(-160.0);
        require(vCold > 0.0 && vCold < vNeutral && vNeutral < vWarm,
                "passive ridge decompression preserves symmetric +-160 K bgAnomaly spread without plumes (Dalton et al. 2014)");
    }
}

void checkTrack2OrogenyFlexureAndRelamination() {
    // 1. Two-layer steady radiogenic geotherm inverse (Jaupart & Mareschal 2015) across qM > 0,
    //    qM < 0 (thick radiogenic orogen), zero radiogenics, and oceanic (felsicM == 0) columns.
    for (const double rad : {0.0, 0.42e-6, petrology::CrustalRadiogenicProductionWm3, 2.5e-6}) {
        for (const double felsicM : {0.0, 35'000.0, 65'000.0}) {
            const double lidM = 140'000.0, surfaceK = 288.0, lidBaseK = 1500.0;
            for (const double targetK : {600.0, 800.0, 1100.0}) {
                const double z = tectonics::crustalIsothermDepthM(targetK, lidM, felsicM, surfaceK, lidBaseK, rad);
                const double recoveredK = tectonics::conductiveGeothermAt(z, lidM, felsicM, surfaceK, lidBaseK, rad);
                require(z > 0.0 && z <= lidM && std::abs(recoveredK - targetK) < 1.0e-5,
                        "crustalIsothermDepthM is the exact inverse of tectonics::conductiveGeothermAt");
            }
        }
    }
    require(tectonics::crustalIsothermDepthM(std::numeric_limits<double>::quiet_NaN(), 140'000.0, 35'000.0, 288.0, 1500.0, 1.0e-6) == 0.0 &&
            tectonics::crustalIsothermDepthM(1700.0, 140'000.0, 65'000.0, 288.0, 1500.0, 2.5e-6) == 140'000.0,
            "crustalIsothermDepthM handles NaN and unreachable targetK > lidBaseK cleanly");

    // 2. Radiogenic craton-vs-orogen elastic thickness (Burov & Diament 1995; Jaupart & Mareschal
    //    2015 Table 4) and supracrustal thrust-wedge foreland flexural moats (Beaumont 1981; Jordan 1981).
    {
        auto planet = evolveStandardPlanet(42, 0.0);
        planet.time = astronomy::PresentAge;
        const auto& grid = *planet.grid;
        const size_t n = size_t(grid.cells);
        planet.state.surfaceThermalResponse = 0.0;
        planet.state.mantlePotentialKelvin = 1600.0;
        planet.climate.surfaceKelvin = 288.0;
        planet.ocean.surfaceWater = 0.0;
        planet.ocean.oceanWet.assign(n, 0);
        std::fill(planet.crust.magmaShare.begin(), planet.crust.magmaShare.end(), 0.0f);
        std::fill(planet.mantleTemp.begin(), planet.mantleTemp.end(), 0.0f);
        planet.crust.alteredCrust.assign(n, {});
        planet.crust.cratonKeel.assign(n, 1.0f);
        std::fill(planet.lid.solidLid.begin(), planet.lid.solidLid.end(), 220'000.0f);
        for (size_t i = 0; i < n; ++i) planet.crust.felsic[i] = 35'000.0 * grid.area[i];
        const double cratonTe = tectonics::effectiveElasticThicknessM(planet::planetElasticThicknessInput(planet), 0, false);

        auto warm = planet;
        warm.crust.cratonKeel.assign(n, 0.0f);
        std::fill(warm.lid.solidLid.begin(), warm.lid.solidLid.end(), 110'000.0f);
        warm.crust.felsic[0] = 65'000.0 * grid.area[0];
        const double orogenTe = tectonics::effectiveElasticThicknessM(planet::planetElasticThicknessInput(warm), 0, false);
        require(cratonTe >= 50'000.0 && cratonTe <= 100'000.0 &&
                orogenTe >= 10'000.0 && orogenTe <= 30'000.0 && cratonTe > 2.0 * orogenTe,
                "craton-depleted shields stay elastically coupled while warm thick orogens decouple");

        // Passive flat craton (>41.5 km, Basement::Craton, divergence == 0) must NOT dig a fake
        // foreland moat, while uniform active orogen preserves exact Airy equilibrium and a
        // localized active convergent orogen (Basement::Orogen) bends adjacent foreland downward.
        planet.crust.basement.assign(n, petrology::Basement::Craton);
        planet.lid.divergence.assign(n, 0.0f);
        isostasy::updateElevation(planet::planetElevationContext(planet));
        const double platformElev = double(planet.topography.elevation[0]);
        auto passiveThick = planet;
        passiveThick.crust.felsic[0] = 55'000.0 * grid.area[0];
        isostasy::updateElevation(planet::planetElevationContext(passiveThick));
        const double passiveForelandElev = double(passiveThick.topography.elevation[size_t(grid.neighbors[0][0])]);
        require(passiveForelandElev >= platformElev - 0.5,
                "passive thick craton does not induce a fake foreland flexural moat");

        auto uniform = planet;
        uniform.crust.basement.assign(n, petrology::Basement::Orogen);
        for (size_t i = 0; i < n; ++i) uniform.crust.felsic[i] = 55'000.0 * grid.area[i];
        isostasy::updateElevation(planet::planetElevationContext(uniform));
        const double expectedUniformElev = tectonics::referenceDatumM() + tectonics::columnLoadAt(planet::planetColumnLoadView(uniform), 0).airyM;
        require(std::abs(double(uniform.topography.elevation[0]) - expectedUniformElev) < 0.05,
                "uniform supracrustal thrust load preserves exact long-wavelength Airy equilibrium");

        auto activeOrogen = planet;
        activeOrogen.crust.cratonKeel[0] = 0.0f;
        activeOrogen.lid.solidLid[0] = 110'000.0f;
        activeOrogen.crust.basement[0] = petrology::Basement::Orogen;
        activeOrogen.lid.divergence[0] = -2.0e-8f;
        activeOrogen.crust.felsic[0] = 60'000.0 * grid.area[0];
        isostasy::updateElevation(planet::planetElevationContext(activeOrogen));
        const double ridgeElev = double(activeOrogen.topography.elevation[0]);
        const double forelandElev = double(activeOrogen.topography.elevation[size_t(grid.neighbors[0][0])]);
        require(ridgeElev > platformElev + 500.0 && forelandElev < platformElev - 5.0,
                "localized active orogenic thrust wedge forms a crisp range and downward foreland flexural moat");
    }

    // 3. Effective MORB density (buoyant gabbro & wet amphibolite never founder), Moho-temperature
    //    foundering viscosity (Jull & Kelemen 2001 §3.3), and C0-continuous restoringPotential.
    {
        const double deepRho = petrology::maficEquilibriumDensityKgM3(2.5e9, 1100.0);
        require(deepRho > petrology::MantleDensity && deepRho <= petrology::ResidualDensity + 100.0,
                "maficEquilibriumDensityKgM3 returns negatively buoyant Perple_X eclogite at 2.5 GPa");
        // Buoyant low-kinetics dry gabbro (2.0 GPa, 800 K) and wet amphibolite (1.6 GPa, 823 K,
        // shifted by Petersen et al. 2021) stay <= MantleDensity.
        require(petrology::maficEffectiveDensityKgM3(2.0e9, 800.0, 0.0, false) <= petrology::MantleDensity &&
                petrology::maficEffectiveDensityKgM3(1.6e9, 823.15, 1.0, false) <= petrology::MantleDensity &&
                petrology::maficEffectiveDensityKgM3(2.5e9, 1150.0, 1.0, false) > petrology::MantleDensity,
                "maficEffectiveDensityKgM3 keeps buoyant gabbro and wet amphibolite <= MantleDensity");

        auto makeRootPlanet = [&](double lidM, double cratonKeelVal, double felsicM, double basaltM, double waterFrac) {
            auto p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
            p.time = astronomy::PresentAge;
            const auto& g = *p.grid;
            const double area0 = g.area[0];
            p.climate.surfaceKelvin = 300.0;
            p.state.surfaceThermalResponse = 0.0;
            p.state.mantlePotentialKelvin = 1600.0;
            p.mantleTemp[0] = 0.0f;
            p.lid.solidLid[0] = float(lidM);
            p.crust.cratonKeel.assign(size_t(g.cells), float(cratonKeelVal));
            p.crust.felsic[0] = felsicM * area0;
            p.crust.basalt[0] = basaltM * area0;
            p.ledger.initialFelsic += p.crust.felsic[0];
            p.ledger.interiorBasalt -= p.crust.basalt[0];
            p.crust.alteredCrust.assign(size_t(g.cells), {});
            if (waterFrac > 0.0) {
                const double w = p.crust.basalt[0] * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * waterFrac;
                p.crust.alteredCrust[0].buriedWater = w;
                p.ledger.boundWater += w;
                p.ledger.waterInventory += w;
            }
            return p;
        };
        // Buoyant dry cold gabbro (kinetic r == 0) must NOT founder at all.
        auto dryCold = makeRootPlanet(220'000.0, 1.0, 45'000.0, 15'000.0, 0.0);
        const double dryColdBefore = dryCold.crust.basalt[0];
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(dryCold), 5.0e6);
        require(dryCold.crust.basalt[0] == dryColdBefore,
                "buoyant low-kinetics dry gabbro does not founder");

        // Hot modern arc/orogen root (T_Moho >= 850 C, cratonKeel = 0, lid = 90 km) founders
        // much faster than a cold craton (T_Moho < 600 C, cratonKeel = 1, lid = 220 km) holding
        // the same dense eclogite residue.
        auto hotArc = makeRootPlanet(90'000.0, 0.0, 48'000.0, 20'000.0, 0.002);
        const double hotColRho = tectonics::columnLoadAt(planet::planetColumnLoadView(hotArc), 0).basaltDensityKgM3;
        const double hotRestoring = tectonics::columnLoadAt(planet::planetColumnLoadView(hotArc), 0).restoringPotential;
        require(hotColRho > petrology::MantleDensity && hotRestoring > 0.0,
                "buoyant-only restoringPotential stays positive even over dense basal eclogite");
        const double hotBefore = hotArc.crust.basalt[0];
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(hotArc), 5.0e6);
        require(hotArc.crust.basalt[0] < hotBefore && tectonics::rockBudgetError(planet::planetRockBudgetInput(hotArc)) < 1.0e-12 &&
                waterBudgetError(hotArc) < 1.0e-12,
                "hot-Moho eclogite roots founder conservatively over local sub-Moho viscosity");

        auto coldCraton = makeRootPlanet(220'000.0, 1.0, 40'000.0, 5'000.0, 0.0);
        auto hotOrogenRes = makeRootPlanet(85'000.0, 0.0, 40'000.0, 5'000.0, 0.0);
        const double resVol = 10'000.0 * coldCraton.grid->area[0];
        coldCraton.crust.alteredCrust[0].residue = resVol;
        hotOrogenRes.crust.alteredCrust[0].residue = resVol;
        coldCraton.ledger.interiorBasalt -= resVol;
        hotOrogenRes.ledger.interiorBasalt -= resVol;
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(coldCraton), 5.0e6);
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(hotOrogenRes), 5.0e6);
        const double coldLostFrac = (resVol - coldCraton.crust.alteredCrust[0].residue) / resVol;
        const double hotLostFrac = (resVol - hotOrogenRes.crust.alteredCrust[0].residue) / resVol;
        require(coldLostFrac < 0.02 && hotLostFrac > 0.10 && hotLostFrac > 10.0 * coldLostFrac,
                "cold craton Moho stays stable while hot orogen root founders rapidly (Jull & Kelemen 2001)");

        // C0 continuity of restoringPotential across effBasaltDensity == AsthenosphereDensity (3200 kg/m³).
        double prevRestoring = -1.0;
        double maxRelJump = 0.0;
        for (int step = 0; step <= 20; ++step) {
            const double basaltThick = 5'000.0 + double(step) * 1'000.0;
            auto p = makeRootPlanet(100'000.0, 0.0, 38'000.0, basaltThick, 0.002);
            const double curR = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0).restoringPotential;
            if (prevRestoring > 0.0)
                maxRelJump = std::max(maxRelJump, std::abs(curR - prevRestoring) / prevRestoring);
            prevRestoring = curR;
        }
        require(maxRelJump < 0.08,
                "restoringPotential varies continuously across effBasaltDensity == 3200 kg/m³ without a 56% jump");
    }

    // 4. Sub-arc pelitic sediment melting + buoyant metasediment relamination (Hacker, Kelemen &
    //    Behn 2011; Behn et al. 2011; Hermann & Spandler 2008) conserves rock and water exactly.
    {
        auto planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const auto& grid = *planet.grid;
        const int edgeIndex = grid.cellEdges[0][0];
        const int peer = grid.neighbors[0][0];
        const auto& edge = grid.edges[size_t(edgeIndex)];
        planet.climate.surfaceKelvin = 300.0;
        planet.state.surfaceThermalResponse = 0.0;
        planet.state.mantlePotentialKelvin = 1600.0;
        planet.lid.solidLid[0] = 60'000.0f;
        planet.lid.solidLid[size_t(peer)] = 60'000.0f;
        planet.crust.magmaShare[0] = planet.crust.magmaShare[size_t(peer)] = 0.0f;
        const double basalt0 = 15'000.0 * grid.area[0];
        const double sed0 = 400.0 * grid.area[0];
        planet.crust.basalt[0] = basalt0;
        planet.crust.basalt[size_t(peer)] = 20'000.0 * grid.area[size_t(peer)];
        planet.ledger.interiorBasalt -= basalt0 + planet.crust.basalt[size_t(peer)];
        planet.crust.sediment[0] = sed0;
        planet.ledger.initialFelsic += sed0;
        planet.crust.alteredCrust.assign(size_t(grid.cells), {});
        const double water0 = basalt0 * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.015;
        planet.crust.alteredCrust[0].shallowWater = water0;
        planet.ledger.boundWater += water0;
        planet.ledger.waterInventory += water0;
        planet.lid.velocity[0] = edge.normal * (edge.left == 0 ? 0.04 : -0.04);
        std::vector<double> compression(grid.edges.size(), 0.0);
        compression[size_t(edgeIndex)] = 1.0e14;
        // Advance long enough for subducted sediment + pore water to reach sub-arc depth (>= 2.5 GPa).
        for (int step = 0; step < 12; ++step)
            tectonics::subductCrust(planet::planetSubductionContext(planet), 2.0e6, nullptr, compression);
        const double relaminatedTotal = std::accumulate(planet.crust.felsic.begin(), planet.crust.felsic.end(), 0.0);
        double magFelsicTotal = 0.0;
        for (const auto& m : planet.crust.magmaticCrust) magFelsicTotal += m.felsic.volume;
        require(relaminatedTotal > 0.0 && magFelsicTotal > 0.0 &&
                tectonics::rockBudgetError(planet::planetRockBudgetInput(planet)) < 1.0e-12 && waterBudgetError(planet) < 1.0e-12,
                "warm sub-arc metasediment both melts into arc magma and relaminates into overriding felsic crust conservatively");
    }
}

} // namespace

void testGeologicalAgeSeek() {
    const auto molten = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    require(molten.ocean.surfaceWater == 0.0 && molten.state.lithosphereM == 0.0 &&
            std::accumulate(molten.crust.basalt.begin(), molten.crust.basalt.end(), 0.0) == 0.0 &&
            std::accumulate(molten.crust.primordialMafic.begin(), molten.crust.primordialMafic.end(), 0.0) > 0.0,
            "the primordial mafic stock begins as molten terrain");
    checkPostTheiaYearZeroAndEnergyBalance(molten);
    checkMantleConvectionSpeed();
    checkParallelLidConductance();
    checkLidForceBalance();
    checkConductiveColumnLoad();
    checkTrack1ContinentalStructure();
    checkBalik1PhysicsKernels();
    checkBalik2PhysicsKernels();
    checkTrack2OrogenyFlexureAndRelamination();
    checkFlexuralLoad();
    checkMagmaGasEquilibrium(molten);
    checkEarlyThermalReplay(molten);
    const auto [beforeRain, firstBasins] = condensationCheckpoints(molten);
    checkCarbonRecycling(firstBasins);
    const int firstWetCells = wetCells(firstBasins);
    require(beforeRain.ocean.surfaceWater == 0.0 && beforeRain.ocean.marineSourceCell < 0 &&
            firstBasins.ocean.surfaceWater > 0.0 && firstBasins.ocean.marineSourceCell >= 0 &&
            firstWetCells > 0 && 2 * firstWetCells < firstBasins.grid->cells,
            "initial condensation wets a limited set of basins");
    auto fullerBasins = firstBasins;
    for (double resolution = 1.0; resolution <= 1.0e4; resolution *= 10.0) {
        for (int step = 0; step < 32; ++step) {
            stepPlanet(fullerBasins, resolution);
            if (fullerBasins.ocean.surfaceWater > firstBasins.ocean.surfaceWater && wetCells(fullerBasins) > firstWetCells) break;
        }
        if (fullerBasins.ocean.surfaceWater > firstBasins.ocean.surfaceWater && wetCells(fullerBasins) > firstWetCells) break;
    }
    require(fullerBasins.ocean.surfaceWater > firstBasins.ocean.surfaceWater && wetCells(fullerBasins) > firstWetCells &&
            wetCells(fullerBasins) < fullerBasins.grid->cells,
            "fine steps resolve progressive basin flooding before the global ocean");
    equalGeology(fullerBasins, evolvePlanet(42, fullerBasins.time + fullerBasins.pendingYears, grid::PlanetaryGridSpec::fromLevels(3, 3, 5)));
    const double laterAge = 2.0 * firstBasins.time;
    const auto wet = seekPlanet(fullerBasins, laterAge);
    require(firstBasins.ocean.surfaceWater < wet.ocean.surfaceWater,
            "the first hot ocean fills on the cooling history");
    const auto [minLid, maxLid] = std::minmax_element(wet.lid.solidLid.begin(), wet.lid.solidLid.end());
    require(*maxLid > *minLid && *minLid > 0.0f &&
            std::accumulate(wet.crust.primordialMafic.begin(), wet.crust.primordialMafic.end(), 0.0) <
            std::accumulate(molten.crust.primordialMafic.begin(), molten.crust.primordialMafic.end(), 0.0) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(wet)) < 1e-12,
            "the conductive lid grows locally and quenching transfers the finite mafic stock");
    auto remelted = wet;
    remelted.climate.surfaceKelvin = 2300.0;
    remelted.state.surfaceThermalResponse = 0.0;
    tectonics::stepTectonics(planet::planetTectonicsContext(remelted), 1.0e6, {}, nullptr);
    require(!remelted.tectonics.nucleated &&
            std::accumulate(remelted.crust.basalt.begin(), remelted.crust.basalt.end(), 0.0) == 0.0 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(remelted)) < 1.0e-12 && waterBudgetError(remelted) < 1.0e-12,
            "loss of the lid returns crust to the melt without losing rock");
    equalGeology(wet, evolvePlanet(42, laterAge, grid::PlanetaryGridSpec::fromLevels(3, 3, 5)));
    equalGeology(seekPlanet(wet, beforeRain.time), beforeRain);

    constexpr double target = 4.0e9;
    const planet::Planet direct = evolvePlanet(42, target, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const planet::Planet before = evolvePlanet(42, target - 85.0e6, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    checkLidDisplacementClock(before);
    const planet::Planet ten = seekPlanet(before, target - 75.0e6);
    const planet::Planet twentyFive = seekPlanet(ten, target - 50.0e6);
    const planet::Planet fifty = seekPlanet(twentyFive, target);
    equalGeology(fifty, direct);
    equalGeology(seekPlanet(fifty, target - 50.0e6), twentyFive);

    planet::Planet live = before;
    require(stepPlanet(live, 10.0e6) && stepPlanet(live, 25.0e6) && stepPlanet(live, 50.0e6),
            "the live clock advances committed geology in all three steps");
    equalGeology(live, direct);
    for (int i = 0; i < direct.grid->cells; ++i) {
        if (!ocean::marineWetAt(direct.ocean, direct.topography.elevation, size_t(i)))
            require(length(direct.ocean.oceanCurrent[i]) == 0.0 && direct.ocean.seaIce[i] == 0.0f &&
                    direct.ocean.oceanUpwelling[i] == 0.0f,
                    "published circulation uses the final marine mask after lake routing");
    }
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(direct)) < 1.0e-12, "rock inventories close");
    require(tectonics::boundCrustWaterVolume(direct.crust) > 0.0, "long replay exercises the bound water inventory");
    require(direct.ledger.eroded > wet.ledger.eroded && direct.ledger.deposited > 0.0,
            "elapsed time carries eroded source rock into sediment");
    checkCrustHydration();
    checkCrustWaterRelease();
    checkHydratedArcMelting();
    checkCrustFaceTransport();
    checkLidDamageCarrier();
    checkSteadyMeltDegassing();
    checkPassiveRidgeMelting();
    checkUnstableLid();
    checkMaficFoundering();
    checkUniformMagmaEmplacement();
    checkGravitationalSpreading();
    checkHydratedCrustMelt();
    checkSlabContact();
    checkPartialSlabLayers();
    checkForcedUnderthrust();
    checkArcProjection();
    checkSlabWaterExhaustion();
    checkMantleFeedback();
    checkAuthoritativeLidMechanics();

    // Post-main-sequence moist/runaway greenhouse: stratospheric H escape (Hunten 1973; Kasting 1988)
    // permanently removes atmospheric water while closing both water and surface+mantle energy budgets.
    {
        planet::Planet hot = direct;
        hot.time = 5.6e9;
        hot.climate.surfaceKelvin = 340.0;
        hot.state.heatPipeFlux = 0.0;
        hot.state.magmaExtractionFlux = 0.0;
        hot.state.volcanicExtrusionKgM2s = 0.0;
        const double beforeWater = hot.ledger.waterInventory;
        const double beforeEscaped = hot.ledger.escapedWater;
        const double beforeEnergy = mantle::mantleEnthalpyJm2(hot.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(hot);
        const double dtYears = 10.0e6;
        const auto balance = stepPlanetHeat(hot, hot.time + 0.5 * dtYears, dtYears * astronomy::JulianYear, rheology::lidConductance(hot.grid.get(), hot.lid.solidLid, hot.state.lithosphereM));
        const double afterEnergy = mantle::mantleEnthalpyJm2(hot.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(hot);
        const double expectedDelta = (balance.absorbed + balance.radiogenic - balance.outgoing)
            * dtYears * astronomy::JulianYear;
        const double relEnergyErr = std::abs((afterEnergy - beforeEnergy) - expectedDelta)
            / std::max(1.0, std::abs(beforeEnergy));
        require(hot.ledger.escapedWater > beforeEscaped && hot.ledger.waterInventory == beforeWater &&
                hot.state.oxygenBar > 0.0 && waterBudgetError(hot) < 1.0e-12 && relEnergyErr < 1.0e-9,
                "post-main-sequence moist greenhouse drives conservative hydrogen escape and stoichiometric O2");

        // W5-C1/C2/H1: Explicit core cooling & inner-core growth, Solomatov stagnant-lid heat-flow
        // transition, atmospheric horizontal conductance bounding steam-plateau thermal response,
        // and reversible magmaOceanClosed reopening under Red Giant surface remelting.
        require(mantle::mantleBoundaryDepth(1500.0, 290.0, 0.0) > mantle::mantleBoundaryDepth(1500.0, 290.0, 1.0) * 1.5,
                "stagnant-lid convection thickens the thermal boundary layer relative to mobile-lid scaling");
        planet::Planet coreTest = hot;
        coreTest.state.coreKelvin = 4155.0;
        coreTest.state.innerCoreRadiusM = mantle::innerCoreRadiusM(4155.0);
        const double coreE0 = mantle::coreEnthalpyJm2(coreTest.state.coreKelvin);
        const double ic0 = coreTest.state.innerCoreRadiusM;
        const auto coreFlux = stepPlanetHeat(coreTest, 4.5e9, 100.0e6 * astronomy::JulianYear, rheology::lidConductance(coreTest.grid.get(), coreTest.lid.solidLid, coreTest.state.lithosphereM));
        const double coreE1 = mantle::coreEnthalpyJm2(coreTest.state.coreKelvin);
        require(coreTest.state.coreKelvin < 4155.0 && coreTest.state.innerCoreRadiusM > ic0 &&
                coreTest.state.cmbHeatFlux > 0.0 &&
                std::abs((coreE0 - coreE1) - coreTest.state.cmbHeatFlux * 100.0e6 * astronomy::JulianYear) < 1.0e-6 * coreE0 &&
                coreFlux.radiogenic > coreTest.state.cmbHeatFlux,
                "explicit finite core reservoir cools, grows inner core, and conserves CMB enthalpy");
        // Thick 270-bar solid-lid steam plateau (dOLR/dT ~ 0) must NOT spike surfaceThermalResponse to 1.0.
        planet::Planet steamPlateau = hot;
        steamPlateau.state.magmaOceanClosed = true;
        steamPlateau.climate.surfaceKelvin = 520.0;
        stepPlanetHeat(steamPlateau, 7.5e9, 1.0e5 * astronomy::JulianYear, rheology::lidConductance(steamPlateau.grid.get(), steamPlateau.lid.solidLid, steamPlateau.state.lithosphereM));
        require(steamPlateau.state.surfaceThermalResponse < 0.25,
                "atmospheric horizontal heat-transport conductance bounds steam-plateau thermal response");
        // Reversible magmaOceanClosed: Red Giant insolation (12.17 Gyr) remelts surface,
        // conducts heat downward into the cooler mantle (conductive < 0), reopens magmaOceanClosed,
        // melts any stranded iceSheetWater, and scrubs residual abiotic O₂ via exposed molten FeO.
        planet::Planet rgb = direct;
        rgb.state.magmaOceanClosed = true;
        rgb.state.mantlePotentialKelvin = 1450.0;
        rgb.state.heatPipeFlux = 0.0;
        rgb.state.magmaExtractionFlux = 0.0;
        rgb.state.volcanicExtrusionKgM2s = 0.0;
        rgb.state.oxygenBar = 0.5;
        rgb.ledger.iceSheetWater = 1.0e16;
        rgb.ledger.waterInventory += 1.0e16;
        const double tpBeforeRgb = rgb.state.mantlePotentialKelvin;
        const auto rgbFlux = stepPlanetHeat(rgb, astronomy::PresentAge + 12.17e9 - 4.57e9, 1.0e6 * astronomy::JulianYear, rheology::lidConductance(rgb.grid.get(), rgb.lid.solidLid, rgb.state.lithosphereM));
        require(!rgb.state.magmaOceanClosed && rgb.climate.surfaceKelvin >= petrology::PrimordialLiquidusK &&
                rgbFlux.conductive < 0.0 && rgb.state.mantlePotentialKelvin > tpBeforeRgb &&
                rgb.state.oxygenBar < 0.05,
                "Red Giant insolation remelts surface, conducts heat downward into mantle, reopens magma ocean, and scrubs O2");
        rgb.time = astronomy::PresentAge + 12.17e9 - 4.57e9;
        stepPlanetaryState(rgb, 0.1e6);
        require(rgb.ledger.iceSheetWater == 0.0 && waterBudgetError(rgb) < 1.0e-12,
                "reopening the magma ocean during Red Giant remelting conservatively melts any stranded continental ice");

        // W5 review regression checks: PresentAge alignment for radiogenics & impact flux,
        // and KT21 PAV isotonic regression + RGB optically thick stratospheric emission.
        require(std::abs(mantle::radiogenicHeatAt(astronomy::PresentAge) - 1.0) < 1.0e-3 &&
                std::abs(impacts::planetaryImpactFlux(astronomy::PresentAge) - 1.0) < 1.0e-6,
                "radiogenicHeatAt and planetaryImpactFlux both normalize to 1.0 at PresentAge");
        require(radiation::temperateLongwave(450.0, 180.0, 201.0e5, 81.9) < 300.0 &&
                radiation::temperateLongwave(500.0, 1200.0, 270.0e5, 100.0e5) > 10'000.0,
                "KT21 PAV regression removes the 433 W/m2 steam outlier and RGB optically thick stratosphere radiates physically");
    }

    // Versioned, compressed disk-checkpoint round-trip must preserve bit-identical deep-time history
    // and EventLedger records across 0 -> wet -> serialize -> deserialize -> direct == 0 -> direct.
    {
        auto bytes = serializePlanet(wet);
        const auto hdr = peekCheckpoint(bytes);
        require(hdr.has_value() && hdr->schemaVersion == CheckpointSchemaVersion &&
                hdr->physicsModelVersion == PhysicsModelVersion &&
                hdr->seed == wet.seed && hdr->gridSpec == wet.grids.spec && hdr->ageYears == wet.time,
                "checkpoint header exposes exact schema/physics version, seed, level, and committed age");
        require(hdr->compressedBytes < hdr->rawPayloadBytes,
                "checkpoint compression shrinks serialized planetary fields");

        // Corruption & version rejection checks.
        {
            auto badMagic = bytes;
            badMagic[0] ^= 0xFFu;
            require(!peekCheckpoint(badMagic).has_value() && !deserializePlanet(badMagic).has_value(),
                    "corrupted checkpoint magic is rejected");
            auto badVersion = bytes;
            badVersion[4] ^= 0x01u;
            require(!peekCheckpoint(badVersion).has_value(),
                    "unsupported checkpoint schema version is rejected");
            const auto mismatchLoad = loadCheckpoint(bytes, nullptr, PhysicsModelVersion + 1);
            require(mismatchLoad.status == CheckpointStatus::PhysicsModelMismatch &&
                    mismatchLoad.header.has_value() &&
                    mismatchLoad.header->schemaVersion == CheckpointSchemaVersion &&
                    mismatchLoad.header->physicsModelVersion == PhysicsModelVersion &&
                    !mismatchLoad.planet.has_value() &&
                    !deserializePlanet(bytes, nullptr, PhysicsModelVersion + 1).has_value(),
                    "checkpoint saved under physicsModelVersion N is rejected under N+1 even when schema matches");
            // Explicit prior-physics v4 & v5 checkpoints must be rejected under current PhysicsModelVersion (>= 6).
            require(PhysicsModelVersion >= 6, "PhysicsModelVersion bumped after physics changes");
            for (uint32_t oldVer : {4u, PhysicsModelVersion - 1u}) {
                const auto oldPhysicsBytes = serializePlanet(wet, oldVer);
                const auto oldPhysicsLoad = loadCheckpoint(oldPhysicsBytes);
                require(oldPhysicsLoad.status == CheckpointStatus::PhysicsModelMismatch &&
                        oldPhysicsLoad.header.has_value() &&
                        oldPhysicsLoad.header->physicsModelVersion == oldVer &&
                        !oldPhysicsLoad.planet.has_value(),
                        "prior-physics checkpoint is explicitly rejected with PhysicsModelMismatch");
            }
            auto badCrc = bytes;
            badCrc.back() ^= 0x55u;
            require(!deserializePlanet(badCrc).has_value(),
                    "corrupted checkpoint payload fails CRC32 integrity check");
        }

        // EventLedger deterministic (ageYears, id) ordering, megathrust cooldown under history eviction,
        // and explicit wire tag bytes (0..3) independent of std::variant ordering.
        {
            EventLedger ledger;
            const geometry::Vec3 dir{1.0, 0.0, 0.0};
            magmatism::ProvinceEruptionPulse p10{};
            p10.eruption = {.kind = magmatism::ProvinceEruptionKind::LargeIgneousProvince, .ageYears = 10.0e6, .unitDir = dir,
                            .thermalEnergyJ = 1.0e24, .eruptedMassKg = 1.0e15, .eruptedKm3 = 5.0e5};
            p10.minCosSeparation = 0.9;
            p10.maxTimeGapYears = 5.0e6;
            p10.minNewVolumeKm3 = 1.0e4;
            require(ledger.recordOrMerge(p10), "eruption at age 10 Myr records");
            ledger.record(impacts::ImpactShock{.ageYears = 11.0e6, .unitDir = dir, .kineticEnergyJ = 1.0e23,
                                               .ejectaMassKg = 1.0e14, .craterDiameterKm = 180.0});
            magmatism::ProvinceEruptionPulse p12 = p10;
            p12.eruption.ageYears = 12.0e6;
            require(ledger.recordOrMerge(p12), "merged eruption pulse at age 12 Myr updates and reorders");
            require(ledger.events.size() == 2 &&
                    std::holds_alternative<impacts::ImpactShock>(ledger.events[0].payload) &&
                    std::holds_alternative<magmatism::ProvinceEruption>(ledger.events[1].payload) &&
                    eventAgeYears(ledger.events[0].payload) == 11.0e6 &&
                    eventAgeYears(ledger.events[1].payload) == 12.0e6,
                    "EventLedger stays deterministically ordered by (ageYears, id) so newest-first UI shows 12 before 11");

            // Evict a megathrust with 512 impacts and verify cooldown survives both eviction and checkpoint round-trip.
            planet::Planet evPlanet = wet;
            evPlanet.events = EventLedger{};
            const tectonics::MegathrustRupture q0{.ageYears = 100.0e6, .unitDir = dir, .seismicEnergyJ = 1.0e19,
                                                  .rupturedMassKg = 1.0e14, .momentMagnitudeMw = 9.2};
            require(evPlanet.events.recordMegathrust(q0), "first megathrust at 100 Myr accepted");
            for (int k = 0; k < int(EventLedger::MaxStoredEvents); ++k) {
                evPlanet.events.record(impacts::ImpactShock{
                    .ageYears = 100.1e6 + double(k) * 1.0e3, .unitDir = dir,
                    .kineticEnergyJ = 1.0e22, .ejectaMassKg = 1.0e13, .craterDiameterKm = 50.0});
            }
            auto qSoon = q0;
            qSoon.ageYears = 101.0e6;
            require(evPlanet.events.events.size() == EventLedger::MaxStoredEvents &&
                    !evPlanet.events.recordMegathrust(qSoon),
                    "megathrust cooldown holds even after 512 impacts evict the previous rupture from events");
            const auto evBytes = serializePlanet(evPlanet);
            const auto evRestored = deserializePlanet(evBytes);
            require(evRestored.has_value() && evRestored->events == evPlanet.events,
                    "EventLedger cooldown state survives checkpoint round-trip");
            planet::Planet evAfter = *evRestored;
            require(!evAfter.events.recordMegathrust(qSoon),
                    "megathrust cooldown remains enforced after checkpoint reload");
            auto qLater = q0;
            qLater.ageYears = 100.0e6 + tectonics::DeepSlabResidenceYears + 1.0e6;
            require(evAfter.events.recordMegathrust(qLater),
                    "megathrust accepted once full DeepSlabResidenceYears (24 Myr) cooldown elapses");

            // Explicit EventWireTag byte check (0=ImpactShock, 1=ProvinceEruption, 2=MegathrustRupture, 3=ExtremeStorm, 4=MegafloodOutburst).
            const std::array<std::pair<EventPayload, uint8_t>, 5> taggedCases{{
                {impacts::ImpactShock{.ageYears = 1.0, .unitDir = dir, .kineticEnergyJ = 2.0, .ejectaMassKg = 3.0, .craterDiameterKm = 4.0}, 0u},
                {magmatism::ProvinceEruption{.kind = magmatism::ProvinceEruptionKind::SuperEruption, .ageYears = 5.0, .unitDir = dir, .thermalEnergyJ = 6.0, .eruptedMassKg = 7.0, .eruptedKm3 = 8.0}, 1u},
                {tectonics::MegathrustRupture{.ageYears = 9.0, .unitDir = dir, .seismicEnergyJ = 10.0, .rupturedMassKg = 11.0, .momentMagnitudeMw = 9.1}, 2u},
                {weather::ExtremeStormEvent{.ageYears = 12.0, .unitDir = dir, .energyJoules = 13.0, .massKg = 14.0, .peakWindMs = 85.0}, 3u},
                {MegafloodOutburst{.ageYears = 15.0, .unitDir = dir, .energyJoules = 3.6e22, .volumeM3 = 3.7e15, .peakDischargeM3S = 1.0e8, .radiusM = 340'000.0}, 4u},
            }};
            for (const auto& [payload, expectedTag] : taggedCases) {
                const PlanetaryEvent src{
                    .id = 0x100u + expectedTag,
                    .payload = payload,
                    .emittedAshKg = 1.25e12 * double(expectedTag + 1),
                    .emittedCo2Mol = 2.5e14 * double(expectedTag + 1),
                    .radiusM = 50'000.0 * double(expectedTag + 1),
                };
                BinWriter bw;
                writeEvent(bw, src);
                require(bw.buf.size() > sizeof(uint64_t) && bw.buf[sizeof(uint64_t)] == expectedTag,
                        "EventCodec writes explicit stable wire tag byte 0..4");
                BinReader br{bw.buf};
                PlanetaryEvent dst{};
                readEvent(br, dst);
                require(br.ok && br.pos == bw.buf.size() && dst == src,
                        "EventCodec round-trips explicit wire-tagged event with ash/CO2/radius");
            }
        }

        const auto restored = deserializePlanet(bytes);
        require(restored.has_value(), "valid compressed checkpoint deserializes cleanly");
        require(restored->events == wet.events, "EventLedger survives checkpoint round-trip bit-identically");
        const planet::Planet resumedFromDisk = seekPlanet(*restored, direct.time + direct.pendingYears);
        require(resumedFromDisk.time == direct.time && resumedFromDisk.ocean.seaLevel == direct.ocean.seaLevel &&
                resumedFromDisk.climate.surfaceKelvin == direct.climate.surfaceKelvin &&
                resumedFromDisk.crust.felsic == direct.crust.felsic && resumedFromDisk.crust.basalt == direct.crust.basalt &&
                resumedFromDisk.topography.elevation == direct.topography.elevation &&
                resumedFromDisk.tectonics.underthrust == direct.tectonics.underthrust &&
                resumedFromDisk.events == direct.events,
                "seeking from a deserialized checkpoint matches direct evolution bit-for-bit");
        require(!direct.events.events.empty(), "deep-time evolution populates the global EventLedger");
    }

    // Balik 3 physics kernels: ArcWedge, ArcFractionation, FelsicCreep, FelsicChannelProfile, MaficReaction.
    {
        // 1. ArcWedge (McKenzie 1969; England & Wilkins 2004).
        const auto zeroWedge = petrology::arcCornerFlow(0.0, 1.0e10, 1.0e11);
        require(zeroWedge.solidM3 == 0.0 && zeroWedge.thermalShare == 0.0,
                "ArcWedge returns zero flow when mantle aperture is closed");
        const auto slowWedge = petrology::arcCornerFlow(50'000.0, 1.0e9, 1.0e11);   // 0.01 m/yr (subcritical)
        const auto midWedge = petrology::arcCornerFlow(50'000.0, 8.0e9, 1.0e11);    // 0.08 m/yr (v_c ≈ 0.258 m/yr at r = aperture/sin(dip))
        const auto fastWedge = petrology::arcCornerFlow(50'000.0, 3.0e10, 1.0e11);  // 0.30 m/yr (supercritical)
        require(slowWedge.solidM3 > 0.0 && midWedge.solidM3 > 7.5 * slowWedge.solidM3 &&
                fastWedge.solidM3 > 29.0 * slowWedge.solidM3 &&
                slowWedge.thermalShare > 0.30 && slowWedge.thermalShare < 0.45 &&
                midWedge.thermalShare > 0.70 && midWedge.thermalShare < 0.85 &&
                fastWedge.thermalShare == 1.0,
                "ArcWedge corner throughput scales with slab advance and thermal contrast rises to adiabat above v_c(r = aperture/sin(dip))");

        // 2. ArcFractionation (Nandedkar 2014; Nandedkar et al. 2014; Ulmer et al. 2018; Müntener & Ulmer 2006).
        require(petrology::arcFractionation(0.35e9).liquidShare == 0.0 && petrology::arcFractionation(1.05e9).liquidShare == 0.0,
                "ArcFractionation stays zero outside experimental 0.4-1.0 GPa bounds");
        const auto f04 = petrology::arcFractionation(0.4e9);
        const auto f07 = petrology::arcFractionation(0.7e9);
        const auto f10 = petrology::arcFractionation(1.0e9);
        require(f04.liquidShare > 0.19 && f04.liquidShare < 0.23 && f04.deepCumulateShare == 0.0 &&
                f07.liquidShare > 0.30 && f07.liquidShare < 0.35 && f07.deepCumulateShare == 0.0 &&
                f10.liquidShare > 0.24 && f10.liquidShare < 0.29 && f10.deepCumulateShare > 0.50,
                "ArcFractionation reproduces experimental 0.4, 0.7 and 1.0 GPa dacite yields and deep cumulates");

        // 3. FelsicChannelProfile & FelsicCreep (Jones & Maclennan 2005; Wen et al. 2021; Beaumont et al. 2004).
        const auto coolProf = petrology::felsicChannelProfile(300.0, 700.0);
        const auto hotProf = petrology::felsicChannelProfile(300.0, 1200.0);
        const auto cappedProf = petrology::felsicChannelProfile(300.0, 2200.0);
        const auto bothHot = petrology::felsicChannelProfile(petrology::PrimordialSolidusK + 100.0, petrology::PrimordialSolidusK + 300.0);
        const auto invCapped = petrology::felsicChannelProfile(2200.0, 300.0);
        require(hotProf.mobilityKelvin > coolProf.mobilityKelvin + 250.0 &&
                cappedProf.mobilityKelvin > hotProf.mobilityKelvin &&
                cappedProf.sweptShare > hotProf.sweptShare && cappedProf.sweptShare <= 1.0 &&
                std::abs(bothHot.mobilityKelvin - petrology::PrimordialSolidusK) < 1.0e-9 &&
                std::abs(bothHot.flowCentre - 0.5) < 1.0e-9 &&
                std::abs(invCapped.mobilityKelvin - cappedProf.mobilityKelvin) < 1.0e-6 &&
                std::abs(invCapped.flowCentre - (1.0 - cappedProf.flowCentre)) < 1.0e-6,
                "FelsicChannelProfile handles solidus fast-path and inverted geotherm symmetry cleanly");
        const double drop = 1.0e-7;
        const double posFlow = petrology::advanceFelsicFaceM3(5.0e7, drop, 2.0e5, 3.0e5, 4.0e4, 1050.0, 1050.0, 1.0e6 * astronomy::JulianYear);
        const double negFlow = petrology::advanceFelsicFaceM3(-5.0e7, drop, 2.0e5, 3.0e5, 4.0e4, 1050.0, 1050.0, 1.0e6 * astronomy::JulianYear);
        require(posFlow > 0.0 && posFlow <= 5.0e7 / drop && std::abs(posFlow + negFlow) < 1.0e-6 * posFlow,
                "FelsicCreep pressure relaxation is antisymmetric and bounded by exact head equilibrium");

        // 4. MaficReaction (Davies et al. 2024; Morgan et al. 2025; Petersen et al. 2021; Ahrens & Schubert 1975).
        require(petrology::maficReactionFraction(0.3e9, 1000.0, 0.0, false) == 0.0 &&
                petrology::maficReactionFraction(2.0e9, 500.0, 0.0, false) == 0.0,
                "MaficReaction enforces shallow confinement onset and dry kinetic inhibition below 600 C");
        const double dryEcl = petrology::maficReactionFraction(2.5e9, 1100.0, 0.0, false);
        const double wetShallow = petrology::maficReactionFraction(2.5e9, 600.0, 1.0, true);
        require(dryEcl > 0.75 && dryEcl <= 1.0 && wetShallow >= 0.0 && wetShallow <= 1.0,
                "MaficReaction approaches dense Perple_X eclogite at high P-T and stays bounded when hydrated");
        std::array<double, 3> avg{0.0, 0.0, 0.0};
        petrology::blendHydratedMaficDepth(0.5e9, 1.5e9, 500.0, 1000.0, 0.5, true, 0.5e9, 0.5e9, avg);
        require(avg[0] >= 0.0 && avg[1] >= avg[0] && avg[2] >= avg[1] && avg[2] <= 1.0,
                "blendHydratedMaficDepth integrates monotonically with burial pressure");
    }

    // Balik 4 physics kernels: ShortwaveAtmosphere, CloudColumn, MarineCloud, CloudRadiation, PlanetClouds, CoreHeat.
    {
        // 1. ShortwaveAtmosphere (Dayspring/48; Goldblatt et al. 2013/2014).
        const auto vac = radiation::shortwaveAtmosphere({}, 288.0);
        require(std::abs(vac.reflected(0.25) - 0.25) < 1.0e-12 &&
                std::abs(vac.groundAbsorbed(0.25) - 0.75) < 1.0e-12,
                "ShortwaveAtmosphere recovers exact vacuum ground reflection and absorption");
        const auto steam = radiation::shortwaveAtmosphere({27.0e6 / physics::Gravity, 0.0, 0.0, 0.0}, 1438.0);
        const double steamAbsDark = 340.0 * (1.0 - steam.reflected(0.0));
        const double steamAbsBright = 340.0 * (1.0 - steam.reflected(1.0));
        require(steamAbsDark > 280.0 && steamAbsDark < 305.0 && std::abs(steamAbsDark - steamAbsBright) < 1.0,
                "ShortwaveAtmosphere reproduces Goldblatt 27 MPa pure-steam absorption independent of ground albedo");
        const auto co2Thick = radiation::shortwaveAtmosphere({0.0, 40.0e5 / physics::Gravity, 1.0e5 / physics::Gravity, 0.0}, 288.0);
        require(co2Thick.reflected(0.10) > 0.30,
                "ShortwaveAtmosphere raises clear-sky Rayleigh reflectance under dense CO2");

        // 2. CloudColumn (Ackerman & Marley 2001).
        const radiation::DryGasColumn earthDry{40.0, 21'000.0};
        const auto dryCol = radiation::cloudColumn(earthDry, 0.0, 288.0, 210.0, 180.0);
        require(dryCol.liquidKgM2 == 0.0 && dryCol.iceKgM2 == 0.0,
                "CloudColumn stays empty without atmospheric water");
        const auto earthCol = radiation::cloudColumn(earthDry, 25.0, 288.0, 210.0, 180.0, 0.7, radiation::saturatedWaterPressurePa(288.0));
        require(earthCol.liquidKgM2 > 0.0 && earthCol.iceKgM2 > 0.0 &&
                earthCol.topKelvin >= 210.0 && earthCol.topKelvin < 273.16 &&
                earthCol.above.waterKgM2 < 25.0 && earthCol.peakSettlingKgM2s > 0.0,
                "CloudColumn condenses mixed-phase liquid/ice cloud with optical top below freezing");

        // 3. MarineCloud (Wood & Bretherton 2006; Wyant et al. 1997; Zuidema et al. 2005).
        const auto coldMarine = radiation::marineCloud(earthDry, 1.0, 265.0, 270.0, 200.0, 1.0);
        require(coldMarine.cover == 0.0, "MarineCloud stays absent over frozen sea");
        const auto subtropMarine = radiation::marineCloud(earthDry, 25.0, 286.0, 300.0, 210.0, 1.0);
        require(subtropMarine.cover > 0.10 && subtropMarine.cover <= 0.60 &&
                subtropMarine.column.liquidKgM2 > 0.0 && subtropMarine.column.liquidKgM2 <= 0.15 + 1.0e-12 &&
                subtropMarine.column.topHeightM <= 700.0 + 1.0e-9,
                "MarineCloud forms capped shallow stratocumulus under tropical-subtropical inversion");

        // 4. CloudRadiation (Heng et al. 2014; Pluriel et al. 2019; Stephens 1978; Carone et al. 2025).
        const radiation::ShortwaveGasColumn earthTotal{25.0, 40.0 / physics::Gravity, radiation::gasPressures({}, 0.0).totalPa / physics::Gravity, 21'000.0 / physics::Gravity};
        const auto earthClear = radiation::shortwaveAtmosphere(earthTotal, 288.0);
        const auto clDelta = radiation::cloudRadiation({earthCol.above, earthTotal, earthClear, 256.0,
                                             earthCol.topKelvin, 210.0, 0.08, 0.07, 10.0e-6, 30.0e-6});
        require(clDelta.reflected[radiation::ShortwaveOceanIndex] > 0.20 &&
                clDelta.reflected[radiation::ShortwaveSnowIndex] < clDelta.reflected[radiation::ShortwaveOceanIndex] &&
                clDelta.longwaveWm2 < -20.0,
                "CloudRadiation strongly reflects SW over dark ocean and traps LW relative to clear sky");
        const auto prepOpt = radiation::prepareCloudOptics(earthCol.above, earthCol.topKelvin, 0.08, 0.07, 10.0e-6, 30.0e-6);
        const double lwCool = radiation::cloudLongwaveDeltaWm2(prepOpt, 256.0, 210.0, 1700.0);
        const double lwMoist = radiation::cloudLongwaveDeltaWm2(prepOpt, 278.0, 210.0, 30'000.0);
        require(lwCool < lwMoist && lwMoist < 0.0,
                "Carone Eddington IR window transmission attenuates cloud LW forcing in optically thick moist air");

        // 5. PlanetClouds (modern Earth, Snowball, monotonic OLR).
        radiation::HeatContext earthCtx;
        for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
            earthCtx.oceanShare[b] = 0.70 / double(radiation::HeatContext::AlbedoBins);
            earthCtx.felsicShare[b] = 0.25 / double(radiation::HeatContext::AlbedoBins);
            earthCtx.basaltShare[b] = 0.05 / double(radiation::HeatContext::AlbedoBins);
        }
        const auto wp288 = radiation::partitionWater(earthDry, 288.0, 2.7e6, 0.0);
        const auto cl288 = radiation::preparePlanetClouds(earthCtx, earthDry, wp288.vaporKgM2, 288.0, 340.3, 0.08, true);
        const auto rad288 = radiation::evaluatePlanetRadiation(earthCtx, cl288, earthDry, wp288.vaporKgM2, wp288.liquidKgM2, 288.0, 340.3, true);
        const auto wp230 = radiation::partitionWater(earthDry, 230.0, 2.7e6, 0.0);
        const auto cl230 = radiation::preparePlanetClouds(earthCtx, earthDry, wp230.vaporKgM2, 230.0, 340.3, 0.08, true);
        const auto rad230 = radiation::evaluatePlanetRadiation(earthCtx, cl230, earthDry, wp230.vaporKgM2, wp230.liquidKgM2, 230.0, 340.3, true);
        const auto rad292 = radiation::evaluatePlanetRadiation(earthCtx, cl288, earthDry,
                                                    radiation::partitionWater(earthDry, 292.0, 2.7e6, 0.0).vaporKgM2,
                                                    radiation::partitionWater(earthDry, 292.0, 2.7e6, 0.0).liquidKgM2, 292.0, 340.3, true);
        require(rad288.bondAlbedo >= 0.27 && rad288.bondAlbedo <= 0.34 &&
                std::abs(rad288.absorbedWm2 - rad288.outgoingWm2) < 10.0 &&
                rad230.bondAlbedo >= 0.60 && rad230.bondAlbedo <= 0.67 &&
                rad292.outgoingWm2 > rad288.outgoingWm2,
                "PlanetClouds reproduces modern Earth albedo/balance, Snowball albedo, and d(OLR)/dT > 0");
        // Steam clouds remain continuous across WaterCriticalKelvin (647.096 K) with upper-tropospheric
        // condensation aloft (no albedo/OLR cliff), and evaluatePlanetRadiationBlended matches endpoints.
        const auto clSub = radiation::preparePlanetClouds(earthCtx, earthDry, 2.7e6, 646.0, 340.3, 10.0, true);
        const auto clSuper = radiation::preparePlanetClouds(earthCtx, earthDry, 2.7e6, 648.0, 340.3, 10.0, true);
        const auto radSub = radiation::evaluatePlanetRadiation(earthCtx, clSub, earthDry, 2.7e6, 0.0, 646.0, 340.3, true);
        const auto radSuper = radiation::evaluatePlanetRadiation(earthCtx, clSuper, earthDry, 2.7e6, 0.0, 648.0, 340.3, true);
        const auto radBlend0 = radiation::evaluatePlanetRadiationBlended(earthCtx, cl288, cl230, 0.0, earthDry,
                                                              wp288.vaporKgM2, wp288.liquidKgM2, 288.0, 340.3, true);
        const auto radBlend1 = radiation::evaluatePlanetRadiationBlended(earthCtx, cl230, cl288, 1.0, earthDry,
                                                              wp288.vaporKgM2, wp288.liquidKgM2, 288.0, 340.3, true);
        require(clSub.stock.massKgM2() > 0.0 && clSuper.stock.massKgM2() > 0.0 &&
                std::abs(radSuper.bondAlbedo - radSub.bondAlbedo) < 0.05 &&
                std::abs(radSuper.outgoingWm2 - radSub.outgoingWm2) < 10.0 &&
                std::abs(radBlend0.outgoingWm2 - rad288.outgoingWm2) < 1.0e-12 &&
                std::abs(radBlend1.outgoingWm2 - rad288.outgoingWm2) < 1.0e-12 &&
                std::abs(radBlend0.bondAlbedo - rad288.bondAlbedo) < 1.0e-12 &&
                std::abs(radBlend1.bondAlbedo - rad288.bondAlbedo) < 1.0e-12,
                "PlanetClouds stays continuous across WaterCriticalKelvin and blended radiation matches endpoints");
        // Grid-free open-magma context must normalize total bin area to 1.0 (not 2.0).
        planet::Planet gridFree;
        gridFree.state.magmaOceanClosed = false;
        const auto gfCtx = planetHeatContext(gridFree);
        double gfSum = 0.0;
        for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b)
            gfSum += gfCtx.oceanShare[b] + gfCtx.basaltShare[b] + gfCtx.felsicShare[b] + gfCtx.magmaShare[b];
        require(std::abs(gfSum - 1.0) < 1.0e-12, "grid-free open magma radiation::HeatContext conserves unit area");
        // Zero-duration stepPlanetHeat returns finite diagnostic fluxes without division by zero.
        planet::Planet zeroDt = direct;
        const auto zeroFlux = stepPlanetHeat(zeroDt, zeroDt.time, 0.0, rheology::lidConductance(zeroDt.grid.get(), zeroDt.lid.solidLid, zeroDt.state.lithosphereM));
        require(std::isfinite(zeroFlux.absorbed) && std::isfinite(zeroFlux.outgoing) && std::isfinite(zeroFlux.conductive),
                "stepPlanetHeat handles zero-duration calls without NaN");

        // 6. CoreHeat hybrid (Barnes et al. 2020 exponential inner core + bridgmanite CMB + implicit exchange).
        require(mantle::innerCoreRadiusM(4200.0) == 0.0 && mantle::innerCoreRadiusM(4000.0) > 5.0e5 &&
                mantle::innerCoreRadiusM(3500.0) > mantle::innerCoreRadiusM(4000.0) &&
                mantle::coreEnthalpyJm2(4200.0) > mantle::coreEnthalpyJm2(4000.0) &&
                mantle::coreEnthalpyJm2(4000.0) > mantle::coreEnthalpyJm2(3500.0),
                "CoreHeat Barnes exponential inner-core radius and core enthalpy are smooth and monotonic");
        const double modernCmbTw = mantle::cmbHeatFluxSurfaceWm2(4000.0, 1600.0) * (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) * 1.0e-12;
        require(modernCmbTw > 5.0 && modernCmbTw < 25.0,
                "CoreHeat preserves bridgmanite lower-mantle CMB heat flux (~10-15 TW at modern Earth)");
        const auto coolEx = mantle::exchangeCoreHeat(4200.0, 1600.0, 50.0e6 * astronomy::JulianYear);
        const auto heatEx = mantle::exchangeCoreHeat(3000.0, 2200.0, 50.0e6 * astronomy::JulianYear);
        require(coolEx.boundaryKelvin < 4200.0 && coolEx.toMantleJm2 > 0.0 &&
                std::abs((mantle::coreEnthalpyJm2(4200.0) - mantle::coreEnthalpyJm2(coolEx.boundaryKelvin)) - coolEx.toMantleJm2) < 1.0e-12 * mantle::coreEnthalpyJm2(4200.0) &&
                heatEx.boundaryKelvin > 3000.0 && heatEx.toMantleJm2 < 0.0 &&
                std::abs((mantle::coreEnthalpyJm2(3000.0) - mantle::coreEnthalpyJm2(heatEx.boundaryKelvin)) - heatEx.toMantleJm2) < 1.0e-12 * mantle::coreEnthalpyJm2(3000.0),
                "CoreHeat simultaneous implicit core-mantle exchange conserves enthalpy in both cooling and heating");
    }
}

namespace {

struct PlanetStateHash128 {
    uint64_t lo{0xcbf29ce484222325ULL};
    uint64_t hi{0x84222325cbf29ce4ULL};

    void feedBytes(const uint8_t* ptr, size_t n) noexcept {
        for (size_t i = 0; i < n; ++i) {
            lo ^= uint64_t(ptr[i]);
            lo *= 0x100000001b3ULL;
            hi ^= uint64_t(ptr[i]) + 0x9e3779b97f4a7c15ULL + (lo << 6) + (lo >> 2);
            hi *= 0xbf58476d1ce4e5b9ULL;
            hi ^= hi >> 31;
        }
    }

    template <class T>
    void pod(const T& v) noexcept {
        static_assert(std::is_trivially_copyable_v<T>);
        feedBytes(reinterpret_cast<const uint8_t*>(&v), sizeof(T));
    }

    void flag(bool b) noexcept { pod(uint8_t(b ? 1 : 0)); }

    template <class T>
    void vecPod(const std::vector<T>& v) noexcept {
        static_assert(std::is_trivially_copyable_v<T>);
        pod(uint64_t(v.size()));
        if (!v.empty()) {
            feedBytes(reinterpret_cast<const uint8_t*>(v.data()), v.size() * sizeof(T));
        }
    }

    bool operator==(const PlanetStateHash128&) const = default;
};

// Computes an independent bit-exact 128-bit full-state hash directly over every authoritative
// field of `Planet` in memory (including every domain struct, ice ablation, structural fabric,
// landform, river channels, volcanic deposits, and event ledger).
PlanetStateHash128 computeFullPlanetHash(const planet::Planet& p) {
    PlanetStateHash128 h;
    h.pod(p.seed);
    h.pod(p.time);
    h.pod(p.pendingYears);
    h.pod(p.nextStepYears);
    h.pod(p.primitiveSilicaMassFraction);
    h.pod(p.grids.spec.synopticLevel);
    h.pod(p.grids.spec.tectonicLevel);
    h.pod(p.grids.spec.catchmentLevel);
    h.vecPod(p.mantleTemp);

    // Mantle
    h.vecPod(p.mantle.temp);
    h.vecPod(p.mantle.velEast);
    h.vecPod(p.mantle.velNorth);
    h.vecPod(p.mantle.divergence);
    h.pod(p.mantle.rmsSpeed);
    h.pod(p.mantle.peakSpeed);
    h.pod(p.mantle.lastStokesScale);
    h.pod(p.mantle.omega);
    h.pod(p.mantle.dayHours);
    h.pod(p.mantle.radiogenicHeat);
    h.vecPod(p.mantle.dynamicTopographyM);
    h.vecPod(p.mantle.plumes);
    h.pod(p.mantle.nextPlumeId);

    // Crust
    h.vecPod(p.crust.felsic);
    h.vecPod(p.crust.primordialMafic);
    h.vecPod(p.crust.basalt);
    h.vecPod(p.crust.sediment);
    h.vecPod(p.crust.basaltSediment);
    h.vecPod(p.crust.magmaticCrust);
    h.vecPod(p.crust.alteredCrust);
    h.vecPod(p.crust.cratonKeel);
    h.vecPod(p.crust.crustAge);
    h.vecPod(p.crust.meltTime);
    h.vecPod(p.crust.underplateAnomalyK);
    h.vecPod(p.crust.magmaShare);
    h.vecPod(p.crust.basement);
    h.vecPod(p.crust.crust);
    h.vecPod(p.crust.geotherm);
    h.vecPod(p.crust.digFloor);
    h.vecPod(p.crust.surfaceGrainShares);
    h.vecPod(p.crust.basaltSurfaceGrainShares);

    // Lid
    h.vecPod(p.lid.solidLid);
    h.vecPod(p.lid.viscosity);
    h.vecPod(p.lid.velocity);
    h.vecPod(p.lid.divergence);
    h.vecPod(p.lid.shearRate);
    h.vecPod(p.lid.strainRate);
    h.pod(p.lid.peakLidSpeedMPerYear);
    h.pod(p.lid.rmsLidSpeedMPerYear);

    // Tectonics + underthrust + structural fabric
    h.flag(p.tectonics.nucleated);
    h.pod(p.tectonics.lastForceError);
    h.flag(p.tectonics.lastSolveConverged);
    h.vecPod(p.tectonics.damage);
    h.vecPod(p.tectonics.faultPlasticSlipM);
    h.vecPod(p.tectonics.slabBasalt);
    h.vecPod(p.tectonics.slabPullMass);
    h.vecPod(p.tectonics.slabThermalDeficitJ);
    h.vecPod(p.tectonics.slabWater);
    h.vecPod(p.tectonics.arcSupply);
    h.pod(uint64_t(p.tectonics.underthrust.size()));
    for (const auto& u : p.tectonics.underthrust) {
        h.pod(u.donor);
        h.pod(u.edge);
        h.pod(u.path.signedAttachedKg);
        h.pod(u.path.dipRad);
        h.pod(u.path.rollbackPropensity);
        h.pod(u.path.rollbackSpeedMPerYr);
        h.pod(uint64_t(u.path.pending.size()));
        for (const auto& parcel : u.path.pending) h.pod(parcel);
    }
    {
        BinWriter fw;
        writeStructuralFabric(fw, p.tectonics.fabric);
        h.vecPod(fw.buf);
    }

    // Topography
    h.vecPod(p.topography.elevation);
    h.vecPod(p.topography.curvature);
    h.vecPod(p.topography.macroGrad);

    // Ocean
    h.pod(p.ocean.seaLevel);
    h.pod(p.ocean.marineSourceCell);
    h.pod(p.ocean.surfaceWater);
    h.pod(p.ocean.salinity);
    h.pod(p.ocean.tideMoments);
    h.vecPod(p.ocean.marineCellM3);
    h.vecPod(p.ocean.oceanWet);
    h.vecPod(p.ocean.oceanMask);
    h.vecPod(p.ocean.marinePoolLevel);
    h.vecPod(p.ocean.oceanCurrent);
    h.vecPod(p.ocean.seaSurfaceTemp);
    h.vecPod(p.ocean.oceanSalinity);
    h.vecPod(p.ocean.oceanUpwelling);
    h.vecPod(p.ocean.seaIce);
    h.vecPod(p.ocean.saltMassKg);
    h.vecPod(p.ocean.prevMarineDepthM);
    h.pod(p.ocean.overturningStrength);
    h.vecPod(p.ocean.convergenceFog);
    h.vecPod(p.ocean.deepVentilation);
    h.vecPod(p.ocean.anoxiaIndex);
    h.vecPod(p.ocean.blackShaleDepositedM);

    // Hydrology
    h.pod(p.hydrology.freshwaterVolume);
    h.vecPod(p.hydrology.freshwaterCellM3);
    h.vecPod(p.hydrology.landformExchange);
    h.vecPod(p.hydrology.riverDischarge);
    h.vecPod(p.hydrology.freshwaterLevel);
    h.vecPod(p.hydrology.riverLevel);
    h.pod(p.hydrology.riverWaterBudgetM3);
    h.vecPod(p.hydrology.riverWaterAllowanceM3);
    h.vecPod(p.hydrology.mouthDischargeM3Yr);
    h.vecPod(p.hydrology.sedimentBudgetM3);
    h.vecPod(p.hydrology.downstreamCell);
    h.vecPod(p.hydrology.transportedSedimentM3);

    // Glaciology (all IceState fields including ablationMeltM3Yr, basal thermal/sliding & lastSolveConverged)
    h.vecPod(p.ice.thicknessM);
    h.vecPod(p.ice.giaEffectiveLoadM);
    h.vecPod(p.ice.occupancyYears);
    h.vecPod(p.ice.fluxIntegralM2);
    h.vecPod(p.ice.flowFluxVecM2);
    h.vecPod(p.ice.ablationMeltM3Yr);
    h.vecPod(p.ice.basalSlideSpeedMYr);
    h.vecPod(p.ice.basalMeltMYr);
    h.flag(p.ice.lastSolveConverged);

    // Climate, Carbon, Impacts, Volcanism, Events, Ledger, State
    h.pod(p.climate.weatherDatumM);
    h.pod(p.climate.surfaceKelvin);
    h.vecPod(p.climate.temperature);
    h.vecPod(p.climate.precipitation);

    {
        BinWriter cw;
        writeCarbon(cw, p.carbon);
        writeState(cw, p.state);
        h.vecPod(cw.buf);
    }
    h.pod(p.ledger);

    h.pod(uint64_t(p.impacts.craters.size()));
    for (const auto& c : p.impacts.craters) {
        BinWriter crw;
        writeCrater(crw, c);
        h.vecPod(crw.buf);
    }
    h.pod(uint64_t(p.volcanism.vents.size()));
    for (const auto& v : p.volcanism.vents) {
        BinWriter vw;
        writeVent(vw, v);
        h.vecPod(vw.buf);
    }
    h.vecPod(p.volcanism.feed);

    h.pod(p.events.nextId);
    h.pod(p.events.lastMegathrustAgeYears);
    h.pod(uint64_t(p.events.events.size()));
    for (const auto& e : p.events.events) {
        BinWriter ew;
        writeEvent(ew, e);
        h.vecPod(ew.buf);
    }

    // Volcanic deposits, Landform, RiverWater
    {
        BinWriter dw;
        writeVolcanicDeposits(dw, p.volcanicDeposits);
        h.vecPod(dw.buf);
    }
    h.flag(p.landform != nullptr);
    if (p.landform) {
        h.pod(p.landform->years);
        h.vecPod(p.landform->relief);
        h.vecPod(p.landform->active);
        const bool hasCuts = p.landform->channels && !p.landform->channels->cuts.empty();
        h.flag(hasCuts);
        if (hasCuts) {
            h.pod(uint64_t(p.landform->channels->cuts.size()));
            for (const auto& cut : p.landform->channels->cuts) {
                h.pod(cut.rim);
                h.pod(cut.fraction);
                h.pod(cut.depthM);
            }
        }
    }
    h.flag(p.riverWater != nullptr);
    if (p.riverWater) {
        h.pod(p.riverWater->volumeM3);
        h.pod(p.riverWater->allocatedM3);
        h.pod(p.riverWater->priorSurfaceWater);
        h.pod(p.riverWater->priorSeaLevel);
        h.pod(p.riverWater->priorFreshwaterVolume);
        h.pod(p.riverWater->priorMarineSourceCell);
        h.pod(uint64_t(p.riverWater->banks.size()));
        for (const auto& b : p.riverWater->banks) {
            h.pod(b.face); h.pod(b.bankCorner); h.pod(b.riseM);
            h.pod(b.depthM); h.pod(b.runM); h.pod(b.flowAxis);
        }
        h.pod(uint64_t(p.riverWater->channels.size()));
        for (const auto& ch : p.riverWater->channels) {
            h.pod(ch.uncutRiseM); h.pod(ch.wettedRunM); h.pod(ch.depthM); h.pod(ch.flowAxis);
        }
        h.pod(uint64_t(p.riverWater->receipts.size()));
        for (const auto& rc : p.riverWater->receipts) {
            h.pod(rc.cell); h.pod(rc.priorMarineM3);
        }
        h.pod(uint64_t(p.riverWater->marineRestores.size()));
        for (const auto& mr : p.riverWater->marineRestores) {
            h.pod(mr.cell); h.pod(mr.priorPoolLevel); h.pod(mr.priorOceanWet);
        }
        h.pod(uint64_t(p.riverWater->freshwaterRestores.size()));
        for (const auto& fr : p.riverWater->freshwaterRestores) {
            h.pod(fr.cell); h.pod(fr.priorFreshM3); h.pod(fr.priorFreshLevel);
        }
    }

    return h;
}

} // namespace

// Explicit Issue #9 Golden Test: proves bit-exact 0 -> 500 Myr -> save -> load -> 1 Gyr
// full-state hash equality against direct 0 -> 1 Gyr evolution, plus clean rejection of
// corrupted CRC32, truncated payloads, wrong magic, and mismatched schema/physics versions.
void testCheckpointGolden() {
    const auto t0 = std::chrono::steady_clock::now();
    const unsigned threads = std::max(1u, std::min(8u, std::thread::hardware_concurrency()));
    core::Workers workers(threads > 1 ? threads - 1 : 0);

    constexpr uint64_t seed = 42;
    constexpr double midAge = 500.0e6;
    constexpr double endAge = 1.0e9;
    const auto spec = grid::PlanetaryGridSpec::fromLevels(2, 2, 4);

    // 1. Evolve 0 -> 1 Gyr directly, capturing the exact mid-run 500 Myr checkpoint via the
    //    evolution callback (matching WorldLoader's cadence checkpoint path) to prove bit-exactness.
    std::vector<uint8_t> ckpt500;
    double captured500Age = 0.0;
    const planet::Planet direct1G = evolvePlanet(
        seed, endAge, spec, &workers,
        [&](const EvolutionProgress& p) {
            if (ckpt500.empty() && p.planet && p.currentYears >= midAge) {
                ckpt500 = serializePlanet(*p.planet);
                captured500Age = p.planet->time;
            }
        });
    require(!ckpt500.empty(), "captured 500 Myr checkpoint during 0 -> 1 Gyr evolution");
    const auto hdr = peekCheckpoint(ckpt500);
    require(hdr.has_value()
                && hdr->schemaVersion == CheckpointSchemaVersion
                && hdr->physicsModelVersion == PhysicsModelVersion
                && hdr->seed == seed
                && hdr->gridSpec == spec
                && hdr->ageYears == captured500Age
                && hdr->compressedBytes < hdr->rawPayloadBytes,
            "Golden 500 Myr checkpoint header & compression metadata are valid");

    // 2. Verify all corruption, truncation, magic, schema, physics, and gridSpec rejections cleanly return nullopt.
    {
        const std::vector<uint8_t> emptyBytes;
        require(!peekCheckpoint(emptyBytes).has_value() && !deserializePlanet(emptyBytes, &workers).has_value(),
                "empty checkpoint buffer cleanly returns std::nullopt");

        const std::vector<uint8_t> shortHdr(ckpt500.begin(), ckpt500.begin() + std::ptrdiff_t(CheckpointHeaderBytes - 1));
        require(!peekCheckpoint(shortHdr).has_value() && !deserializePlanet(shortHdr, &workers).has_value(),
                "truncated header cleanly returns std::nullopt");

        for (size_t cutLen : {CheckpointHeaderBytes, CheckpointHeaderBytes + (ckpt500.size() - CheckpointHeaderBytes) / 2, ckpt500.size() - 1}) {
            const std::vector<uint8_t> trunc(ckpt500.begin(), ckpt500.begin() + std::ptrdiff_t(cutLen));
            const auto res = loadCheckpoint(trunc, &workers);
            require(res.status == CheckpointStatus::TruncatedPayload && !res.planet.has_value()
                        && !deserializePlanet(trunc, &workers).has_value(),
                    "truncated checkpoint payload cleanly returns TruncatedPayload / std::nullopt");
        }

        auto badMagic = ckpt500;
        badMagic[0] ^= 0xFFu;
        require(!peekCheckpoint(badMagic).has_value()
                    && loadCheckpoint(badMagic, &workers).status == CheckpointStatus::InvalidHeader
                    && !deserializePlanet(badMagic, &workers).has_value(),
                "wrong checkpoint magic cleanly returns InvalidHeader / std::nullopt");

        auto badSchema = ckpt500;
        badSchema[4] ^= 0x01u;
        require(!peekCheckpoint(badSchema).has_value()
                    && loadCheckpoint(badSchema, &workers).status == CheckpointStatus::SchemaVersionMismatch
                    && !deserializePlanet(badSchema, &workers).has_value(),
                "mismatched schemaVersion cleanly returns SchemaVersionMismatch / std::nullopt");

        for (uint32_t badPhys : {PhysicsModelVersion - 1u, PhysicsModelVersion + 1u}) {
            const auto res = loadCheckpoint(ckpt500, &workers, badPhys, spec);
            require(res.status == CheckpointStatus::PhysicsModelMismatch && !res.planet.has_value()
                        && !deserializePlanet(ckpt500, &workers, badPhys, spec).has_value(),
                    "mismatched physicsModelVersion cleanly returns PhysicsModelMismatch / std::nullopt");
        }

        const auto wrongSpec = grid::PlanetaryGridSpec::fromLevels(3, 3, 5);
        require(loadCheckpoint(ckpt500, &workers, PhysicsModelVersion, wrongSpec).status == CheckpointStatus::GridSpecMismatch
                    && !deserializePlanet(ckpt500, &workers, PhysicsModelVersion, wrongSpec).has_value(),
                "mismatched gridSpec cleanly returns GridSpecMismatch / std::nullopt");

        auto badPayload = ckpt500;
        badPayload[CheckpointHeaderBytes + (badPayload.size() - CheckpointHeaderBytes) / 2] ^= 0x3Cu;
        require(loadCheckpoint(badPayload, &workers).status == CheckpointStatus::CorruptPayload
                    && !deserializePlanet(badPayload, &workers).has_value(),
                "corrupted payload byte cleanly fails CRC32 and returns std::nullopt");

        auto badHeaderCrc = ckpt500;
        badHeaderCrc[CheckpointHeaderBytes - 1] ^= 0x01u;
        require(loadCheckpoint(badHeaderCrc, &workers).status == CheckpointStatus::CorruptPayload
                    && !deserializePlanet(badHeaderCrc, &workers).has_value(),
                "corrupted header CRC32 field cleanly fails integrity check and returns std::nullopt");
    }

    // 3. Deserialize 500 Myr checkpoint and continue 500 Myr -> 1 Gyr.
    const auto loaded500 = deserializePlanet(ckpt500, &workers, PhysicsModelVersion, spec);
    require(loaded500.has_value(), "valid 500 Myr checkpoint deserializes cleanly");
    const planet::Planet resumed1G = seekPlanet(*loaded500, endAge, &workers);

    // 4. Verify bit-identical 128-bit full-state hash, identical serialized bytes, and equalGeology.
    const PlanetStateHash128 hashResumed = computeFullPlanetHash(resumed1G);
    const PlanetStateHash128 hashDirect = computeFullPlanetHash(direct1G);
    const std::vector<uint8_t> wireResumed = serializePlanet(resumed1G);
    const std::vector<uint8_t> wireDirect = serializePlanet(direct1G);
    const double elapsedSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::printf("  [CheckpointGolden] 0 -> %.1f Myr (%.1f KB raw -> %.1f KB gz) -> save/load -> 1 Gyr == direct 0 -> 1 Gyr\n"
                "    hash(resumed) = %016llx%016llx | hash(direct) = %016llx%016llx | wireEq=%s | time = %.2f s\n",
                captured500Age * 1e-6,
                double(hdr->rawPayloadBytes) / 1024.0, double(hdr->compressedBytes) / 1024.0,
                static_cast<unsigned long long>(hashResumed.hi), static_cast<unsigned long long>(hashResumed.lo),
                static_cast<unsigned long long>(hashDirect.hi), static_cast<unsigned long long>(hashDirect.lo),
                (wireResumed == wireDirect) ? "YES" : "NO",
                elapsedSec);

    require(hashResumed == hashDirect,
            "0 -> 500 Myr -> save -> load -> 1 Gyr full-state 128-bit Planet hash MUST be bit-identical to direct 0 -> 1 Gyr");
    require(wireResumed == wireDirect,
            "0 -> 500 Myr -> save -> load -> 1 Gyr serialized bytes MUST be bit-identical to direct 0 -> 1 Gyr");
    equalGeology(resumed1G, direct1G);

    // 5. Wave 3 Phase-1 v35 bit-identical round-trip proof for ALL new PlanetaryState,
    //    OceanCirculationState, IceState::ablationMeltM3Yr, and EventLedger/MegafloodOutburst fields.
    {
        planet::Planet p35 = *loaded500;
        const size_t n = size_t(p35.grid->cells);
        p35.state.magneticPolarity = -1;
        p35.state.reversalFactor = 0.625;
        p35.state.milankovitchForcing = 0.94375;
        p35.state.milankovitch65NAnomalyWm2 = -28.125;
        p35.state.snowballActive = true;
        p35.state.capCarbonatePulseM = 14.375;
        p35.ocean.overturningStrength = 0.735f;
        p35.ocean.convergenceFog.assign(n, 0.0f);
        p35.ocean.deepVentilation.assign(n, 0.0f);
        p35.ocean.anoxiaIndex.assign(n, 0.0f);
        p35.ocean.blackShaleDepositedM.assign(n, 0.0f);
        p35.ice.ablationMeltM3Yr.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            p35.ocean.convergenceFog[i] = float(i % 7) * 0.125f;
            p35.ocean.deepVentilation[i] = float((i + 2) % 9) * 0.1f;
            p35.ocean.anoxiaIndex[i] = float((i + 5) % 11) * 0.08f;
            p35.ocean.blackShaleDepositedM[i] = float(i % 13) * 0.375f;
            p35.ice.ablationMeltM3Yr[i] = double(i % 17) * 1.25e9;
        }
        p35.events.recordMegafloodShock(p35.time + 1.0e6, {0.2, -0.4, 0.89442719}, 3.7e15, 1.0e8, 3.6e22, 420'000.0);
        require(std::holds_alternative<MegafloodOutburst>(p35.events.events.back().payload),
                "newly recorded future-age MegafloodOutburst sorts to tail of EventLedger");
        p35.events.events.back().emittedAshKg = 9.5e11;
        p35.events.events.back().emittedCo2Mol = 4.25e13;
        p35.events.events.back().radiusM = 420'000.0;

        const auto bytes35 = serializePlanet(p35);
        const auto rt35 = deserializePlanet(bytes35, &workers, PhysicsModelVersion, spec);
        require(rt35.has_value(), "Phase-1 v35 full-field checkpoint deserializes cleanly");
        require(rt35->state == p35.state
                    && rt35->state.magneticPolarity == -1
                    && rt35->state.reversalFactor == 0.625
                    && rt35->state.milankovitchForcing == 0.94375
                    && rt35->state.milankovitch65NAnomalyWm2 == -28.125
                    && rt35->state.snowballActive
                    && rt35->state.capCarbonatePulseM == 14.375,
                "v35 checkpoint preserves all PlanetaryState geomagnetic/Milankovitch/Snowball fields bit-identically");
        require(rt35->ocean.overturningStrength == p35.ocean.overturningStrength
                    && rt35->ocean.convergenceFog == p35.ocean.convergenceFog
                    && rt35->ocean.deepVentilation == p35.ocean.deepVentilation
                    && rt35->ocean.anoxiaIndex == p35.ocean.anoxiaIndex
                    && rt35->ocean.blackShaleDepositedM == p35.ocean.blackShaleDepositedM,
                "v35 checkpoint preserves all OceanCirculationState AMOC/fog/anoxia/blackShale fields bit-identically");
        require(rt35->ice.ablationMeltM3Yr == p35.ice.ablationMeltM3Yr,
                "v35 checkpoint preserves IceState::ablationMeltM3Yr bit-identically");
        require(rt35->events == p35.events
                    && std::holds_alternative<MegafloodOutburst>(rt35->events.events.back().payload)
                    && rt35->events.events.back().emittedAshKg == 9.5e11
                    && rt35->events.events.back().emittedCo2Mol == 4.25e13
                    && rt35->events.events.back().radiusM == 420'000.0,
                "v35 checkpoint preserves EventLedger MegafloodOutburst & emittedAshKg/Co2Mol/radiusM bit-identically");
        require(computeFullPlanetHash(*rt35) == computeFullPlanetHash(p35),
                "v35 checkpoint 128-bit full-state hash matches bit-identically across all Phase-1 fields");

        // Reject malformed v35 vector sizes cleanly.
        planet::Planet badOcean = p35;
        badOcean.ocean.blackShaleDepositedM.push_back(1.0f);
        require(!deserializePlanet(serializePlanet(badOcean), &workers, PhysicsModelVersion, spec).has_value(),
                "v35 checkpoint rejects mismatched OceanCirculationState vector size");
        planet::Planet badAbl = p35;
        badAbl.ice.ablationMeltM3Yr.push_back(1.0);
        require(!deserializePlanet(serializePlanet(badAbl), &workers, PhysicsModelVersion, spec).has_value(),
                "v35 checkpoint rejects mismatched IceState::ablationMeltM3Yr vector size");

        // 6. Evolved-ocean black shale history invariance across direct == Stop == save/load == repeated publish.
        planet::Planet shaleBase = *loaded500;
        require(shaleBase.ocean.surfaceWater > 0.0, "500 Myr golden checkpoint has an active surface ocean");
        publishPlanetSurface(shaleBase, &workers);
        shaleBase.ocean.blackShaleDepositedM.assign(n, 0.0f);
        for (size_t i = 0; i < n; ++i) {
            if (shaleBase.ocean.oceanWet[i]) shaleBase.ocean.blackShaleDepositedM[i] = 1.0f + float(i % 7) * 0.25f;
        }
        const auto shaleBaseBytes = serializePlanet(shaleBase);
        const auto shaleLoaded = deserializePlanet(shaleBaseBytes, &workers, PhysicsModelVersion, spec);
        require(shaleLoaded.has_value(), "evolved ocean with blackShaleDepositedM > 0 deserializes cleanly");

        const double shaleTarget = shaleBase.time + 15.0e6;
        std::atomic<bool> stopFlag{false};
        int stepsDone = 0;
        planet::Planet shaleStopped = seekPlanet(
            shaleBase, shaleTarget, &workers,
            [&](const EvolutionProgress& p) {
                if (p.currentYears > shaleBase.time && ++stepsDone >= 3) stopFlag.store(true, std::memory_order_relaxed);
            },
            &stopFlag);
        resetPlanetPendingYears(shaleStopped);
        syncPlanetRotationClock(shaleStopped);
        publishPlanetSurface(shaleStopped, &workers);

        const planet::Planet shaleDirect = seekPlanet(shaleBase, shaleStopped.time, &workers);
        const planet::Planet shaleFromDisk = seekPlanet(*shaleLoaded, shaleStopped.time, &workers);
        planet::Planet shaleRepub = shaleDirect;
        publishPlanetSurface(shaleRepub, &workers);
        publishPlanetSurface(shaleRepub, &workers);

        const auto wDirect = serializePlanet(shaleDirect);
        const auto wStop = serializePlanet(shaleStopped);
        const auto wDisk = serializePlanet(shaleFromDisk);
        const auto wRepub = serializePlanet(shaleRepub);
        bool shalePreserved = shaleDirect.ocean.blackShaleDepositedM.size() == shaleBase.ocean.blackShaleDepositedM.size();
        double maxShaleGain = 0.0;
        for (size_t i = 0; shalePreserved && i < shaleBase.ocean.blackShaleDepositedM.size(); ++i) {
            if (shaleDirect.ocean.blackShaleDepositedM[i] < shaleBase.ocean.blackShaleDepositedM[i]) shalePreserved = false;
            maxShaleGain = std::max(maxShaleGain,
                double(shaleDirect.ocean.blackShaleDepositedM[i]) - double(shaleBase.ocean.blackShaleDepositedM[i]));
        }
        require(shalePreserved && maxShaleGain > 0.0
                    && wStop == wDirect && wDisk == wDirect && wRepub == wDirect
                    && computeFullPlanetHash(shaleStopped) == computeFullPlanetHash(shaleDirect)
                    && computeFullPlanetHash(shaleFromDisk) == computeFullPlanetHash(shaleDirect)
                    && computeFullPlanetHash(shaleRepub) == computeFullPlanetHash(shaleDirect),
                "evolved ocean with blackShaleDepositedM > 0 preserves prior shale, accumulates committed deposition, and is bit-identical across direct == Stop == save/load == repeated publish");
    }
}
