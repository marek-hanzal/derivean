#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Hash.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "mantle/fn/Mantle.hpp"
#include "channels/type/RiverWater.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::planet {
namespace {

// Total planetary H2O inventory (~1.30 ocean masses): 1.335e18 m^3 modern surface ocean
// (Eakins & Sharman 2010 / ETOPO1; cf. 1.332e18 m^3 in Charette & Smith 2010) plus ~0.405e18 m^3
// retained in mantle, hydrated crust, slabs, and escape (Hirschmann 2006).
constexpr double EarthOceanVolume = 1.74e18;
constexpr double PrimordialMaficDepth = 4500.0; // m basalt-equivalent shallow liquid stock
constexpr double TotalBasaltInventory = 4.5e19; // m^3 finite mafic crust + upper mantle reservoir

} // namespace

bool stepPlanet(Planet& planet, double dtYears) {
    const double target = planet.time + planet.pendingYears + dtYears;
    if (!(dtYears > 0.0) || !std::isfinite(target) || !advanceGeology(planet, target, nullptr)) return false;
    publishSurfaceInternal(planet, nullptr);
    return true;
}

Planet evolveStandardPlanet(uint64_t seed, double time, core::Workers* workers,
                            const EvolutionProgressCallback& onProgress,
                            const std::atomic<bool>* cancel) {
    return evolvePlanet(seed, time, productionGridSpec(), workers, onProgress, cancel);
}

Planet evolvePlanet(uint64_t seed, double time, grid::PlanetaryGridSpec gridSpec,
                    core::Workers* workers,
                    const EvolutionProgressCallback& onProgress,
                    const std::atomic<bool>* cancel) {
    Planet planet;
    planet.seed = seed;
    planet.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(impacts::seedPrimordialImpactors(seed));
    planet.primitiveSilicaMassFraction = petrology::seedPrimitiveSilica(seed);
    planet.grids = grid::makePlanetaryGrids(gridSpec);
    planet.grid = planet.grids.tectonic;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);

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
    planet.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
    planet.tectonics.fabric.edges.assign(grid.edges.size(), tectonics::EdgeKinematics{});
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
    planet.ice.thicknessM.assign(n, 0.0f);
    planet.ice.giaEffectiveLoadM.assign(n, 0.0f);
    planet.ice.occupancyYears.assign(n, 0.0f);
    planet.ice.fluxIntegralM2.assign(n, 0.0f);
    planet.ice.flowFluxVecM2.assign(n, geometry::Vec3{});

    planet.ledger.waterInventory = EarthOceanVolume * core::ranged(core::hash(core::stream(seed, 0x57415452), 1), 0.96, 1.04);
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
    tectonics::stepTectonics(planetTectonicsContext(planet), 0.0, {}, workers);
    isostasy::updateElevation(planetElevationContext(planet), workers);
    ocean::solveSeaLevel({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory,
        planet.crust.primordialMafic.empty() ? std::span<const double>(planet.crust.felsic) : std::span<const double>{}}, false);
    { auto cctx = planetClimateContext(planet); weather::updateMeanRain(cctx, workers); }
    tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers);
    advanceGeology(planet, std::isfinite(time) ? std::max(0.0, time) : 0.0, workers, onProgress, cancel);
    if (!cancel || !cancel->load(std::memory_order_relaxed)) publishSurfaceInternal(planet, workers);
    return planet;
}

Planet seekPlanet(const Planet& checkpoint, double time, core::Workers* workers,
                  const EvolutionProgressCallback& onProgress,
                  const std::atomic<bool>* cancel) {
    if (!checkpoint.grid || !std::isfinite(time) || time < checkpoint.time)
        return evolvePlanet(checkpoint.seed, time, planetGridSpec(checkpoint), workers, onProgress, cancel);

    Planet planet = checkpoint;
    const double startTime = planet.time;
    const bool changed = advanceGeology(planet, time, workers, onProgress, cancel);
    if (!cancel || !cancel->load(std::memory_order_relaxed)) {
        if (changed) {
            const double elapsedYears = std::max(0.0, planet.time - startTime);
            // Beyond ~1e5 yr (>2e5 ocean mixed-layer relaxation timescales), prior SST/salinity
            // memory decays below the 1e-5 solver tolerance; use exact equilibrium (dtSec=0) so
            // deep-time seekPlanet matches evolvePlanet bit-for-bit while short resumes preserve SST.
            constexpr double OceanEquilibriumYears = 1.0e5;
            const double dtSec = elapsedYears < OceanEquilibriumYears
                ? elapsedYears * astronomy::JulianYear
                : 0.0;
            publishSurfaceInternal(planet, workers, dtSec);
        } else if (planet.lastGeologyStatus.committed && planet.ocean.seaSurfaceTemp.empty()) {
            publishSurfaceInternal(planet, workers, 0.0);
        }
    }
    return planet;
}

} // namespace derivean::planet
