#include "tectonics/fn/CrustWater.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "ocean/fn/Marine.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <numeric>
#include <vector>

namespace derivean::tectonics {

void stepCrustWater(planet::Planet& planet, double dtYears, core::Workers* workers) {
    const double available = planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume;
    if (available <= 0.0 || dtYears <= 0.0) return;

    const auto& grid = *planet.grid;
    const bool hasAlteredCrust = !planet.crust.alteredCrust.empty();
    const bool localStock = !planet.ocean.marineCellM3.empty();
    const bool hasDamage = !planet.tectonics.damage.empty();
    const double bendReacted = -core::approx::expm1(-dtYears / (5.0 * chronology::Myr));
    struct CrustWaterScratch {
        std::vector<double> shallowDemands, buriedDemands;
    };
    static thread_local CrustWaterScratch tlsCw;
    auto& shallowDemands = tlsCw.shallowDemands;
    auto& buriedDemands = tlsCw.buriedDemands;
    shallowDemands.assign(std::size_t(grid.cells), 0.0);
    buriedDemands.assign(std::size_t(grid.cells), 0.0);
    const auto request = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double level = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, std::size_t(i));
            const double waterDepth = level - planet.topography.elevation[i];
            if (level == ocean::DryWaterLevel || waterDepth <= 0.0 || planet.crust.basalt[i] <= 0.0) continue;

            const double area = grid.area[i];
            double exposedArea = area;
            if (!planet.crust.magmaticCrust.empty() && planet.crust.magmaticCrust[i].lava.volume > 0.0) {
                const double lava = planet.crust.magmaticCrust[i].lava.volume / area;
                // Mesh-independent sub-grid lava blanket sealing scale (~50 m solidifying flow sheet).
                constexpr double LavaSealScaleM = 50.0;
                exposedArea *= LavaSealScaleM / (lava + LavaSealScaleM);
            }
            if (exposedArea <= 0.0) continue;
            const double felsicM = planet.crust.felsic[i] / area;
            const double basaltM = planet.crust.basalt[i] / area;
            const double cover = (planet.crust.felsic[i] + isostasy::sedimentVolume(planet, i)) / area;
            const double lid = lithosphereDepthAt(planet, std::size_t(i));
            // Smooth Ingebritsen & Manning (1999) permeability attenuation through overlying cover.
            const double coverSeal = petrology::hydrothermalCoverAttenuation(cover);
            const double basaltDepth = std::min({basaltM, std::max(0.0, lid - cover),
                                                 petrology::CrustHydrationDepthM * coverSeal});
            if (basaltDepth <= 0.0) continue;

            // Use the committed surface anomaly and Stefan lid. Rendered
            // weather and sea-temperature caches can differ after a seek.
            const double surface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
            const double localMantleK = planet.state.mantlePotentialKelvin + planet.mantleTemp[i];
            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surface, localMantleK));
            const double gradient = std::max(0.0, lidBaseK - surface) / lid;
            const double top = surface + gradient * cover;
            const double base = top + gradient * basaltDepth;
            const double coverMass = (planet.crust.felsic[i] * petrology::FelsicDensity
                                    + isostasy::sedimentVolume(planet, i) * petrology::SedimentDensity) / area;
            const double pressure = ocean::surfaceOverburden(planet.state.surfacePressurePa, planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, std::size_t(i)) + physics::Gravity * coverMass;
            const auto hydration = petrology::crustHydration(pressure, top, base, basaltDepth, dtYears, exposedArea);
            const double capacity = hydration.capacityKg / physics::LiquidEquivalentDensity;
            const double existing = hasAlteredCrust ? planet.crust.alteredCrust[i].shallowWater : 0.0;
            const double shallowReq = std::max(0.0, capacity - existing) * hydration.reactedFraction;
            // Outer-rise bend faulting in mature oceanic lithosphere opens deep seawater
            // pathways into serpentinized lower gabbro/uppermost mantle below HydrothermalKelvin
            // (Ranero et al. 2003; Faccenda et al. 2009; van Keken et al. 2011).
            double buriedReq = 0.0;
            const double dmg = hasDamage ? std::clamp(double(planet.tectonics.damage[i]), 0.0, 1.0) : 0.0;
            if (dmg > 0.35 && radiation::waterPhaseAt(top, pressure).liquidShare > 0.0) {
                const double bendDepth = petrology::bendFaultSerpentiniteDepthM(
                    lid, felsicM, basaltM, cover, surface, gradient, dmg, coverSeal);
                if (bendDepth > 0.0) {
                    const double deepCap = bendDepth * exposedArea
                        * (petrology::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity);
                    const double existingBuried = hasAlteredCrust ? planet.crust.alteredCrust[i].buriedWater : 0.0;
                    buriedReq = std::max(0.0, deepCap - existingBuried) * bendReacted;
                }
            }
            const double cellLimit = localStock ? planet.ocean.marineCellM3[i] : waterDepth * area;
            const double totalReq = shallowReq + buriedReq;
            if (totalReq > 0.0 && cellLimit > 0.0) {
                const double cellScale = std::min(1.0, cellLimit / totalReq);
                shallowDemands[i] = shallowReq * cellScale;
                buriedDemands[i] = buriedReq * cellScale;
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, request, 256);
    else request(0, grid.cells);

    const double requested = std::accumulate(shallowDemands.begin(), shallowDemands.end(), 0.0)
                           + std::accumulate(buriedDemands.begin(), buriedDemands.end(), 0.0);
    if (requested <= 0.0) return;
    if (!hasAlteredCrust) planet.crust.alteredCrust.resize(shallowDemands.size());
    const double share = std::min(1.0, available / requested);
    double taken = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double room = std::max(0.0, available - taken);
        double shallowAmt = std::min(shallowDemands[i] * share, room);
        double buriedAmt = std::min(buriedDemands[i] * share, std::max(0.0, room - shallowAmt));
        if (localStock) {
            const double before = planet.ocean.marineCellM3[i];
            const double after = std::max(0.0, before - (shallowAmt + buriedAmt));
            const double actual = before - after;
            shallowAmt = std::min(shallowAmt, actual);
            buriedAmt = actual - shallowAmt;
            planet.ocean.marineCellM3[i] = after;
        }
        planet.crust.alteredCrust[i].shallowWater += shallowAmt;
        planet.crust.alteredCrust[i].buriedWater += buriedAmt;
        taken += shallowAmt + buriedAmt;
    }
    planet.ocean.surfaceWater -= taken;
    planet.ledger.boundWater += taken;
}

} // namespace derivean::tectonics
