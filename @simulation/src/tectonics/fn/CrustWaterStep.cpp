#include "tectonics/fn/CrustWater.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <numeric>
#include <vector>

namespace derivean::tectonics {

void stepCrustWater(const CrustWaterStepContext& ctx, double dtYears, core::Workers* workers) {
    const double available = ctx.ocean.surfaceWater - ctx.freshwaterVolume;
    if (available <= 0.0 || dtYears <= 0.0) return;

    const auto& grid = ctx.grid;
    const bool hasAlteredCrust = !ctx.crust.alteredCrust.empty();
    const bool localStock = !ctx.ocean.marineCellM3.empty();
    const bool hasDamage = !ctx.tectonics.damage.empty();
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
            const double level = ocean::marineLevelAt(ctx.ocean, ctx.elevation, std::size_t(i));
            const double waterDepth = level - ctx.elevation[i];
            if (level == ocean::DryWaterLevel || waterDepth <= 0.0 || ctx.crust.basalt[i] <= 0.0) continue;

            const double area = grid.area[i];
            double exposedArea = area;
            if (!ctx.crust.magmaticCrust.empty() && ctx.crust.magmaticCrust[i].lava.volume > 0.0) {
                const double lava = ctx.crust.magmaticCrust[i].lava.volume / area;
                // Mesh-independent sub-grid lava blanket sealing scale (~50 m solidifying flow sheet).
                constexpr double LavaSealScaleM = 50.0;
                exposedArea *= LavaSealScaleM / (lava + LavaSealScaleM);
            }
            if (exposedArea <= 0.0) continue;
            const double felsicM = ctx.crust.felsic[i] / area;
            const double basaltM = ctx.crust.basalt[i] / area;
            const double cover = (ctx.crust.felsic[i] + sedimentVolume(ctx.crust, i)) / area;
            const double lid = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(i));
            // Smooth Ingebritsen & Manning (1999) permeability attenuation through overlying cover.
            const double coverSeal = petrology::hydrothermalCoverAttenuation(cover);
            const double basaltDepth = std::min({basaltM, std::max(0.0, lid - cover),
                                                 petrology::CrustHydrationDepthM * coverSeal});
            if (basaltDepth <= 0.0) continue;

            // Use the committed surface anomaly and Stefan lid. Rendered
            // weather and sea-temperature caches can differ after a seek.
            const double surface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * ctx.mantleTemp[i];
            const double localMantleK = ctx.mantlePotentialKelvin + ctx.mantleTemp[i];
            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surface, localMantleK));
            const double gradient = std::max(0.0, lidBaseK - surface) / lid;
            const double top = surface + gradient * cover;
            const double base = top + gradient * basaltDepth;
            const double coverMass = (ctx.crust.felsic[i] * petrology::FelsicDensity
                                    + sedimentVolume(ctx.crust, i) * petrology::SedimentDensity) / area;
            const double pressure = ocean::surfaceOverburden(ctx.surfacePressurePa, ctx.ocean, grid.area, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, std::size_t(i)) + physics::Gravity * coverMass;
            const auto hydration = petrology::crustHydration(pressure, top, base, basaltDepth, dtYears, exposedArea);
            const double capacity = hydration.capacityKg / physics::LiquidEquivalentDensity;
            const double existing = hasAlteredCrust ? ctx.crust.alteredCrust[i].shallowWater : 0.0;
            const double shallowReq = std::max(0.0, capacity - existing) * hydration.reactedFraction;
            // Outer-rise bend faulting in mature oceanic lithosphere opens deep seawater
            // pathways into serpentinized lower gabbro/uppermost mantle below HydrothermalKelvin
            // (Ranero et al. 2003; Faccenda et al. 2009; van Keken et al. 2011).
            double buriedReq = 0.0;
            const double dmg = hasDamage ? std::clamp(double(ctx.tectonics.damage[i]), 0.0, 1.0) : 0.0;
            if (dmg > 0.35 && radiation::waterPhaseAt(top, pressure).liquidShare > 0.0) {
                const double bendDepth = petrology::bendFaultSerpentiniteDepthM(
                    lid, felsicM, basaltM, cover, surface, gradient, dmg, coverSeal);
                if (bendDepth > 0.0) {
                    const double deepCap = bendDepth * exposedArea
                        * (petrology::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity);
                    const double existingBuried = hasAlteredCrust ? ctx.crust.alteredCrust[i].buriedWater : 0.0;
                    buriedReq = std::max(0.0, deepCap - existingBuried) * bendReacted;
                }
            }
            const double cellLimit = localStock ? ctx.ocean.marineCellM3[i] : waterDepth * area;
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
    if (!hasAlteredCrust) ctx.crust.alteredCrust.resize(shallowDemands.size());
    const double share = std::min(1.0, available / requested);
    double taken = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double room = std::max(0.0, available - taken);
        double shallowAmt = std::min(shallowDemands[i] * share, room);
        double buriedAmt = std::min(buriedDemands[i] * share, std::max(0.0, room - shallowAmt));
        if (localStock) {
            const double before = ctx.ocean.marineCellM3[i];
            const double after = std::max(0.0, before - (shallowAmt + buriedAmt));
            const double actual = before - after;
            shallowAmt = std::min(shallowAmt, actual);
            buriedAmt = actual - shallowAmt;
            ctx.ocean.marineCellM3[i] = after;
        }
        ctx.crust.alteredCrust[i].shallowWater += shallowAmt;
        ctx.crust.alteredCrust[i].buriedWater += buriedAmt;
        taken += shallowAmt + buriedAmt;
    }
    ctx.ocean.surfaceWater -= taken;
    ctx.boundWater += taken;
}

} // namespace derivean::tectonics
