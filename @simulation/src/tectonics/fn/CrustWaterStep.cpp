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
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <numeric>
#include <vector>

namespace derivean::tectonics {

bool stepCrustWater(const CrustWaterStepContext& ctx, double dtYears, core::Workers* workers) {
    if (dtYears <= 0.0) return false;

    const auto& grid = ctx.grid;
    const bool hasAlteredCrust = !ctx.crust.alteredCrust.empty();
    const bool localStock = !ctx.ocean.marineCellM3.empty();
    const bool hasDamage = !ctx.tectonics.damage.empty();
    const bool hasSed = !ctx.crust.sediment.empty();
    const bool hasBasSed = !ctx.crust.basaltSediment.empty();
    const double bendReacted = -core::approx::expm1(-dtYears / (5.0 * chronology::Myr));
    // Hydraulic pore-water equilibration timescale (~100 yr for permeable marine clastics;
    // Athy 1930; Sclater & Christie 1980, credits/planet.md).
    const double poreEquilFrac = -core::approx::expm1(-dtYears / 100.0);

    struct CrustWaterScratch {
        std::vector<double> sedDemands, shallowDemands, buriedDemands, poreExpulsions;
    };
    static thread_local CrustWaterScratch tlsCw;
    auto& sedDemands = tlsCw.sedDemands;
    auto& shallowDemands = tlsCw.shallowDemands;
    auto& buriedDemands = tlsCw.buriedDemands;
    auto& poreExpulsions = tlsCw.poreExpulsions;
    sedDemands.assign(std::size_t(grid.cells), 0.0);
    shallowDemands.assign(std::size_t(grid.cells), 0.0);
    buriedDemands.assign(std::size_t(grid.cells), 0.0);
    poreExpulsions.assign(std::size_t(grid.cells), 0.0);

    const bool hasAvailableOcean = (ctx.ocean.surfaceWater - ctx.freshwaterVolume) > 0.0;
    const auto request = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double area = grid.area[idx];
            const double felSedM = hasSed ? ctx.crust.sediment[idx] / area : 0.0;
            const double basSedM = hasBasSed ? ctx.crust.basaltSediment[idx] / area : 0.0;
            const bool hasCellSed = (felSedM + basSedM) > 0.0;
            const double existingSedPore = hasAlteredCrust ? ctx.crust.alteredCrust[idx].sedimentPoreWater : 0.0;
            const double existingBasalt = hasAlteredCrust ? ctx.crust.alteredCrust[idx].shallowWater : 0.0;
            const double basaltM = ctx.crust.basalt[idx] / area;
            const double level = hasAvailableOcean ? ocean::marineLevelAt(ctx.ocean, ctx.elevation, idx) : ocean::DryWaterLevel;
            const double waterDepth = level != ocean::DryWaterLevel ? (level - ctx.elevation[idx]) : 0.0;
            const bool submerged = level != ocean::DryWaterLevel && waterDepth > 0.0;

            if (!submerged && !(existingSedPore > 0.0)) continue;
            if (!hasCellSed && !(ctx.crust.basalt[idx] > 0.0) && !(existingSedPore > 0.0)) continue;

            const auto comp = hasCellSed
                ? petrology::compactSedimentColumn(felSedM, basSedM, 0.0)
                : petrology::CompactedSediment{};
            const double sedPoreCap = area * comp.poreHeightM;

            // Expel excess sediment pore water conservatively when compaction or diagenesis reduces
            // pore space below currently held sedimentPoreWater (Sclater & Christie 1980).
            if (existingSedPore > sedPoreCap) {
                poreExpulsions[idx] = (existingSedPore - sedPoreCap) * poreEquilFrac;
            }
            if (!submerged) continue;

            double sedReq = 0.0;
            if (sedPoreCap > existingSedPore) {
                sedReq = (sedPoreCap - existingSedPore) * poreEquilFrac;
            }

            double basaltReq = 0.0;
            double buriedReq = 0.0;
            if (ctx.crust.basalt[idx] > 0.0) {
                double exposedArea = area;
                if (!ctx.crust.magmaticCrust.empty() && ctx.crust.magmaticCrust[idx].lava.volume > 0.0) {
                    const double lava = ctx.crust.magmaticCrust[idx].lava.volume / area;
                    constexpr double LavaSealScaleM = 50.0;
                    exposedArea *= LavaSealScaleM / (lava + LavaSealScaleM);
                }
                if (exposedArea > 0.0) {
                    const double felsicM = ctx.crust.felsic[idx] / area;
                    const double cover = felsicM + comp.compactedThicknessM;
                    const double lid = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, idx);
                    const double coverSeal = petrology::hydrothermalCoverAttenuation(cover);
                    const double basaltDepth = std::min({basaltM, std::max(0.0, lid - cover),
                                                         petrology::CrustHydrationDepthM * coverSeal});
                    if (basaltDepth > 0.0) {
                        const double surface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * ctx.mantleTemp[idx];
                        const double localMantleK = ctx.mantlePotentialKelvin + ctx.mantleTemp[idx];
                        const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surface, localMantleK));
                        const double gradient = std::max(0.0, lidBaseK - surface) / lid;
                        const double top = surface + gradient * cover;
                        const double base = top + gradient * basaltDepth;
                        const double poreWaterMassKgM2 = area > 0.0
                            ? (std::min(existingSedPore, sedPoreCap) / area) * physics::LiquidEquivalentDensity
                            : 0.0;
                        const double coverMass = felsicM * petrology::FelsicDensity
                            + comp.solidMassKgM2 + poreWaterMassKgM2;
                        const double pressure = ocean::surfaceOverburden(ctx.surfacePressurePa, ctx.ocean, grid.area, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, idx)
                            + physics::Gravity * coverMass;
                        const auto hydration = petrology::crustHydration(pressure, top, base, basaltDepth, dtYears, exposedArea);
                        const double capacity = hydration.capacityKg / physics::LiquidEquivalentDensity;
                        basaltReq = std::max(0.0, capacity - existingBasalt) * hydration.reactedFraction;
                        const double dmg = hasDamage ? rheology::grainDamageSoftening(ctx.tectonics.damage[idx]) : 0.0;
                        if (dmg > 0.35 && radiation::waterPhaseAt(top, pressure).liquidShare > 0.0) {
                            const double bendDepth = petrology::bendFaultSerpentiniteDepthM(
                                lid, felsicM, basaltM, cover, surface, gradient, dmg, coverSeal);
                            if (bendDepth > 0.0) {
                                const double deepCap = bendDepth * exposedArea
                                    * (petrology::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity);
                                const double existingBuried = hasAlteredCrust ? ctx.crust.alteredCrust[idx].buriedWater : 0.0;
                                buriedReq = std::max(0.0, deepCap - existingBuried) * bendReacted;
                            }
                        }
                    }
                }
            }
            const double cellLimit = localStock ? ctx.ocean.marineCellM3[idx] : waterDepth * area;
            const double totalReq = sedReq + basaltReq + buriedReq;
            if (totalReq > 0.0 && cellLimit > 0.0) {
                const double cellScale = std::min(1.0, cellLimit / totalReq);
                sedDemands[idx] = sedReq * cellScale;
                shallowDemands[idx] = basaltReq * cellScale;
                buriedDemands[idx] = buriedReq * cellScale;
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, request, 256);
    else request(0, grid.cells);

    double expelledTotal = 0.0;
    if (hasAlteredCrust) {
        const bool liquidSurface = ctx.ocean.surfaceWater > 0.0 && ctx.surfaceKelvin < ctx.boilingKelvin;
        for (int i = 0; i < grid.cells; ++i) {
            const std::size_t idx = std::size_t(i);
            const double expel = std::min(ctx.crust.alteredCrust[idx].sedimentPoreWater, poreExpulsions[idx]);
            if (!(expel > 0.0)) continue;
            ctx.crust.alteredCrust[idx].sedimentPoreWater -= expel;
            if (liquidSurface)
                ocean::placeSurfaceWater(ctx.ocean, ctx.freshwaterCellM3, ctx.freshwaterVolume, idx, expel);
            expelledTotal += expel;
        }
        if (expelledTotal > 0.0)
            releaseBoundWater(ctx.crust.alteredCrust, ctx.water, expelledTotal,
                              liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    }

    const double available = ctx.ocean.surfaceWater - ctx.freshwaterVolume;
    if (available <= 0.0) return expelledTotal > 0.0;

    const double requested = std::accumulate(sedDemands.begin(), sedDemands.end(), 0.0)
                           + std::accumulate(shallowDemands.begin(), shallowDemands.end(), 0.0)
                           + std::accumulate(buriedDemands.begin(), buriedDemands.end(), 0.0);
    if (requested <= 0.0) return expelledTotal > 0.0;
    if (!hasAlteredCrust) ctx.crust.alteredCrust.resize(shallowDemands.size());
    const double share = std::min(1.0, available / requested);
    double taken = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const std::size_t idx = std::size_t(i);
        const double room = std::max(0.0, available - taken);
        double sedAmt = std::min(sedDemands[idx] * share, room);
        double shallowAmt = std::min(shallowDemands[idx] * share, std::max(0.0, room - sedAmt));
        double buriedAmt = std::min(buriedDemands[idx] * share, std::max(0.0, room - sedAmt - shallowAmt));
        if (localStock) {
            const double before = ctx.ocean.marineCellM3[idx];
            const double after = std::max(0.0, before - (sedAmt + shallowAmt + buriedAmt));
            const double actual = before - after;
            sedAmt = std::min(sedAmt, actual);
            shallowAmt = std::min(shallowAmt, actual - sedAmt);
            buriedAmt = actual - sedAmt - shallowAmt;
            ctx.ocean.marineCellM3[idx] = after;
        }
        ctx.crust.alteredCrust[idx].sedimentPoreWater += sedAmt;
        ctx.crust.alteredCrust[idx].shallowWater += shallowAmt;
        ctx.crust.alteredCrust[idx].buriedWater += buriedAmt;
        taken += sedAmt + shallowAmt + buriedAmt;
    }
    ctx.ocean.surfaceWater -= taken;
    ctx.water.boundWater += taken;
    return expelledTotal > 0.0 || taken > 0.0;
}

} // namespace derivean::tectonics
