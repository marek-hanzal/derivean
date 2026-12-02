// Seafloor hydrothermal hydration, bend-fault serpentinization and bound-water
// ledger accounting share one spatial water owner (274 lines).
#include "sphere/fn/SphereCrustWater.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/WaterPhase.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

void debitBoundWater(SpherePlanet& planet, double released) {
    double& stock = planet.ledger.boundWater;
    if (released < 0.0 || stock < 0.0 || !std::isfinite(released) || !std::isfinite(stock))
        throw std::logic_error("invalid crustal water transfer");

    const double after = stock - released;
    if (after >= 0.0) {
        stock = after;
        return;
    }
    // On exhaustion, the physical stocks resolve rounding from separate sums.
    const double remaining = boundCrustWaterVolume(planet);
    if (!(remaining >= 0.0 && remaining - after <= 1.0e-12 * released))
        throw std::logic_error("crustal water release exceeds its reservoir");
    stock = remaining;
}

} // namespace

void stepSphereCrustWater(SpherePlanet& planet, double dtYears, Workers* workers) {
    const double available = planet.surfaceWater - planet.freshwaterVolume;
    if (available <= 0.0 || dtYears <= 0.0) return;

    const auto& grid = *planet.grid;
    const bool hasAlteredCrust = !planet.alteredCrust.empty();
    const bool localStock = !planet.marineCellM3.empty();
    const bool hasDamage = !planet.tectonics.damage.empty();
    const double bendReacted = -approx::expm1(-dtYears / (5.0 * Myr));
    struct CrustWaterScratch {
        std::vector<double> shallowDemands, buriedDemands;
    };
    static thread_local CrustWaterScratch tlsCw;
    auto& shallowDemands = tlsCw.shallowDemands;
    auto& buriedDemands = tlsCw.buriedDemands;
    shallowDemands.assign(size_t(grid.cells), 0.0);
    buriedDemands.assign(size_t(grid.cells), 0.0);
    const auto request = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double level = marineLevelAt(planet, size_t(i));
            const double waterDepth = level - planet.elevation[i];
            if (level == DryWaterLevel || waterDepth <= 0.0 || planet.basalt[i] <= 0.0) continue;

            const double area = grid.area[i];
            double exposedArea = area;
            if (!planet.magmaticCrust.empty() && planet.magmaticCrust[i].lava.volume > 0.0) {
                const double lava = planet.magmaticCrust[i].lava.volume / area;
                const double relief = planet.macroGrad.empty() ? 0.0 : length(planet.macroGrad[i]) * std::sqrt(area);
                exposedArea *= 1.0 - lava / std::max(lava, relief);
            }
            if (exposedArea <= 0.0) continue;
            const double felsicM = planet.felsic[i] / area;
            const double basaltM = planet.basalt[i] / area;
            const double cover = (planet.felsic[i] + sedimentVolume(planet, i)) / area;
            const double lid = lithosphereDepthAt(planet, size_t(i));
            // Fault-hosted hydrothermal circulation penetrates thin pelagic cover on
            // oceanic crust, sealing off smoothly beneath >6 km continental cover
            // (Fisher & Becker 2000; Ranero et al. 2003; Alt et al. 1996).
            const double coverSeal = std::clamp(1.0 - std::max(0.0, cover - 1000.0) / 5000.0, 0.0, 1.0);
            const double basaltDepth = std::min({basaltM, std::max(0.0, lid - cover),
                                                 CrustHydrationDepthM * coverSeal});
            if (basaltDepth <= 0.0) continue;

            // Use the committed surface anomaly and Stefan lid. Rendered
            // weather and sea-temperature caches can differ after a seek.
            const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
            const double localMantleK = planet.state.mantlePotentialKelvin + planet.mantleTemp[i];
            const double lidBaseK = std::min(PrimordialSolidusK, std::max(surface, localMantleK));
            const double gradient = std::max(0.0, lidBaseK - surface) / lid;
            const double top = surface + gradient * cover;
            const double base = top + gradient * basaltDepth;
            const double coverMass = (planet.felsic[i] * FelsicDensity
                                    + sedimentVolume(planet, i) * SedimentDensity) / area;
            const double pressure = sphereSurfaceOverburden(planet, size_t(i)) + Gravity * coverMass;
            const auto hydration = crustHydration(pressure, top, base, basaltDepth, dtYears, exposedArea);
            const double capacity = hydration.capacityKg / LiquidEquivalentDensity;
            const double existing = hasAlteredCrust ? planet.alteredCrust[i].shallowWater : 0.0;
            const double shallowReq = std::max(0.0, capacity - existing) * hydration.reactedFraction;
            // Outer-rise bend faulting in mature rigid oceanic lithosphere (lid >= 35 km)
            // opens deep seawater pathways through lower gabbro into serpentinized uppermost
            // mantle below ~673 K (~2 wt% H2O; Ranero et al. 2003; Faccenda et al. 2009;
            // van Keken et al. 2011).
            double buriedReq = 0.0;
            const double dmg = hasDamage ? std::clamp(double(planet.tectonics.damage[i]), 0.0, 1.0) : 0.0;
            const double bendShare = std::clamp((dmg - 0.35) / 0.65, 0.0, 1.0);
            if (bendShare > 0.0 && lid >= 35'000.0 && coverSeal > 0.0 && felsicM < 8'000.0
                && basaltM > CrustHydrationDepthM && waterPhaseAt(top, pressure).liquidShare > 0.0) {
                constexpr double SerpentiniteKelvin = 673.15;
                constexpr double SerpentiniteWaterFraction = 0.020; // 2.0 wt% H2O (van Keken et al. 2011)
                const double deepTop = surface + gradient * (cover + CrustHydrationDepthM);
                if (deepTop < SerpentiniteKelvin) {
                    const double thermalRoom = gradient > 0.0
                        ? (SerpentiniteKelvin - deepTop) / gradient : 3'000.0;
                    const double bendDepth = std::min({std::max(0.0, lid - cover - CrustHydrationDepthM),
                                                       thermalRoom, 3'000.0 * bendShare * coverSeal});
                    if (bendDepth > 0.0) {
                        const double deepCap = bendDepth * exposedArea
                            * (MantleDensity * SerpentiniteWaterFraction / LiquidEquivalentDensity);
                        const double existingBuried = hasAlteredCrust ? planet.alteredCrust[i].buriedWater : 0.0;
                        buriedReq = std::max(0.0, deepCap - existingBuried) * bendReacted;
                    }
                }
            }
            const double cellLimit = localStock ? planet.marineCellM3[i] : waterDepth * area;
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
    if (!hasAlteredCrust) planet.alteredCrust.resize(shallowDemands.size());
    const double share = std::min(1.0, available / requested);
    double taken = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double room = std::max(0.0, available - taken);
        double shallowAmt = std::min(shallowDemands[i] * share, room);
        double buriedAmt = std::min(buriedDemands[i] * share, std::max(0.0, room - shallowAmt));
        if (localStock) {
            const double before = planet.marineCellM3[i];
            const double after = std::max(0.0, before - (shallowAmt + buriedAmt));
            const double actual = before - after;
            shallowAmt = std::min(shallowAmt, actual);
            buriedAmt = actual - shallowAmt;
            planet.marineCellM3[i] = after;
        }
        planet.alteredCrust[i].shallowWater += shallowAmt;
        planet.alteredCrust[i].buriedWater += buriedAmt;
        taken += shallowAmt + buriedAmt;
    }
    planet.surfaceWater -= taken;
    planet.ledger.boundWater += taken;
}

double boundCrustWaterVolume(const SpherePlanet& planet) {
    double water = 0.0;
    for (const auto& column : planet.alteredCrust) water += column.shallowWater + column.buriedWater;
    return water;
}

double slabWaterVolume(const SpherePlanet& planet) {
    double water = 0.0;
    for (const auto& contacts : planet.tectonics.slabWater)
        for (const auto& slab : contacts) water += slab.shallow + slab.buried;
    for (const auto& contact : planet.tectonics.underthrust) {
        const auto stock = slabPathInventory(contact.path);
        water += stock.shallowWater + stock.buriedWater + stock.shallowFluidWater + stock.buriedFluidWater;
    }
    return water;
}

void releaseBoundWater(SpherePlanet& planet, double released, CrustWaterDestination destination) {
    if (released == 0.0) return;
    debitBoundWater(planet, released);
    switch (destination) {
        case CrustWaterDestination::Surface: planet.surfaceWater += released; break;
        case CrustWaterDestination::Vapor: break;
        case CrustWaterDestination::Mantle: planet.ledger.trappedWater += released; break;
        case CrustWaterDestination::MantleMelt: planet.ledger.dissolvedWater += released; break;
        case CrustWaterDestination::Slab: planet.ledger.slabWater += released; break;
        case CrustWaterDestination::Magma: planet.ledger.magmaticWater += released; break;
    }
}

void releaseSlabWater(SpherePlanet& planet, double remaining, double returned, double retained,
                      double reattached, double magmatic) {
    const double available = planet.ledger.slabWater;
    const double accounted = remaining + (returned + retained + reattached + magmatic);
    if (!(available >= 0.0 && remaining >= 0.0 && returned >= 0.0 && retained >= 0.0
          && reattached >= 0.0 && magmatic >= 0.0) ||
        !std::isfinite(available) || !std::isfinite(accounted))
        throw std::logic_error("invalid slab water transfer");
    // Separate nonnegative sums cover the old and new contact stocks and
    // all destinations. Bound their rounding by the mesh and current mass.
    double contacts = 6.0 * planet.tectonics.slabWater.size();
    for (const auto& contact : planet.tectonics.underthrust) contacts += contact.path.pending.size();
    const double roundoff = std::numeric_limits<double>::epsilon() * (4.0 + 4.0 * contacts);
    if (std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("slab water stocks do not balance");
    planet.ledger.slabWater = remaining;
    planet.surfaceWater += returned;
    planet.ledger.trappedWater += retained;
    planet.ledger.boundWater += reattached;
    planet.ledger.magmaticWater += magmatic;
}

void buryCrustWater(CrustAlteration& crust, double areaM2, double placedBasaltM3, double totalBasaltM3) {
    if (areaM2 <= 0.0 || placedBasaltM3 <= 0.0 || crust.shallowWater <= 0.0) return;
    // Only bury shallow water into the deep gabbroic layer once total basalt thickness
    // actually extends below the CrustHydrationDepthM (2 km) circulation zone.
    const double upperVol = areaM2 * CrustHydrationDepthM;
    double buriedBasalt = placedBasaltM3;
    if (totalBasaltM3 >= 0.0) {
        const double deepVol = std::max(0.0, totalBasaltM3 - upperVol);
        if (deepVol <= 0.0) return;
        buriedBasalt = std::min(placedBasaltM3, deepVol);
    }
    const double share = -approx::expm1(-buriedBasalt / upperVol);
    const double water = crust.shallowWater * share;
    crust.shallowWater -= water;
    crust.buriedWater += water;
}

SlabWater takeCrustWater(CrustAlteration& crust, double fraction) {
    const double share = std::clamp(fraction, 0.0, 1.0);
    const double shallow = crust.shallowWater * share;
    const double buried = crust.buriedWater * share;
    crust.shallowWater -= shallow;
    crust.buriedWater -= buried;
    return {shallow, buried};
}

double cutCrustWater(CrustAlteration& crust, double areaM2, double basaltM3, double removedM3, CrustSide side) {
    const double removed = std::clamp(removedM3, 0.0, basaltM3);
    if (areaM2 <= 0.0 || removed <= 0.0 || (crust.shallowWater <= 0.0 && crust.buriedWater <= 0.0)) return 0.0;
    const double upper = std::min(areaM2 * CrustHydrationDepthM, basaltM3);
    const double lower = basaltM3 - upper;
    if (lower <= 0.0) {
        crust.shallowWater += crust.buriedWater;
        crust.buriedWater = 0.0;
    }
    const double cutUpper = side == CrustSide::Surface ? std::min(upper, removed)
                                                      : std::max(0.0, removed - lower);
    const double cutLower = removed - cutUpper;
    const double releaseUpper = crust.shallowWater * (cutUpper / upper);
    const double releaseLower = lower > 0.0 ? crust.buriedWater * (cutLower / lower) : 0.0;
    crust.shallowWater -= releaseUpper;
    crust.buriedWater -= releaseLower;

    // As the upper rock is stripped, part of the buried layer reaches
    // the same circulation depth below the lowered surface.
    const double lowerLeft = lower - cutLower;
    if (cutUpper > 0.0 && lowerLeft > 0.0) {
        const double exposed = crust.buriedWater * std::min(1.0, cutUpper / lowerLeft);
        crust.buriedWater -= exposed;
        crust.shallowWater += exposed;
    }
    return releaseUpper + releaseLower;
}

} // namespace derivean::sim
