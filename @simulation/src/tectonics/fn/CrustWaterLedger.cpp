#include "tectonics/fn/CrustWater.hpp"

#include "core/fn/Approx.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::tectonics {
namespace {

void debitBoundWater(std::span<const CrustAlteration> alteredCrust, double& stock, double released) {
    if (released < 0.0 || stock < 0.0 || !std::isfinite(released) || !std::isfinite(stock))
        throw std::logic_error("invalid crustal water transfer");

    const double after = stock - released;
    if (after >= 0.0) {
        stock = after;
        return;
    }
    // On exhaustion, the physical stocks resolve rounding from separate sums.
    double remaining = 0.0;
    for (const auto& column : alteredCrust)
        remaining += column.shallowWater + column.buriedWater + column.sedimentPoreWater;
    if (!(remaining >= 0.0 && remaining - after <= 1.0e-12 * released))
        throw std::logic_error("crustal water release exceeds its reservoir");
    stock = remaining;
}

} // namespace

double boundCrustWaterVolume(const CrustState& crust) {
    double water = 0.0;
    for (const auto& column : crust.alteredCrust)
        water += column.shallowWater + column.buriedWater + column.sedimentPoreWater;
    return water;
}

double slabWaterVolume(const TectonicsState& tectonics) {
    double water = 0.0;
    for (const auto& contacts : tectonics.slabWater)
        for (const auto& slab : contacts) water += slab.shallow + slab.buried;
    for (const auto& contact : tectonics.underthrust) {
        const auto stock = slabPathInventory(contact.path);
        water += stock.shallowWater + stock.buriedWater + stock.shallowFluidWater + stock.buriedFluidWater;
    }
    return water;
}

void releaseBoundWater(std::span<const CrustAlteration> alteredCrust, const WaterLedgerView& ledger,
                       double released, CrustWaterDestination destination) {
    if (released == 0.0) return;
    debitBoundWater(alteredCrust, ledger.boundWater, released);
    switch (destination) {
        case CrustWaterDestination::Surface: ledger.surfaceWater += released; break;
        case CrustWaterDestination::Vapor: break;
        case CrustWaterDestination::Mantle: ledger.trappedWater += released; break;
        case CrustWaterDestination::MantleMelt: ledger.dissolvedWater += released; break;
        case CrustWaterDestination::Slab: ledger.slabWater += released; break;
        case CrustWaterDestination::Magma: ledger.magmaticWater += released; break;
    }
}

void releaseBoundWaterToSurface(std::span<const CrustAlteration> alteredCrust, double& boundWater,
                                double& surfaceWater, double released) {
    if (released == 0.0) return;
    debitBoundWater(alteredCrust, boundWater, released);
    surfaceWater += released;
}

void releaseSlabWater(const TectonicsState& tectonics, const WaterLedgerView& ledger,
                      double remaining, double returned, double retained,
                      double reattached, double magmatic) {
    const double available = ledger.slabWater;
    const double accounted = remaining + (returned + retained + reattached + magmatic);
    if (!(available >= 0.0 && remaining >= 0.0 && returned >= 0.0 && retained >= 0.0
          && reattached >= 0.0 && magmatic >= 0.0) ||
        !std::isfinite(available) || !std::isfinite(accounted))
        throw std::logic_error("invalid slab water transfer");
    // Separate nonnegative sums cover the old and new contact stocks and
    // all destinations. Bound their rounding by the mesh and current mass.
    double contacts = 6.0 * tectonics.slabWater.size();
    for (const auto& contact : tectonics.underthrust) contacts += contact.path.pending.size();
    const double roundoff = std::numeric_limits<double>::epsilon() * (4.0 + 4.0 * contacts);
    if (std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("slab water stocks do not balance");
    ledger.slabWater = remaining;
    ledger.surfaceWater += returned;
    ledger.trappedWater += retained;
    ledger.boundWater += reattached;
    ledger.magmaticWater += magmatic;
}

void buryCrustWater(CrustAlteration& crust, double areaM2, double placedBasaltM3, double totalBasaltM3) {
    if (areaM2 <= 0.0 || placedBasaltM3 <= 0.0 || crust.shallowWater <= 0.0) return;
    // Only bury shallow water into the deep gabbroic layer once total basalt thickness
    // actually extends below the CrustHydrationDepthM (2 km) circulation zone.
    const double upperVol = areaM2 * petrology::CrustHydrationDepthM;
    double buriedBasalt = placedBasaltM3;
    if (totalBasaltM3 >= 0.0) {
        const double deepVol = std::max(0.0, totalBasaltM3 - upperVol);
        if (deepVol <= 0.0) return;
        buriedBasalt = std::min(placedBasaltM3, deepVol);
    }
    const double share = -core::approx::expm1(-buriedBasalt / upperVol);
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
    const double upper = std::min(areaM2 * petrology::CrustHydrationDepthM, basaltM3);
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

} // namespace derivean::tectonics
