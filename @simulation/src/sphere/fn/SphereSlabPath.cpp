// Shallow slab parcel advection, conductive heating, eclogite phase buoyancy,
// and buoyant up-dip exhumation share one ordered path representation (295 lines).
#include "sphere/fn/SphereSlabPath.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace derivean::sim {
namespace {

const double ArcPathM = exact::hypot(ArcDepthM, SlabArcOffsetM);
const double Descent = ArcDepthM / ArcPathM;
const double PressurePerPathMetre = Gravity * MantleDensity * Descent;

void addMaterial(SlabPathMaterial& sum, const SlabPathMaterial& addition) {
    sum.basalt += addition.basalt;
    sum.basaltSediment += addition.basaltSediment;
    sum.felsicSediment += addition.felsicSediment;
    sum.residue += addition.residue;
    sum.shallowWater += addition.shallowWater;
    sum.buriedWater += addition.buriedWater;
    sum.carbonateMol += addition.carbonateMol;
}

auto materialPresence(const SlabPathMaterial& material) {
    return std::array{material.basalt > 0.0, material.basaltSediment > 0.0, material.felsicSediment > 0.0,
                      material.residue > 0.0, material.shallowWater > 0.0, material.buriedWater > 0.0,
                      material.carbonateMol > 0.0};
}

void appendSlabIntake(SlabPath& path, double lengthM, const SlabPathIntake& intake) {
    // Coalesce short contiguous intervals to bound storage during sustained
    // creep. Keep occupied endpoints, gaps and material arrival fronts.
    const double maxSpanM = ArcPathM / 64.0;
    if (path.pending.empty() || path.pending.back().nearM != lengthM || path.pending.back().farM > maxSpanM ||
        materialPresence(path.pending.back().intake.material) != materialPresence(intake.material)) {
        path.pending.push_back({0.0, lengthM, intake});
        return;
    }

    auto& rear = path.pending.back();
    auto& merged = rear.intake;
    const double lengthShare = lengthM / rear.farM;
    const double basalt = merged.material.basalt + intake.material.basalt;
    const double basaltShare = basalt > 0.0 ? intake.material.basalt / basalt : lengthShare;
    merged.basaltTopPressurePa = std::lerp(merged.basaltTopPressurePa, intake.basaltTopPressurePa, basaltShare);
    merged.basaltBasePressurePa = std::lerp(merged.basaltBasePressurePa, intake.basaltBasePressurePa, basaltShare);
    merged.basaltKelvin = std::lerp(merged.basaltKelvin, intake.basaltKelvin, basaltShare);
    merged.thermalThicknessM = std::lerp(merged.thermalThicknessM, intake.thermalThicknessM, lengthShare);
    merged.thermalExcessKg += intake.thermalExcessKg;
    addMaterial(merged.material, intake.material);
    rear.nearM = 0.0;
}

SlabPathIntake takePortion(SlabPathIntake& intake, double share) {
    const auto take = [share](double& stock) {
        const double portion = stock * share;
        stock -= portion;
        return portion;
    };
    SlabPathIntake result = intake;
    auto& rock = intake.material;
    result.material = {take(rock.basalt), take(rock.basaltSediment), take(rock.felsicSediment),
                       take(rock.residue), take(rock.shallowWater), take(rock.buriedWater), take(rock.carbonateMol)};
    result.thermalExcessKg = take(intake.thermalExcessKg);
    return result;
}

void exchangeHeat(SlabPathIntake& intake, double years, double ambientKelvin) {
    if (years <= 0.0 || intake.thermalThicknessM <= 0.0) return;
    // Conductive warming of the full lithospheric mantle root (H ~ 60-90 km; Turcotte &
    // Schubert 2014) preserves negative thermal buoyancy through deep transit, while the
    // thin upper oceanic basalt layer (~7 km) warms on the shorter slab–mantle-wedge
    // interface skin depth (~18-22 km; Syracuse et al. 2010; van Keken et al. 2011) so
    // mature slabs reach ~650-950 K and transform to eclogite (60-90%) by 100 km depth.
    constexpr double diffusivity = SilicateConductivity / (MantleDensity * SilicateHeatCapacity);
    constexpr double cooling = 0.25 * std::numbers::pi * std::numbers::pi * diffusivity * JulianYear;
    constexpr double InvBasaltDensityGravity = 1.0 / (BasaltDensity * Gravity);
    const double rootDepth = intake.thermalThicknessM;
    const double crustSpanM = (intake.basaltBasePressurePa > intake.basaltTopPressurePa)
        ? (intake.basaltBasePressurePa - intake.basaltTopPressurePa) * InvBasaltDensityGravity
        : 7'000.0;
    const double interfaceDepth = std::min(rootDepth, std::max(2.0 * crustSpanM, 20'000.0));
    const double negCoolingYears = -cooling * years;
    const bool needRootExp = intake.thermalExcessKg != 0.0
        || (interfaceDepth == rootDepth && intake.basaltKelvin != ambientKelvin);
    const double rootRetained = needRootExp ? approx::exp(negCoolingYears / (rootDepth * rootDepth)) : 1.0;
    intake.thermalExcessKg *= rootRetained;

    if (intake.basaltKelvin != ambientKelvin) {
        const double crustRetained = (interfaceDepth == rootDepth)
            ? rootRetained
            : approx::exp(negCoolingYears / (interfaceDepth * interfaceDepth));
        intake.basaltKelvin = std::lerp(ambientKelvin, intake.basaltKelvin, crustRetained);
    }
}

double rampMean(double left, double right, double onset, double width) {
    if (right <= onset) return 0.0;
    const double end = onset + width;
    if (left >= end) return 1.0;
    const double low = std::clamp(left, onset, end);
    const double high = std::clamp(right, onset, end);
    const double mean = (std::midpoint(low, high) - onset) / width;
    if (left == right) return mean;
    return ((high - low) * mean + std::max(0.0, right - end)) / (right - left);
}

double eclogiteShare(const SlabPathIntake& intake, double nearM, double farM) {
    const auto& rock = intake.material;
    if (rock.basalt <= 0.0) return 0.0;
    // Chapman et al. (2019), Fig. 1, credits/planet.md. Anchor the
    // fluid-present specific-volume transition to the cool and warm
    // neutral-density crossings, then use the model's basalt and eclogite.
    const double kelvin = intake.basaltKelvin;
    const double warm = std::clamp((kelvin - 823.15) / 100.0, 0.0, 1.0);
    const double neutral = std::lerp(2.5e9, 2.0e9, warm);
    constexpr double width = 0.8e9;
    constexpr double neutralShare = (MantleDensity - BasaltDensity)
                                  / (MantleDensity * (1.0 - BasaltDensity / ResidualDensity));
    const double onset = neutral - width * neutralShare;
    const double top = intake.basaltTopPressurePa;
    const double base = intake.basaltBasePressurePa;
    const double near = nearM * PressurePerPathMetre, far = farM * PressurePerPathMetre;
    if (base + far <= onset) return 0.0;

    // Ahrens & Schubert (1975); Austrheim (1987); Hacker et al. (2003), credits/planet.md.
    // Prograde metamorphic fluid (~0.3 wt% bulk H2O) permeates grain boundaries and
    // catalyzes full gabbro-to-eclogite conversion at 500-600 C; truly dry crust
    // requires higher temperatures (> 873 K).
    constexpr double CatalyticEclogiteWaterFraction = 0.003;
    const double wetMass = LiquidEquivalentDensity * (rock.shallowWater + rock.buriedWater);
    const double wetShare = std::min(1.0, wetMass / (BasaltDensity * rock.basalt * CatalyticEclogiteWaterFraction));
    const double wet = std::clamp((kelvin - 423.15) / 150.0, 0.0, 1.0);
    const double dry = std::clamp((kelvin - 873.15) / 200.0, 0.0, 1.0);
    const double qualified = std::lerp(dry, wet, wetShare);
    if (qualified == 0.0 || top + near >= onset + width) return qualified;

    const auto at = [&](double burial) { return rampMean(top + burial, base + burial, onset, width); };
    if (near == far) return qualified * at(near);
    // Split where a basalt-layer endpoint crosses the phase ramp. The
    // layer average is then quadratic at most within each path interval.
    std::array knots{near, far, std::clamp(onset - top, near, far), std::clamp(onset - base, near, far),
                     std::clamp(onset + width - top, near, far), std::clamp(onset + width - base, near, far)};
    // 12-op Bose-Nelson sorting network for 6 elements (avoids std::sort overhead).
    auto cmpSwap = [&](size_t i, size_t j) {
        if (knots[i] > knots[j]) std::swap(knots[i], knots[j]);
    };
    cmpSwap(1, 2); cmpSwap(4, 5);
    cmpSwap(0, 2); cmpSwap(3, 5);
    cmpSwap(0, 1); cmpSwap(3, 4); cmpSwap(2, 5);
    cmpSwap(0, 3); cmpSwap(1, 4);
    cmpSwap(2, 4); cmpSwap(1, 3);
    cmpSwap(2, 3);
    double integral = 0.0;
    for (size_t i = 1; i < knots.size(); ++i) {
        const double a = knots[i - 1], b = knots[i];
        if (a == b) continue;
        integral += (b - a) * (at(a) + 4.0 * at(std::midpoint(a, b)) + at(b)) / 6.0;
    }
    return qualified * std::clamp(integral / (far - near), 0.0, 1.0);
}

double attachedExcess(const SlabPathIntake& intake, double nearM, double farM) {
    const auto& rock = intake.material;
    const double eclogite = eclogiteShare(intake, nearM, farM);
    // Phase change reduces the displaced volume at fixed original mafic
    // mass. The ledger always carries original lithology equivalents.
    const double basaltExcess = rock.basalt * (BasaltDensity - MantleDensity + eclogite * MantleDensity
                                               * (1.0 - BasaltDensity / ResidualDensity));
    const double sedimentMass = rock.basaltSediment * BasaltDensity + rock.felsicSediment * FelsicDensity;
    const double sedimentExcess = sedimentMass * (1.0 - MantleDensity / SedimentDensity);
    const double residueExcess = rock.residue * BasaltDensity * (1.0 - MantleDensity / ResidualDensity);
    return basaltExcess + sedimentExcess + residueExcess + intake.thermalExcessKg;
}

} // namespace

double slabPathBurialM(double acceptedDistanceM) { return acceptedDistanceM * Descent; }

SlabPathMaterial slabPathInventory(const SlabPath& path) {
    SlabPathMaterial sum;
    for (const auto& parcel : path.pending) addMaterial(sum, parcel.intake.material);
    return sum;
}

SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin) {
    const bool incoming = intake.material != SlabPathMaterial{} || intake.thermalExcessKg != 0.0;
    if (!(acceptedDistanceM >= 0.0 && dtYears >= 0.0) || !std::isfinite(acceptedDistanceM) || !std::isfinite(dtYears)
        || !(ambientKelvin > 0.0) || !std::isfinite(ambientKelvin) || (incoming && acceptedDistanceM == 0.0))
        throw std::invalid_argument("invalid slab path advance");

    SlabPathAdvance result;
    const auto deliver = [&](SlabPathIntake& host, double share, double transitYears) {
        auto moved = takePortion(host, share);
        exchangeHeat(moved, transitYears, ambientKelvin);
        addMaterial(result.delivered, moved.material);
        result.deliveredExcessKg += attachedExcess(moved, ArcPathM, ArcPathM);
    };

    for (auto& parcel : path.pending) {
        const double near = parcel.nearM;
        const double far = parcel.farM;
        parcel.nearM = near + acceptedDistanceM;
        const double reached = far + acceptedDistanceM;
        if (parcel.nearM >= ArcPathM || reached > ArcPathM) {
            const double limit = std::clamp(ArcPathM - acceptedDistanceM, near, far);
            const double fraction = parcel.nearM >= ArcPathM ? 1.0 : (far - limit) / (far - near);
            if (fraction > 0.0) {
                const double elapsed = (ArcPathM - std::midpoint(limit, far)) / acceptedDistanceM;
                deliver(parcel.intake, fraction, dtYears * std::clamp(elapsed, 0.0, 1.0));
            }
        }
        parcel.farM = std::min(reached, ArcPathM);
        if (parcel.nearM < ArcPathM && dtYears > 0.0 && parcel.intake.thermalThicknessM > 0.0) {
            exchangeHeat(parcel.intake, dtYears, ambientKelvin);
        }
    }
    while (!path.pending.empty() && path.pending.front().nearM >= ArcPathM) path.pending.pop_front();

    if (incoming) {
        const double retainedM = std::min(acceptedDistanceM, ArcPathM);
        if (acceptedDistanceM > ArcPathM) {
            const double arrivalShare = (acceptedDistanceM - ArcPathM) / acceptedDistanceM;
            deliver(intake, arrivalShare, dtYears * (ArcPathM / acceptedDistanceM));
        }
        // New input is spread along the distance traversed during this
        // step. Use the midpoint residence time of the retained interval.
        exchangeHeat(intake, 0.5 * dtYears * (retainedM / acceptedDistanceM), ambientKelvin);
        appendSlabIntake(path, retainedM, intake);
    }

    path.signedAttachedKg = 0.0;
    for (const auto& parcel : path.pending)
        path.signedAttachedKg += attachedExcess(parcel.intake, parcel.nearM, parcel.farM);
    return result;
}

double advanceSlabPathStalled(SlabPath& path, double dtYears, double ambientKelvin) {
    if (!(dtYears >= 0.0) || !std::isfinite(dtYears) || !(ambientKelvin > 0.0) || !std::isfinite(ambientKelvin))
        throw std::invalid_argument("invalid stalled slab path advance");
    double attached = 0.0;
    double water = 0.0;
    for (auto& parcel : path.pending) {
        if (dtYears > 0.0 && parcel.intake.thermalThicknessM > 0.0)
            exchangeHeat(parcel.intake, dtYears, ambientKelvin);
        attached += attachedExcess(parcel.intake, parcel.nearM, parcel.farM);
        water += parcel.intake.material.shallowWater + parcel.intake.material.buriedWater;
    }
    path.signedAttachedKg = attached;
    return water;
}

SlabPathReturn retreatSlabPath(SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin) {
    if (!(distanceM > 0.0 && trenchLengthM > 0.0 && dtYears >= 0.0 && ambientKelvin > 0.0) ||
        !std::isfinite(distanceM) || !std::isfinite(trenchLengthM) || !std::isfinite(dtYears) || !std::isfinite(ambientKelvin))
        throw std::invalid_argument("invalid slab path retreat");

    SlabPathReturn result;
    for (auto& parcel : path.pending) {
        const double width = parcel.farM - parcel.nearM;
        const double returned = std::clamp(distanceM - parcel.nearM, 0.0, width);
        const bool complete = distanceM >= parcel.farM;
        if (complete || returned > 0.0) {
            const double share = complete ? 1.0 : (width > 0.0 ? returned / width : 1.0);
            const auto part = takePortion(parcel.intake, share);
            const double area = returned * trenchLengthM;
            result.areaM2 += area;
            result.lidVolumeM3 += area * part.thermalThicknessM;
            addMaterial(result.material, part.material);
        }
        parcel.nearM = std::max(0.0, parcel.nearM - distanceM);
        parcel.farM = std::max(0.0, parcel.farM - distanceM);
    }
    while (!path.pending.empty() && path.pending.back().farM <= 0.0) path.pending.pop_back();
    result.remainingWaterM3 = advanceSlabPathStalled(path, dtYears, ambientKelvin);
    return result;
}

} // namespace derivean::sim
