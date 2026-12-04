#include "tectonics/fn/SlabPath.hpp"

#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/SlabCarbonate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "tectonics/fn/SlabPathInternal.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace derivean::tectonics {
namespace {

static_assert(petrology::SlabArcDepthM == petrology::ArcDepthM);
constexpr double ArcDepthPressurePa = physics::Gravity * petrology::MantleDensity * petrology::SlabArcDepthM;

} // namespace

SlabPathMaterial slabPathInventory(const SlabPath& path) {
    SlabPathMaterial sum;
    for (const auto& parcel : path.pending) addSlabMaterial(sum, parcel.intake.material);
    return sum;
}

SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin) {
    const bool incoming = intake.material != SlabPathMaterial{} || intake.thermalExcessKg != 0.0;
    if (!(acceptedDistanceM >= 0.0 && dtYears >= 0.0) || !std::isfinite(acceptedDistanceM) || !std::isfinite(dtYears)
        || !(ambientKelvin > 0.0) || !std::isfinite(ambientKelvin) || (incoming && acceptedDistanceM == 0.0))
        throw std::invalid_argument("invalid slab path advance");

    const double descent = slabDescent(path.dipRad);
    const double arcPathM = slabArcPathM(path.dipRad);
    SlabPathAdvance result;
    double sedPressureSum = 0.0, sedKelvinSum = 0.0;
    const auto deliver = [&](SlabPathIntake& host, double share, double transitYears,
                             double oldNearM, double oldFarM) {
        auto moved = takeSlabPortion(host, share);
        evolveSlabWaterAndHeat(moved, transitYears, ambientKelvin, oldNearM, oldFarM, arcPathM, arcPathM, descent);
        const double arcTopPa = moved.basaltTopPressurePa + ArcDepthPressurePa;
        const double arcTopK = moved.basaltKelvin - 0.5 * moved.basaltTemperatureSpanK;
        if (moved.material.carbonateMol > 0.0) {
            const double waterM3 = moved.material.shallowFluidWater + moved.material.buriedFluidWater;
            if (waterM3 > 0.0) {
                // Lan et al. (2023), credits/planet.md: aqueous pore fluid contacting slab-top
                // carbonate at arc depth dissolves carbon up to P-T saturation.
                const double dissolved = std::min(
                    moved.material.carbonateMol,
                    waterM3 * physics::LiquidEquivalentDensity * petrology::slabCarbonateMolPerKgWater(arcTopPa, arcTopK));
                moved.material.carbonateMol -= dissolved;
                result.dissolvedCarbonateMol += dissolved;
            }
        }
        if (moved.material.felsicSediment > 0.0) {
            sedPressureSum += moved.material.felsicSediment * arcTopPa;
            sedKelvinSum += moved.material.felsicSediment * arcTopK;
        }
        addSlabMaterial(result.delivered, moved.material);
        result.deliveredExcessKg += attachedSlabExcess(moved, arcPathM, arcPathM, descent);
        // McKenzie (1969); Stein & Stein (1996); Syracuse et al. (2010), credits/planet.md:
        // subducted slab thermal enthalpy deficit carried by the cold lithospheric mantle root
        // (c_p / alpha * thermalExcessKg) plus subducted mafic crust below ambient mantle temperature.
        const double rootDeficitJ = std::max(0.0, moved.thermalExcessKg)
            * (petrology::SilicateHeatCapacity / petrology::LithosphereExpansion);
        const double maficVol = moved.material.basalt + moved.material.basaltSediment + moved.material.residue;
        const double crustDeficitJ = maficVol * petrology::BasaltDensity * petrology::SilicateHeatCapacity
            * std::max(0.0, ambientKelvin - moved.basaltKelvin);
        result.deliveredThermalDeficitJ += rootDeficitJ + crustDeficitJ;
    };

    for (auto& parcel : path.pending) {
        const double near = parcel.nearM;
        const double far = parcel.farM;
        parcel.nearM = near + acceptedDistanceM;
        const double reached = far + acceptedDistanceM;
        if (parcel.nearM >= arcPathM || reached > arcPathM) {
            const double limit = std::clamp(arcPathM - acceptedDistanceM, near, far);
            const double fraction = (parcel.nearM >= arcPathM || far <= near) ? 1.0 : (far - limit) / (far - near);
            if (fraction > 0.0) {
                const double elapsed = acceptedDistanceM > 0.0
                    ? (arcPathM - std::midpoint(limit, far)) / acceptedDistanceM
                    : 0.0;
                deliver(parcel.intake, fraction, dtYears * std::clamp(elapsed, 0.0, 1.0), limit, far);
            }
        }
        parcel.farM = std::min(reached, arcPathM);
        if (parcel.nearM < arcPathM && dtYears > 0.0 && parcel.intake.thermalThicknessM > 0.0) {
            const double keptFar = std::min(far, arcPathM - acceptedDistanceM);
            evolveSlabWaterAndHeat(parcel.intake, dtYears, ambientKelvin, near, keptFar, parcel.nearM, parcel.farM, descent);
        }
    }
    while (!path.pending.empty() && path.pending.front().nearM >= arcPathM) path.pending.pop_front();

    if (incoming) {
        const double retainedM = std::min(acceptedDistanceM, arcPathM);
        if (acceptedDistanceM > arcPathM) {
            const double arrivalShare = (acceptedDistanceM - arcPathM) / acceptedDistanceM;
            deliver(intake, arrivalShare, dtYears * (arcPathM / acceptedDistanceM), 0.0, 0.0);
        }
        // New input is spread along the distance traversed during this
        // step. Use the midpoint residence time of the retained interval.
        evolveSlabWaterAndHeat(intake, 0.5 * dtYears * (retainedM / acceptedDistanceM), ambientKelvin,
                               0.0, 0.0, 0.0, retainedM, descent);
        appendSlabIntake(path, retainedM, intake, arcPathM);
    }

    if (result.delivered.felsicSediment > 0.0) {
        result.arcTopPressurePa = sedPressureSum / result.delivered.felsicSediment;
        result.arcTopKelvin = sedKelvinSum / result.delivered.felsicSediment;
    }

    path.signedAttachedKg = 0.0;
    for (const auto& parcel : path.pending)
        path.signedAttachedKg += attachedSlabExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
    return result;
}

double advanceSlabPathStalled(SlabPath& path, double dtYears, double ambientKelvin) {
    if (!(dtYears >= 0.0) || !std::isfinite(dtYears) || !(ambientKelvin > 0.0) || !std::isfinite(ambientKelvin))
        throw std::invalid_argument("invalid stalled slab path advance");
    if (path.pending.empty()) {
        path.signedAttachedKg = 0.0;
        return 0.0;
    }
    const double descent = slabDescent(path.dipRad);
    bool anyChanged = (path.signedAttachedKg == 0.0);
    double water = 0.0;
    for (auto& parcel : path.pending) {
        if (dtYears > 0.0 && parcel.intake.thermalThicknessM > 0.0) {
            if (evolveSlabWaterAndHeat(parcel.intake, dtYears, ambientKelvin,
                                       parcel.nearM, parcel.farM, parcel.nearM, parcel.farM, descent))
                anyChanged = true;
        }
        const auto& m = parcel.intake.material;
        water += m.shallowWater + m.buriedWater + m.shallowFluidWater + m.buriedFluidWater;
    }
    if (anyChanged) {
        double attached = 0.0;
        for (const auto& parcel : path.pending)
            attached += attachedSlabExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
        path.signedAttachedKg = attached;
    }
    return water;
}

SlabPathReturn retreatSlabPath(SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin) {
    if (!(distanceM > 0.0 && trenchLengthM > 0.0 && dtYears >= 0.0 && ambientKelvin > 0.0) ||
        !std::isfinite(distanceM) || !std::isfinite(trenchLengthM) || !std::isfinite(dtYears) || !std::isfinite(ambientKelvin))
        throw std::invalid_argument("invalid slab path retreat");

    const double descent = slabDescent(path.dipRad);
    SlabPathReturn result;
    for (auto& parcel : path.pending) {
        const double oldNear = parcel.nearM;
        const double oldFar = parcel.farM;
        const double width = oldFar - oldNear;
        const double returned = std::clamp(distanceM - oldNear, 0.0, width);
        const bool complete = distanceM >= oldFar;
        if (complete || returned > 0.0) {
            const double share = complete ? 1.0 : (width > 0.0 ? returned / width : 1.0);
            const auto part = takeSlabPortion(parcel.intake, share);
            const double area = returned * trenchLengthM;
            result.areaM2 += area;
            result.lidVolumeM3 += area * part.thermalThicknessM;
            addSlabMaterial(result.material, part.material);
        }
        parcel.nearM = std::max(0.0, oldNear - distanceM);
        parcel.farM = std::max(0.0, oldFar - distanceM);
        if (parcel.farM > 0.0 && dtYears > 0.0 && parcel.intake.thermalThicknessM > 0.0) {
            const double keptOldNear = std::max(oldNear, distanceM);
            evolveSlabWaterAndHeat(parcel.intake, dtYears, ambientKelvin,
                                   keptOldNear, oldFar, parcel.nearM, parcel.farM, descent);
        }
    }
    while (!path.pending.empty() && path.pending.back().farM <= 0.0) path.pending.pop_back();
    double water = 0.0;
    double attached = 0.0;
    for (const auto& parcel : path.pending) {
        const auto& m = parcel.intake.material;
        water += m.shallowWater + m.buriedWater + m.shallowFluidWater + m.buriedFluidWater;
        attached += attachedSlabExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
    }
    path.signedAttachedKg = attached;
    result.remainingWaterM3 = water;
    return result;
}

} // namespace derivean::tectonics
