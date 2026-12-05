#include "tectonics/fn/SlabPathInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/SlabDehydration.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {
namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

auto materialPresence(const SlabPathMaterial& material) {
    return std::array{material.basalt > 0.0, material.basaltSediment > 0.0, material.felsicSediment > 0.0,
                      material.residue > 0.0, material.shallowWater > 0.0, material.buriedWater > 0.0,
                      material.carbonateMol > 0.0};
}

bool compatibleHydration(const SlabPathIntake& a, const SlabPathIntake& b) {
    if (a.shallowBasaltShare < 0.0 || b.shallowBasaltShare < 0.0)
        return a.shallowBasaltShare == b.shallowBasaltShare;
    return (a.shallowBasaltShare == 1.0) == (b.shallowBasaltShare == 1.0);
}

constexpr double SlabDiffusivity = petrology::SilicateConductivity / (petrology::MantleDensity * petrology::SilicateHeatCapacity);
constexpr double SlabConductiveCooling = 0.25 * std::numbers::pi * std::numbers::pi * SlabDiffusivity * astronomy::JulianYear;
constexpr double InvBasaltDensityGravity = 1.0 / (petrology::BasaltDensity * physics::Gravity);
constexpr double MaxHydratedCrustM = petrology::CrustHydrationDepthM + petrology::BendFaultHydrationDepthM;

double slabCrustInterfaceDepthM(const SlabPathIntake& intake) {
    const double crustSpanM = (intake.basaltBasePressurePa > intake.basaltTopPressurePa)
        ? (intake.basaltBasePressurePa - intake.basaltTopPressurePa) * InvBasaltDensityGravity
        : MaxHydratedCrustM;
    const double hydratedSpanM = std::min(crustSpanM, MaxHydratedCrustM);
    return std::min(intake.thermalThicknessM, std::max(2.0 * hydratedSpanM, 2.0 * petrology::CrustHydrationDepthM));
}

} // namespace

void addSlabMaterial(SlabPathMaterial& sum, const SlabPathMaterial& addition) {
    sum.basalt += addition.basalt;
    sum.basaltSediment += addition.basaltSediment;
    sum.felsicSediment += addition.felsicSediment;
    sum.residue += addition.residue;
    sum.shallowWater += addition.shallowWater;
    sum.buriedWater += addition.buriedWater;
    sum.shallowFluidWater += addition.shallowFluidWater;
    sum.buriedFluidWater += addition.buriedFluidWater;
    sum.carbonateMol += addition.carbonateMol;
}

void appendSlabIntake(SlabPath& path, double lengthM, const SlabPathIntake& intake, double arcPathM) {
    const double maxSpanM = arcPathM / 24.0;
    if (path.pending.empty() || path.pending.back().nearM != lengthM || path.pending.back().farM > maxSpanM ||
        materialPresence(path.pending.back().intake.material) != materialPresence(intake.material) ||
        !compatibleHydration(path.pending.back().intake, intake)) {
        path.pending.push_back({0.0, lengthM, intake});
        return;
    }

    auto& rear = path.pending.back();
    auto& merged = rear.intake;
    const double lengthShare = lengthM / rear.farM;
    const double basalt = merged.material.basalt + intake.material.basalt;
    const double basaltShare = basalt > 0.0 ? intake.material.basalt / basalt : lengthShare;
    merged.basaltTopPressurePa = flerp(merged.basaltTopPressurePa, intake.basaltTopPressurePa, basaltShare);
    merged.basaltBasePressurePa = flerp(merged.basaltBasePressurePa, intake.basaltBasePressurePa, basaltShare);
    merged.basaltKelvin = flerp(merged.basaltKelvin, intake.basaltKelvin, basaltShare);
    merged.basaltTemperatureSpanK = flerp(merged.basaltTemperatureSpanK, intake.basaltTemperatureSpanK, basaltShare);
    if (merged.shallowBasaltShare >= 0.0)
        merged.shallowBasaltShare = flerp(merged.shallowBasaltShare, intake.shallowBasaltShare, basaltShare);
    merged.thermalThicknessM = flerp(merged.thermalThicknessM, intake.thermalThicknessM, lengthShare);
    merged.thermalExcessKg += intake.thermalExcessKg;
    addSlabMaterial(merged.material, intake.material);
    rear.nearM = 0.0;
}

SlabPathIntake takeSlabPortion(SlabPathIntake& intake, double share) {
    const auto take = [share](double& stock) {
        const double portion = stock * share;
        stock -= portion;
        return portion;
    };
    SlabPathIntake result = intake;
    auto& rock = intake.material;
    result.material = {take(rock.basalt), take(rock.basaltSediment), take(rock.felsicSediment),
                       take(rock.residue), take(rock.shallowWater), take(rock.buriedWater),
                       take(rock.shallowFluidWater), take(rock.buriedFluidWater), take(rock.carbonateMol)};
    result.thermalExcessKg = take(intake.thermalExcessKg);
    return result;
}

bool evolveSlabWaterAndHeat(SlabPathIntake& intake, double years, double ambientKelvin,
                            double oldNearM, double oldFarM, double newNearM, double newFarM,
                            double descent) {
    if (years <= 0.0 || intake.thermalThicknessM <= 0.0) return false;
    const bool moved = (oldNearM != newNearM || oldFarM != newFarM);
    const bool thermalAtEq = std::abs(intake.basaltKelvin - ambientKelvin) <= 1.0e-6
        && intake.basaltTemperatureSpanK == 0.0;
    if (!moved && thermalAtEq && intake.thermalExcessKg == 0.0) return false;

    bool needDehydrate = false;
    if (intake.shallowBasaltShare >= 0.0 && intake.material.basalt > 0.0
        && (intake.material.shallowWater > 0.0 || intake.material.buriedWater > 0.0)) {
        constexpr double WaterToBasaltVolumeRatio = petrology::BasaltDensity / physics::LiquidEquivalentDensity;
        const double upper = std::clamp(intake.shallowBasaltShare, 0.0, 1.0);
        if (upper == 1.0) {
            const double minRet = petrology::AnhydrousEclogiteWaterFraction
                * (intake.material.basalt * WaterToBasaltVolumeRatio);
            needDehydrate = (intake.material.shallowWater + intake.material.buriedWater) > minRet;
        } else {
            constexpr double MaxBuriedHydratedRatio = petrology::BendFaultHydrationDepthM / petrology::CrustHydrationDepthM;
            const double buriedEnd = upper > 0.0 ? std::min(1.0, upper * (1.0 + MaxBuriedHydratedRatio)) : 1.0;
            const double minSh = petrology::AnhydrousEclogiteWaterFraction
                * ((intake.material.basalt * upper) * WaterToBasaltVolumeRatio);
            const double minBu = petrology::AnhydrousEclogiteWaterFraction
                * ((intake.material.basalt * (buriedEnd - upper)) * WaterToBasaltVolumeRatio);
            needDehydrate = (intake.material.shallowWater > minSh) || (intake.material.buriedWater > minBu);
        }
    }
    if (!needDehydrate && thermalAtEq && intake.thermalExcessKg == 0.0) return false;

    const double rootDepth = intake.thermalThicknessM;
    const double interfaceDepth = slabCrustInterfaceDepthM(intake);
    const double negCoolingYears = -SlabConductiveCooling * years;
    const double crustExponent = negCoolingYears / (interfaceDepth * interfaceDepth);
    const bool needRootExp = intake.thermalExcessKg != 0.0
        || (interfaceDepth == rootDepth && (!thermalAtEq || needDehydrate));
    const double rootRetained = needRootExp ? core::approx::exp(negCoolingYears / (rootDepth * rootDepth)) : 1.0;
    const double crustRetained = (!thermalAtEq || needDehydrate)
        ? ((interfaceDepth == rootDepth) ? rootRetained : core::approx::exp(crustExponent))
        : 1.0;

    if (needDehydrate) {
        const double coordScale = (descent == petrology::SlabDescent) ? 1.0 : (descent / petrology::SlabDescent);
        petrology::SlabMaficHost host{
            intake.material.basalt, intake.shallowBasaltShare,
            intake.basaltTopPressurePa, intake.basaltBasePressurePa,
            intake.material.shallowWater, intake.material.buriedWater,
            intake.material.shallowFluidWater, intake.material.buriedFluidWater};
        petrology::dehydrateSlabMafic(host, {oldNearM * coordScale, oldFarM * coordScale,
                                             newNearM * coordScale, newFarM * coordScale,
                                             intake.basaltKelvin, intake.basaltTemperatureSpanK,
                                             ambientKelvin, crustExponent, crustRetained});
        intake.material.shallowWater = host.shallowWaterM3;
        intake.material.buriedWater = host.buriedWaterM3;
        intake.material.shallowFluidWater = host.shallowFluidWaterM3;
        intake.material.buriedFluidWater = host.buriedFluidWaterM3;
    }

    if (intake.thermalExcessKg != 0.0) {
        intake.thermalExcessKg *= rootRetained;
        if (std::abs(intake.thermalExcessKg) < 1.0e-12) intake.thermalExcessKg = 0.0;
    }

    if (!thermalAtEq) {
        intake.basaltKelvin = flerp(ambientKelvin, intake.basaltKelvin, crustRetained);
        intake.basaltTemperatureSpanK *= crustRetained;
        if (std::abs(intake.basaltKelvin - ambientKelvin) <= 1.0e-6) intake.basaltKelvin = ambientKelvin;
        if (intake.basaltTemperatureSpanK <= 1.0e-6) intake.basaltTemperatureSpanK = 0.0;
    }
    return true;
}

double projectedStalledBasaltKelvin(const SlabPathIntake& intake, double years, double ambientKelvin) {
    if (!(years > 0.0) || !(intake.thermalThicknessM > 0.0)) return intake.basaltKelvin;
    if (std::abs(intake.basaltKelvin - ambientKelvin) <= 1.0e-6) return ambientKelvin;
    const double interfaceDepth = slabCrustInterfaceDepthM(intake);
    const double retained = core::approx::exp((-SlabConductiveCooling * years) / (interfaceDepth * interfaceDepth));
    return flerp(ambientKelvin, intake.basaltKelvin, retained);
}

} // namespace derivean::tectonics
