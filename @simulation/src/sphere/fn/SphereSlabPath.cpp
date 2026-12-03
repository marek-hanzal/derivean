// Shallow slab parcel advection, dynamic dip/rollback kinematics, conductive heating, P-T MORB dehydration,
// carbonate dissolution, eclogite phase buoyancy, hinge bending, and buoyant exhumation share one owner (576 lines).
#include "sphere/fn/SphereSlabPath.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/SlabCarbonate.hpp"
#include "petrology/fn/SlabDehydration.hpp"
#include "rheology/fn/LidStrength.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace derivean::sim {
namespace {

static_assert(petrology::SlabArcDepthM == petrology::ArcDepthM);
constexpr double ArcDepthPressurePa = physics::Gravity * mantle::MantleDensity * petrology::SlabArcDepthM;

double clampDipRad(double dipRad) {
    if (!std::isfinite(dipRad)) return petrology::SlabDefaultDipRad;
    return std::clamp(dipRad, petrology::SlabMinDipRad, petrology::SlabMaxDipRad);
}

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

void addMaterial(tectonics::SlabPathMaterial& sum, const tectonics::SlabPathMaterial& addition) {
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

auto materialPresence(const tectonics::SlabPathMaterial& material) {
    // Passive liberated pore fluid sums linearly without affecting prograde dehydration,
    // so do not split coalescing when rear parcels begin liberating fluid.
    return std::array{material.basalt > 0.0, material.basaltSediment > 0.0, material.felsicSediment > 0.0,
                      material.residue > 0.0, material.shallowWater > 0.0, material.buriedWater > 0.0,
                      material.carbonateMol > 0.0};
}

bool compatibleHydration(const tectonics::SlabPathIntake& a, const tectonics::SlabPathIntake& b) {
    if (a.shallowBasaltShare < 0.0 || b.shallowBasaltShare < 0.0)
        return a.shallowBasaltShare == b.shallowBasaltShare;
    return (a.shallowBasaltShare == 1.0) == (b.shallowBasaltShare == 1.0);
}

void appendSlabIntake(tectonics::SlabPath& path, double lengthM, const tectonics::SlabPathIntake& intake, double arcPathM) {
    // Coalesce contiguous intervals up to arcPathM/24 (~0.135 GPa vertical burial,
    // finer than Hacker 0.5 GPa and Chapman 0.8 GPa transitions) while keeping fronts sharp.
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
    addMaterial(merged.material, intake.material);
    rear.nearM = 0.0;
}

tectonics::SlabPathIntake takePortion(tectonics::SlabPathIntake& intake, double share) {
    const auto take = [share](double& stock) {
        const double portion = stock * share;
        stock -= portion;
        return portion;
    };
    tectonics::SlabPathIntake result = intake;
    auto& rock = intake.material;
    result.material = {take(rock.basalt), take(rock.basaltSediment), take(rock.felsicSediment),
                       take(rock.residue), take(rock.shallowWater), take(rock.buriedWater),
                       take(rock.shallowFluidWater), take(rock.buriedFluidWater), take(rock.carbonateMol)};
    result.thermalExcessKg = take(intake.thermalExcessKg);
    return result;
}

bool evolveSlabWaterAndHeat(tectonics::SlabPathIntake& intake, double years, double ambientKelvin,
                            double oldNearM, double oldFarM, double newNearM, double newFarM,
                            double descent) {
    if (years <= 0.0 || intake.thermalThicknessM <= 0.0) return false;
    const bool moved = (oldNearM != newNearM || oldFarM != newFarM);
    const bool thermalAtEq = std::abs(intake.basaltKelvin - ambientKelvin) <= 1.0e-6
        && intake.basaltTemperatureSpanK == 0.0;
    if (!moved && thermalAtEq && intake.thermalExcessKg == 0.0) return false;

    // Conductive warming of the full lithospheric mantle root (H ~ 60-90 km; Turcotte &
    // Schubert 2014) preserves negative thermal buoyancy through deep transit, while the
    // upper hydrated oceanic basalt layer (<= 7 km: 2 km dikes + 5 km bend-fault gabbro;
    // Ranero et al. 2003; van Keken et al. 2011) warms across the slab-wedge thermal
    // interface skin depth L = 2 * H_hyd <= 14 km (matching Syracuse et al. 2010 D80
    // slab-top temperatures of ~650-950 C at 100 km depth without inflating tau on thick
    // 25-40 km Archean basalt plateaus).
    constexpr double diffusivity = mantle::SilicateConductivity / (mantle::MantleDensity * mantle::SilicateHeatCapacity);
    constexpr double cooling = 0.25 * std::numbers::pi * std::numbers::pi * diffusivity * astronomy::JulianYear;
    constexpr double InvBasaltDensityGravity = 1.0 / (petrology::BasaltDensity * physics::Gravity);
    constexpr double MaxHydratedCrustM = petrology::CrustHydrationDepthM + petrology::BendFaultHydrationDepthM;
    const double rootDepth = intake.thermalThicknessM;
    const double crustSpanM = (intake.basaltBasePressurePa > intake.basaltTopPressurePa)
        ? (intake.basaltBasePressurePa - intake.basaltTopPressurePa) * InvBasaltDensityGravity
        : MaxHydratedCrustM;
    const double hydratedSpanM = std::min(crustSpanM, MaxHydratedCrustM);
    const double interfaceDepth = std::min(rootDepth, std::max(2.0 * hydratedSpanM, 2.0 * petrology::CrustHydrationDepthM));
    const double negCoolingYears = -cooling * years;
    const double crustExponent = negCoolingYears / (interfaceDepth * interfaceDepth);
    const bool needDehydrate = intake.shallowBasaltShare >= 0.0 && intake.material.basalt > 0.0
        && (intake.material.shallowWater > 0.0 || intake.material.buriedWater > 0.0);
    const bool needRootExp = intake.thermalExcessKg != 0.0
        || (interfaceDepth == rootDepth && (!thermalAtEq || needDehydrate));
    const double rootRetained = needRootExp ? core::approx::exp(negCoolingYears / (rootDepth * rootDepth)) : 1.0;
    const double crustRetained = (!thermalAtEq || needDehydrate)
        ? ((interfaceDepth == rootDepth) ? rootRetained : core::approx::exp(crustExponent))
        : 1.0;

    if (needDehydrate) {
        // Project down-dip path coordinates to vertical burial-equivalent coordinates
        // (s * sin(dip) / SlabDescent) so SlabDehydration evaluates exact lithostatic P(z).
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

inline double rampMeanFast(double left, double right, double onset, double end, double invWidth, double invSpan) {
    if (right <= onset) return 0.0;
    if (left >= end) return 1.0;
    const double low = std::clamp(left, onset, end);
    const double high = std::clamp(right, onset, end);
    const double mean = (0.5 * (low + high) - onset) * invWidth;
    if (invSpan == 0.0) return mean;
    return ((high - low) * mean + std::max(0.0, right - end)) * invSpan;
}

double eclogiteShare(const tectonics::SlabPathIntake& intake, double nearM, double farM, double descent) {
    const auto& rock = intake.material;
    if (rock.basalt <= 0.0) return 0.0;
    // Chapman et al. (2019), Fig. 1, credits/planet.md. Anchor the
    // fluid-present specific-volume transition to the cool and warm
    // neutral-density crossings, then use the model's basalt and eclogite.
    const double kelvin = intake.basaltKelvin;
    const double warm = std::clamp((kelvin - 823.15) * 0.01, 0.0, 1.0);
    const double neutral = flerp(2.5e9, 2.0e9, warm);
    constexpr double Width = 0.8e9;
    constexpr double InvWidth = 1.0 / Width;
    constexpr double NeutralShare = (mantle::MantleDensity - petrology::BasaltDensity)
                                  / (mantle::MantleDensity * (1.0 - petrology::BasaltDensity / petrology::ResidualDensity));
    const double onset = neutral - Width * NeutralShare;
    const double end = onset + Width;
    const double top = intake.basaltTopPressurePa;
    const double base = intake.basaltBasePressurePa;
    const double pressurePerPathMetre = physics::Gravity * mantle::MantleDensity * descent;
    const double near = nearM * pressurePerPathMetre, far = farM * pressurePerPathMetre;
    if (base + far <= onset) return 0.0;

    // Ahrens & Schubert (1975); Austrheim (1987); Rubie (1990); Hacker et al. (2003), credits/planet.md.
    // Prograde metamorphic fluid (~0.15 wt% bulk H2O, unified via EclogiteCatalyticWaterFraction
    // in MaficReaction.hpp) permeates grain boundaries and catalyzes gabbro-to-eclogite conversion;
    // truly dry crust requires higher temperatures (> 873 K).
    const double wetMass = physics::LiquidEquivalentDensity
        * (rock.shallowWater + rock.buriedWater + rock.shallowFluidWater + rock.buriedFluidWater);
    const double threshold = petrology::BasaltDensity * rock.basalt * petrology::EclogiteCatalyticWaterFraction;
    double qualified;
    if (wetMass <= 0.0) {
        qualified = std::clamp((kelvin - 873.15) * 0.005, 0.0, 1.0);
    } else if (wetMass >= threshold) {
        qualified = std::clamp((kelvin - 423.15) * (1.0 / 150.0), 0.0, 1.0);
    } else {
        const double wetShare = wetMass / threshold;
        const double wet = std::clamp((kelvin - 423.15) * (1.0 / 150.0), 0.0, 1.0);
        const double dry = std::clamp((kelvin - 873.15) * 0.005, 0.0, 1.0);
        qualified = flerp(dry, wet, wetShare);
    }
    if (qualified == 0.0 || top + near >= end) return qualified;

    const double invSpan = base > top ? 1.0 / (base - top) : 0.0;
    const auto at = [&](double burial) { return rampMeanFast(top + burial, base + burial, onset, end, InvWidth, invSpan); };
    if (near == far) return qualified * at(near);
    // Split where a basalt-layer endpoint crosses the phase ramp. The
    // layer average is then quadratic at most within each path interval.
    std::array knots{near, far, std::clamp(onset - top, near, far), std::clamp(onset - base, near, far),
                     std::clamp(end - top, near, far), std::clamp(end - base, near, far)};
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
    double fa = at(knots[0]);
    for (size_t i = 1; i < knots.size(); ++i) {
        const double a = knots[i - 1], b = knots[i];
        if (a == b) continue;
        const double fb = at(b);
        integral += (b - a) * (fa + 4.0 * at(0.5 * (a + b)) + fb);
        fa = fb;
    }
    return qualified * std::clamp(integral / (6.0 * (far - near)), 0.0, 1.0);
}

double attachedExcess(const tectonics::SlabPathIntake& intake, double nearM, double farM, double descent) {
    const auto& rock = intake.material;
    const double eclogite = eclogiteShare(intake, nearM, farM, descent);
    // Phase change reduces the displaced volume at fixed original mafic
    // mass. The ledger always carries original lithology equivalents.
    const double basaltExcess = rock.basalt * (petrology::BasaltDensity - mantle::MantleDensity + eclogite * mantle::MantleDensity
                                               * (1.0 - petrology::BasaltDensity / petrology::ResidualDensity));
    const double sedimentMass = rock.basaltSediment * petrology::BasaltDensity + rock.felsicSediment * petrology::FelsicDensity;
    const double sedimentExcess = sedimentMass * (1.0 - mantle::MantleDensity / petrology::SedimentDensity);
    const double residueExcess = rock.residue * petrology::BasaltDensity * (1.0 - mantle::MantleDensity / petrology::ResidualDensity);
    return basaltExcess + sedimentExcess + residueExcess + intake.thermalExcessKg;
}

} // namespace

double slabDescent(double dipRad) {
    if (dipRad == petrology::SlabDefaultDipRad) return petrology::SlabDescent;
    return core::exact::sin(clampDipRad(dipRad));
}

double slabArcOffsetM(double dipRad) {
    if (dipRad == petrology::SlabDefaultDipRad) return petrology::SlabArcOffsetM;
    return petrology::SlabArcDepthM / core::exact::tan(clampDipRad(dipRad));
}

double slabArcPathM(double dipRad) {
    if (dipRad == petrology::SlabDefaultDipRad) return petrology::SlabArcPathM;
    return petrology::SlabArcDepthM / core::exact::sin(clampDipRad(dipRad));
}

double slabBendRadiusM(double dipRad) {
    const double d = clampDipRad(dipRad);
    return petrology::SlabArcDepthM / (1.0 - core::exact::cos(d));
}

double slabPathBurialM(double acceptedDistanceM, double dipRad) {
    return acceptedDistanceM * slabDescent(dipRad);
}

double slabPathDistanceM(double burialM, double dipRad) {
    return burialM / slabDescent(dipRad);
}

SlabDynamics computeSlabDynamics(const SlabDynamicsInput& input) {
    if (!(input.donorLidM > 0.0) || !std::isfinite(input.donorLidM)) return {};
    const double viscRatio = std::isfinite(input.mantleViscRatio)
        ? std::max(1.0e-6, input.mantleViscRatio)
        : 1.0;
    const double etaUm = mantle::UpperMantleRefViscosity * viscRatio;
    const double etaBulk = mantle::BulkMantleRefViscosity * viscRatio;
    // Upper-mantle negative slab buoyancy per trench metre (Dziewonski & Anderson 1981
    // 660 km upper mantle; Cloos 1993; Schellart et al. 2007, 2008) minus flexural bending
    // resistance (Lallemand et al. 2008; Buffett & Rowley 2006).
    const double buoyForceNPerM = (input.donorExcessKgM2 > 0.0 && std::isfinite(input.donorExcessKgM2))
        ? physics::Gravity * input.donorExcessKgM2 * mantle::MantleUpperLayerDepthM
        : 0.0;
    const double bendForceNPerM = slabBendingForceNPerM(input.donorIntactTeM, input.donorLidM);
    const double netSinkForceNPerM = std::max(0.0, buoyForceNPerM - bendForceNPerM);

    // 2D Stokes upper-mantle sinking speed v_z = F_net / (4 pi eta_um) and 660-km anchored
    // trench-retreat speed v_rb,free = F_net / (4 pi sqrt(eta_um eta_bulk)) (Schellart et al.
    // 2007, 2008; Funiciello et al. 2008 Eqs. 4-6; Turcotte & Schubert 2014).
    const double verticalSinkMPerYr = (netSinkForceNPerM * astronomy::JulianYear) / (4.0 * std::numbers::pi * etaUm);
    const double etaRollback = std::sqrt(etaUm * etaBulk);
    const double freeRollbackMPerYr = (netSinkForceNPerM * astronomy::JulianYear) / (4.0 * std::numbers::pi * etaRollback);

    // Mobile-lid plate-speed reference scale v_ref = ReferenceMantleSpeedMPerYear / eta_ratio^(2/3)
    // (Zahirovic et al. 2015; Foley & Bercovici 2014 §3.1).
    const double refSpeedMPerYr = mantle::ReferenceMantleSpeedMPerYear / core::exact::cbrt(viscRatio * viscRatio);
    const double overAdvance = std::isfinite(input.overridingTrenchwardMPerYr)
        ? input.overridingTrenchwardMPerYr : 0.0;
    const double convSpeed = (std::isfinite(input.convergenceMPerYr) && input.convergenceMPerYr > 0.0)
        ? input.convergenceMPerYr : 0.0;

    // Upper-plate absolute motion relative to the mantle frame (Lallemand, Heuret & Boutelier
    // 2005 §4.1; Heuret & Lallemand 2005 Fig. 4): trenchward advance (>0) flattens slab dip and
    // opposes rollback; landward retreat (<0) steepens dip and facilitates trench retreat.
    const double horizSpeedMPerYr = std::max(0.5 * refSpeedMPerYr,
                                             std::max(refSpeedMPerYr, convSpeed) + overAdvance);
    const double dipRad = std::clamp(core::exact::atan2(verticalSinkMPerYr, horizSpeedMPerYr),
                                     petrology::SlabMinDipRad, petrology::SlabMaxDipRad);
    const double rollbackSpeedMPerYr = freeRollbackMPerYr > 0.0
        ? std::clamp(freeRollbackMPerYr - overAdvance, 0.0, 2.0 * freeRollbackMPerYr)
        : 0.0;
    const double rollbackPropensity = refSpeedMPerYr > 0.0
        ? std::clamp(rollbackSpeedMPerYr / refSpeedMPerYr, 0.0, 1.0)
        : 0.0;
    return {dipRad, rollbackSpeedMPerYr, rollbackPropensity,
            slabArcOffsetM(dipRad), slabArcPathM(dipRad)};
}

double slabTrenchSuctionNPerM(double netSlabPullNPerM, double dipRad, double rollbackPropensity) {
    if (!(netSlabPullNPerM > 0.0) || !(rollbackPropensity > 0.0) ||
        !std::isfinite(netSlabPullNPerM) || !std::isfinite(rollbackPropensity)) {
        return 0.0;
    }
    const double cappedPull = std::min(netSlabPullNPerM, MaxNetSlabPullNPerM);
    const double prop = std::clamp(rollbackPropensity, 0.0, 1.0);
    // Seaward trench-suction traction on the overriding plate margin (Conrad & Lithgow-Bertelloni
    // 2004 §3-4; Schellart et al. 2007; Lallemand et al. 2005), bounded by MaxTrenchSuctionShare.
    return MaxTrenchSuctionShare * prop * slabDescent(dipRad) * cappedPull;
}

tectonics::SlabPathMaterial slabPathInventory(const tectonics::SlabPath& path) {
    tectonics::SlabPathMaterial sum;
    for (const auto& parcel : path.pending) addMaterial(sum, parcel.intake.material);
    return sum;
}

SlabPathAdvance advanceSlabPath(tectonics::SlabPath& path, double acceptedDistanceM, tectonics::SlabPathIntake intake,
                                double dtYears, double ambientKelvin) {
    const bool incoming = intake.material != tectonics::SlabPathMaterial{} || intake.thermalExcessKg != 0.0;
    if (!(acceptedDistanceM >= 0.0 && dtYears >= 0.0) || !std::isfinite(acceptedDistanceM) || !std::isfinite(dtYears)
        || !(ambientKelvin > 0.0) || !std::isfinite(ambientKelvin) || (incoming && acceptedDistanceM == 0.0))
        throw std::invalid_argument("invalid slab path advance");

    const double descent = slabDescent(path.dipRad);
    const double arcPathM = slabArcPathM(path.dipRad);
    SlabPathAdvance result;
    double sedPressureSum = 0.0, sedKelvinSum = 0.0;
    const auto deliver = [&](tectonics::SlabPathIntake& host, double share, double transitYears,
                             double oldNearM, double oldFarM) {
        auto moved = takePortion(host, share);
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
        addMaterial(result.delivered, moved.material);
        result.deliveredExcessKg += attachedExcess(moved, arcPathM, arcPathM, descent);
        // McKenzie (1969); Stein & Stein (1996); Syracuse et al. (2010), credits/planet.md:
        // subducted slab thermal enthalpy deficit carried by the cold lithospheric mantle root
        // (c_p / alpha * thermalExcessKg) plus subducted mafic crust below ambient mantle temperature.
        const double rootDeficitJ = std::max(0.0, moved.thermalExcessKg)
            * (mantle::SilicateHeatCapacity / petrology::LithosphereExpansion);
        const double maficVol = moved.material.basalt + moved.material.basaltSediment + moved.material.residue;
        const double crustDeficitJ = maficVol * petrology::BasaltDensity * mantle::SilicateHeatCapacity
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
        path.signedAttachedKg += attachedExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
    return result;
}

double advanceSlabPathStalled(tectonics::SlabPath& path, double dtYears, double ambientKelvin) {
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
            attached += attachedExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
        path.signedAttachedKg = attached;
    }
    return water;
}

SlabPathReturn retreatSlabPath(tectonics::SlabPath& path, double distanceM, double trenchLengthM,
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
            const auto part = takePortion(parcel.intake, share);
            const double area = returned * trenchLengthM;
            result.areaM2 += area;
            result.lidVolumeM3 += area * part.thermalThicknessM;
            addMaterial(result.material, part.material);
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
        attached += attachedExcess(parcel.intake, parcel.nearM, parcel.farM, descent);
    }
    path.signedAttachedKg = attached;
    result.remainingWaterM3 = water;
    return result;
}

double slabBendingForceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad) {
    const double te = std::max(0.0, intactElasticThicknessM);
    const double h = std::max(0.0, donorLidM);
    if (!(te > 0.0) || !(h > 0.0)) return 0.0;
    constexpr double BaseRadius = slabBendRadiusM();
    const double r = (dipRad > 0.0) ? slabBendRadiusM(dipRad) : BaseRadius;
    // Elastic-plastic bending yield thickness T_e,bend (Lallemand et al. 2008 Eqs. 3-5;
    // Buffett & Rowley 2006; Turcotte & Schubert 2014 §3.18): equate elastic bending moment
    // M_e = E T_e,bend^3 / (12 (1 - nu^2) R_bend) to the force-balanced Byerlee-Anderson plastic
    // hinge moment M_p = (1/4) sigma_y_mean H^2 with hydrostatic pore pressure (Brace & Kohlstedt 1980).
    static const double baseBendRatio = [] {
        const double muHyd = petrology::ByerleeHighFriction * (1.0 - physics::SeawaterDensity / mantle::MantleDensity);
        const double sinPhi = petrology::ByerleeHighFriction / std::sqrt(1.0 + petrology::ByerleeHighFriction * petrology::ByerleeHighFriction);
        const double extRatio = (1.0 - sinPhi) / (1.0 + sinPhi);
        const double coupleFactor = (2.0 * extRatio) / (1.0 + extRatio);
        const double muCouple = coupleFactor * muHyd;
        const double oneMinusNu2 = 1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio;
        return core::exact::cbrt((3.0 * oneMinusNu2 * BaseRadius * muCouple * mantle::MantleDensity * physics::Gravity)
                           / (2.0 * petrology::LithosphereYoungsModulusPa));
    }();
    const double bendRatio = (dipRad > 0.0) ? baseBendRatio * core::exact::cbrt(r / BaseRadius) : baseBendRatio;
    const double bendTe = std::min(te, bendRatio * h);
    if (!(bendTe > 0.0)) return 0.0;
    const double rigidity = petrology::LithosphereYoungsModulusPa * (bendTe * bendTe * bendTe)
        / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));
    return 0.5 * rigidity / (r * r);
}

double slabHingeResistanceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad) {
    // Megathrust shear contact spans down-dip width min(H_lid, ArcDecouplingDepthM) / sin(dip)
    // (Wada & Wang 2009 §4.1 70 km decoupling depth; Gao & Wang 2014 15 MPa megathrust stress).
    const double descent = (dipRad > 0.0) ? slabDescent(dipRad) : petrology::SlabDescent;
    const double contactWidthM = std::min(std::max(0.0, donorLidM), petrology::ArcDecouplingDepthM) / descent;
    return std::max(slabBendingForceNPerM(intactElasticThicknessM, donorLidM, dipRad),
                    rheology::MegathrustShearStressPa * contactWidthM);
}

double activeSlabPullThresholdKgPerM(double intactElasticThicknessM, double donorLidM, double dipRad) {
    const double descent = (dipRad > 0.0) ? slabDescent(dipRad) : petrology::SlabDescent;
    const double hinge = slabHingeResistanceNPerM(intactElasticThicknessM, donorLidM, dipRad);
    // Down-dip gravitational force at the trench hinge is (pullKg / L) * g * sin(dip);
    // a slab becomes self-sustaining once pull overcomes the weakened megathrust hinge
    // MinFaultFriction * hinge (Conrad & Hager 1999; Lallemand et al. 2008; Gao & Wang 2014).
    return hinge > 0.0 ? (petrology::MinFaultFriction * hinge) / (physics::Gravity * descent) : 0.0;
}

double outerRiseFlexuralHalfWaveM(double intactElasticThicknessM) {
    const double te = std::max(0.0, intactElasticThicknessM);
    if (!(te > 0.0)) return 0.0;
    const double rigidity = petrology::LithosphereYoungsModulusPa * (te * te * te)
        / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));
    const double restoring = (mantle::MantleDensity - physics::SeawaterDensity) * physics::Gravity;
    return std::numbers::pi * std::sqrt(std::sqrt((4.0 * rigidity) / restoring));
}

} // namespace derivean::sim
