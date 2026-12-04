#include "tectonics/fn/SlabPath.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/fn/LidStrength.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {
namespace {

double clampDipRad(double dipRad) {
    if (!std::isfinite(dipRad)) return petrology::SlabDefaultDipRad;
    return std::clamp(dipRad, petrology::SlabMinDipRad, petrology::SlabMaxDipRad);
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
        const double muHyd = petrology::ByerleeHighFriction * (1.0 - physics::SeawaterDensity / petrology::MantleDensity);
        const double sinPhi = petrology::ByerleeHighFriction / std::sqrt(1.0 + petrology::ByerleeHighFriction * petrology::ByerleeHighFriction);
        const double extRatio = (1.0 - sinPhi) / (1.0 + sinPhi);
        const double coupleFactor = (2.0 * extRatio) / (1.0 + extRatio);
        const double muCouple = coupleFactor * muHyd;
        const double oneMinusNu2 = 1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio;
        return core::exact::cbrt((3.0 * oneMinusNu2 * BaseRadius * muCouple * petrology::MantleDensity * physics::Gravity)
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
    const double restoring = (petrology::MantleDensity - physics::SeawaterDensity) * physics::Gravity;
    return std::numbers::pi * std::sqrt(std::sqrt((4.0 * rigidity) / restoring));
}

} // namespace derivean::tectonics
