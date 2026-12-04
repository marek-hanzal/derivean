#include "tectonics/fn/SlabPath.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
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
    // Wu et al. (2008, EPSL 272:412–421) global compilation of trench-hinge radii of curvature spans
    // ~100–1200 km; bound only at the observed 100 km floor so steep slabs (e.g. 72 deg -> ~145 km)
    // preserve their geometric curvature R_bend = H_arc / (1 - cos(dip)).
    constexpr double MinSlabBendRadiusM = 100'000.0;
    const double d = clampDipRad(dipRad);
    return std::max(MinSlabBendRadiusM, petrology::SlabArcDepthM / (1.0 - core::exact::cos(d)));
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
    // Mobile-lid plate-speed reference scale v_ref = ReferenceMantleSpeedMPerYear / eta_ratio^(2/3)
    // (Zahirovic et al. 2015; Foley & Bercovici 2014 §3.1).
    const double refSpeedMPerYr = mantle::ReferenceMantleSpeedMPerYear / core::exact::cbrt(viscRatio * viscRatio);
    const double overAdvance = std::isfinite(input.overridingTrenchwardMPerYr)
        ? input.overridingTrenchwardMPerYr : 0.0;
    const double convSpeed = (std::isfinite(input.convergenceMPerYr) && input.convergenceMPerYr > 0.0)
        ? input.convergenceMPerYr : 0.0;
    const double horizSpeedMPerYr = std::max(0.5 * refSpeedMPerYr,
                                             std::max(refSpeedMPerYr, convSpeed) + overAdvance);
    // Upper-mantle negative slab buoyancy per trench metre (Dziewonski & Anderson 1981
    // 660 km upper mantle; Cloos 1993; Schellart et al. 2007, 2008) minus self-consistent
    // flexural bending resistance at the dynamic dip (Lallemand et al. 2008; Buffett & Rowley 2006).
    const double buoyForceNPerM = (input.donorExcessKgM2 > 0.0 && std::isfinite(input.donorExcessKgM2))
        ? physics::Gravity * input.donorExcessKgM2 * mantle::MantleUpperLayerDepthM
        : 0.0;
    const double etaRollback = std::sqrt(etaUm * etaBulk);
    // 2D Stokes upper-mantle sinking speed v_z(dip) = F_net(dip) / (4 pi eta_um) and 660-km anchored
    // trench-retreat speed v_rb,free(dip) = F_net(dip) / (4 pi sqrt(eta_um eta_bulk)) (Schellart et al.
    // 2007, 2008; Funiciello et al. 2008 Eqs. 4-6; Turcotte & Schubert 2014).
    // Since F_bend(dip) is non-decreasing, targetDip(dip) - dip is strictly decreasing on [min, max].
    const auto netSinkAt = [&](double dip) {
        return std::max(0.0, buoyForceNPerM - slabBendingForceNPerM(input.donorIntactTeM, input.donorLidM, dip));
    };
    const auto residual = [&](double dip) {
        const double verticalSinkMPerYr = (netSinkAt(dip) * astronomy::JulianYear) / (4.0 * std::numbers::pi * etaUm);
        return core::exact::atan2(verticalSinkMPerYr, horizSpeedMPerYr) - dip;
    };
    const double lo = petrology::SlabMinDipRad;
    const double hi = petrology::SlabMaxDipRad;
    const double dipRad = core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 24, 1.0e-12);
    const double freeRollbackMPerYr = (netSinkAt(dipRad) * astronomy::JulianYear) / (4.0 * std::numbers::pi * etaRollback);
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
    const double hBrittle = std::min(te, h);
    if (!(hBrittle > 0.0)) return 0.0;
    const double r = slabBendRadiusM(dipRad);
    // Exact elastic-plastic slab bending resistance per trench metre (Brace & Kohlstedt 1980;
    // Anderson 1951; Buffett & Rowley 2006 Eq. 2; Lallemand et al. 2008 Eq. 4; Turcotte & Schubert
    // 2014 §3.18): compare elastic strain-energy force F_el = D(h_b) / (2 R^2) against the exact
    // force-balanced hydrostatic Byerlee-Anderson plastic hinge work F_pl = M_p(h_b) / R, where
    //   M_p = (alpha_t / 3) * (1 - 1 / sqrt(1 + r_ext)) * rho_m * g * h_b^3 = 0.06322 * rho_m * g * h_b^3.
    static const double plasticMomentCoeff = [] {
        const double mu = petrology::ByerleeHighFriction;
        const double sinPhi = mu / std::sqrt(1.0 + mu * mu);
        const double effPressureShare = 1.0 - physics::SeawaterDensity / petrology::MantleDensity;
        const double alphaThrust = (2.0 * sinPhi / (1.0 - sinPhi)) * effPressureShare;
        const double extRatio = (1.0 - sinPhi) / (1.0 + sinPhi);
        return (alphaThrust / 3.0) * (1.0 - 1.0 / std::sqrt(1.0 + extRatio))
             * petrology::MantleDensity * physics::Gravity;
    }();
    const double h3 = hBrittle * hBrittle * hBrittle;
    const double rigidity = petrology::LithosphereYoungsModulusPa * h3
        / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));
    const double elasticForce = 0.5 * rigidity / (r * r);
    const double plasticForce = (plasticMomentCoeff * h3) / r;
    return std::min(elasticForce, plasticForce);
}

double slabHingeResistanceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad) {
    // Locked seismogenic megathrust patch spans the cool upper half of the coupled plate up to
    // 35 km depth (0.5 * ArcDecouplingDepthM, matching MegathrustRupture.cpp, Wada & Wang 2009,
    // Heuret et al. 2011, and Gao & Wang 2014 ~15 MPa mature pore-pressured shear stress -> ~0.7-1.5 TN/m).
    constexpr double BrittleSeismogenicDepthM = 0.5 * petrology::ArcDecouplingDepthM;
    const double descent = slabDescent(dipRad);
    const double contactWidthM = std::min(0.5 * std::max(0.0, donorLidM), BrittleSeismogenicDepthM) / descent;
    return std::max(slabBendingForceNPerM(intactElasticThicknessM, donorLidM, dipRad),
                    rheology::MegathrustShearStressPa * contactWidthM);
}

double activeSlabPullThresholdKgPerM(double intactElasticThicknessM, double donorLidM, double dipRad) {
    const double descent = slabDescent(dipRad);
    const double hinge = slabHingeResistanceNPerM(intactElasticThicknessM, donorLidM, dipRad);
    // Down-dip gravitational force at the trench hinge is (pullKg / L) * g * sin(dip);
    // slabHingeResistanceNPerM already incorporates the mature 15 MPa weakened megathrust
    // (Gao & Wang 2014) and yielded bending limit (Buffett & Rowley 2006) without double-weakening.
    return hinge > 0.0 ? hinge / (physics::Gravity * descent) : 0.0;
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
