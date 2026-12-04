#include "rheology/fn/RheologyInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Codata.hpp"

#include <algorithm>

namespace derivean::rheology {
namespace {

LidColumnStress columnStressFromColumn(const ColumnMechanics& col, double dtYears) {
    const double potential = col.potential * astronomy::JulianYear / petrology::BasalDrag;
    // Linearized crustal thickening restoring stiffness dG/dln(h_c) (England & McKenzie 1982;
    // Ghosh et al. 2009; Hughes 2000 §4.2, credits/planet.md): gravitational/isostatic mass
    // conservation does not relax on the elastic Maxwell timescale tau_M = eta / G, so exact
    // Crank-Nicolson midpoint linearization integrates over 0.5 * dtYears (giving 0.5 * dt * 2G = dt * G,
    // guaranteeing |div(u)| * dt <= 1 without P1 volumetric over-stiffening on long steps).
    const double mobile = 1.0 - col.magmaShare;
    const double restoring = col.restoringPotential * astronomy::JulianYear / petrology::BasalDrag;
    const double horizonYears = std::max(0.0, dtYears);
    return {potential, horizonYears * mobile * std::max(0.0, restoring)};
}

} // namespace

void prepareColumnsAndProfiles(const RheologyContext& ctx, double dtYears,
                               core::Workers* workers, RheologyWorkspace& ws) {
    const int n = ctx.grid.cells;
    const std::size_t nSize = std::size_t(n);
    ws.surfaceKelvin.resize(nSize);
    ws.localMantleK.resize(nSize);
    ws.rates.assign(nSize, LidStrain{});
    ws.basalTarget.resize(nSize);
    ws.columnStress.resize(nSize);
    ws.cachedLid.resize(nSize);
    ws.basalDragScale.resize(nSize);
    ws.strengthMeta.resize(nSize);
    ws.strengthLayers.resize(nSize);

    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(ctx.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    // Poiseuille-Couette asthenospheric channel traction (Hoink & Lenardic 2009, 2010 §4.1 Eqs. 11-12;
    // Conrad & Lithgow-Bertelloni 2006; Paulson & Richards 2009; Mitrovica & Forte 2004;
    // Dziewonski & Anderson 1981 PREM; Stein & Stein 1992 GDH1; Hirth & Kohlstedt 2003 Table 1;
    // Turcotte & Schubert 2014 §6.21; Moresi & Solomatov 1998).
    // Validity assumption: PoiseuilleCouetteFactor = 4.0 assumes zero net integrated channel return
    // flux relative to the lower asthenosphere boundary (q_channel = 0 -> dp/dx = 6 mu u / h^2 ->
    // tau_base = 4 mu u / h); zero pressure gradient (dp/dx = 0, pure Couette) would give 1.0.
    constexpr double PoiseuilleCouetteFactor = 4.0;
    constexpr double WetOlivineEffActK = 480'000.0 / (3.5 * physics::MolarGasConstant);
    constexpr double ReferenceDeltaT = mantle::ReferenceMantleKelvin - 288.0;
    constexpr double RefOceanPlateM = 95'000.0; // Stein & Stein (1992) GDH1 equilibrium oceanic plate
    constexpr double RefOceanChannelM = mantle::AsthenosphereBaseM - RefOceanPlateM;
    constexpr double MinAsthChannelM = mantle::AsthenosphereBaseM - petrology::MaxLithosphereDepthM;
    constexpr double AsthUpperMantleRatio = mantle::UpperMantleRefViscosity / petrology::AsthenosphereViscosity;
    const double deltaTRatio = std::max(0.05, std::max(0.0, ctx.mantlePotentialKelvin - ctx.surfaceKelvin) / ReferenceDeltaT);
    const double blDepthRatio = std::min(1.0, core::exact::cbrt(refMantleViscRatio / deltaTRatio));
    const double refAsthViscRatio = core::exact::exp(WetOlivineEffActK * (1.0 / std::max(500.0, ctx.mantlePotentialKelvin) - 1.0 / mantle::ReferenceMantleKelvin));
    const double minLocalViscRatio = refAsthViscRatio / AsthUpperMantleRatio;
    const double maxLocalViscRatio = refAsthViscRatio * AsthUpperMantleRatio;
    const bool hasDamage = ctx.damage.size() == nSize;
    const bool hasFaultSlip = ctx.faultPlasticSlipM.size() == nSize;
    const bool hasGuide = ctx.donorStressGuide.size() == nSize;

    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const ColumnMechanics& col = ctx.columns[idx];
            ws.surfaceKelvin[idx] = col.surfaceKelvin;
            ws.localMantleK[idx] = col.localMantleK;
            ws.cachedLid[idx] = col.lidM;
            ws.basalTarget[idx] = col.basalTarget;

            const double ambientK = col.localMantleK;
            const double thickness = col.lidM;
            const double rawAsthRatio = core::approx::exp(WetOlivineEffActK * (1.0 / std::max(500.0, ambientK) - 1.0 / mantle::ReferenceMantleKelvin));
            const double localViscRatio = std::clamp(rawAsthRatio, minLocalViscRatio, maxLocalViscRatio);
            const double geomChannelM = std::max(MinAsthChannelM, mantle::AsthenosphereBaseM - thickness);
            const double shearChannelM = std::max(MinAsthChannelM, geomChannelM * blDepthRatio);
            ws.basalDragScale[idx] = PoiseuilleCouetteFactor * localViscRatio * (RefOceanChannelM / shearChannelM);

            if (thickness > 0.0) {
                ws.rates[idx].strain = col.priorLidM > 0.0 ? double(ctx.lid.strainRate[idx]) : 1.0e-15 * astronomy::JulianYear;
                ws.rates[idx].divergence = col.priorLidM > 0.0 ? double(ctx.lid.divergence[idx]) : 0.0;
                const double cellDamage = hasDamage ? std::clamp(double(ctx.damage[idx]), 0.0, 1.0) : 0.0;
                const double localFriction = col.effectiveFriction;
                const double guideScale = 1.0 - (hasGuide ? ctx.donorStressGuide[idx] : 0.0);
                const double effDamage = cellDamage * guideScale;
                const double faultFloor = std::min(1.0, petrology::MinFaultFriction / std::max(petrology::MinFaultFriction, localFriction));
                const double rawInherited = hasFaultSlip
                    ? std::max(faultFloor, inheritedFaultStrengthShare(double(ctx.faultPlasticSlipM[idx])))
                    : 1.0;
                const double inheritedFault = flerp(1.0, rawInherited, guideScale);
                const double localAnomalyK = std::max(0.0, ambientK - ctx.mantlePotentialKelvin);
                prepareLidStrengthProfileInto(
                    col.surfaceKelvin, thickness, localFriction,
                    ws.strengthMeta[idx], ws.strengthLayers[idx],
                    col.cratonShare, effDamage, ambientK, col.felsicM, minLidMaxVisc, inheritedFault, localAnomalyK);
                ws.columnStress[idx] = columnStressFromColumn(col, dtYears);
            } else {
                ws.columnStress[idx] = {};
                ws.strengthMeta[idx] = {};
            }
        }
    });
}

} // namespace derivean::rheology
