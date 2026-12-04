#include "tectonics/fn/ElasticThickness.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

double effectiveElasticThicknessAt(const ElasticThicknessInput& in, std::size_t i, bool includeDamage, double radScale) {
    const double localLid = in.lid.solidLid.empty() ? in.lithosphereM : double(in.lid.solidLid[i]);
    if (!(localLid > 0.0)) return 0.0;
    const double solid = std::clamp(1.0 - double(in.crust.magmaShare[i]), 0.0, 1.0);
    if (!(solid > 0.0)) return 0.0;
    const std::size_t nSize = std::size_t(in.grid.cells);
    const double mTemp = in.mantleTemp.size() == nSize ? double(in.mantleTemp[i]) : 0.0;
    const double surfaceK = in.surfaceKelvin + in.surfaceThermalResponse * mTemp;
    const double ambientK = in.mantlePotentialKelvin + mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK + 100.0, ambientK));
    const double spanK = std::max(100.0, lidBaseK - surfaceK);

    const double felsicM = in.crust.felsic.size() == nSize ? in.crust.felsic[i] / in.grid.area[i] : 0.0;
    const double craton = cratonShareAt(in.crust, i);
    // Smooth two-layer steady conductive + radiogenic geotherm across all felsic thicknesses
    // (no C0 cliff at 4 km; Jaupart & Mareschal 2015; Burov & Diament 1995; Watts 2001).
    const double radProdWm3 = felsicM > 0.0 ? crustalRadiogenicProductionWm3(radScale, craton) : 0.0;
    // Dry depleted Archean cratons carry stiffer dry-olivine (~650 C / 923 K) and dry-granulite
    // (~450 C / 723 K) elastic isotherms (Burov & Diament 1995), giving 60-90 km cratonic Te while
    // leaving hydrated oceanic and mobile-belt plates strictly on 800 K / 600 K isotherms.
    const double olivineK = std::fma(craton, CratonOlivineElasticK - OlivineElasticK, OlivineElasticK);
    const double quartzK = std::fma(craton, CratonQuartzElasticK - QuartzElasticK, QuartzElasticK);
    const double zOlivine = felsicM > 0.0
        ? crustalIsothermDepthM(olivineK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3)
        : localLid * std::clamp((olivineK - surfaceK) / spanK, 0.0, 1.0);
    double te = std::min(localLid, zOlivine);
    if (felsicM > 0.0) {
        // Burov & Diament (1995) Eqs. 6-8: crust-mantle mechanical decoupling initiates once
        // the Moho exceeds quartzK and completes across the quartz-to-olivine ductile span.
        const double mohoK = conductiveGeothermAt(felsicM, localLid, felsicM, surfaceK, lidBaseK, radProdWm3);
        const double decouple = std::clamp(
            (mohoK - quartzK) / (olivineK - quartzK), 0.0, 1.0);
        if (decouple > 0.0) {
            const double zQuartz = std::min(
                felsicM, crustalIsothermDepthM(quartzK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
            const double hMantle = std::max(0.0, zOlivine - felsicM);
            const double teDecoupled = core::approx::cbrt(zQuartz * zQuartz * zQuartz + hMantle * hMantle * hMantle);
            te = std::fma(decouple, teDecoupled - te, te);
        }
    }
    const double damage = (includeDamage && in.tectonics.damage.size() == nSize)
        ? rheology::grainDamageSoftening(double(in.tectonics.damage[i])) : 0.0;
    // Burov & Diament (1995) §3: flexural rigidity D ~ Te^3 scales with brittle frictional
    // yield from intact hydrostatic Byerlee friction mu_intact = 0.60 * (1 - rho_w / rho_c)
    // (Byerlee 1978; Brace & Kohlstedt 1980) down to mature fault-gouge MinFaultFriction (0.04;
    // Saffer & Tobin 2011; Gao & Wang 2014), giving Te_damaged / Te_intact = (mu_eff / mu_intact)^(1/3).
    constexpr double ByerleeInternalFriction = 0.60;
    constexpr double HydrostaticIntactFriction =
        ByerleeInternalFriction * (1.0 - physics::LiquidEquivalentDensity / petrology::FelsicDensity);
    constexpr double FrictionRigidityFloor = petrology::MinFaultFriction / HydrostaticIntactFriction;
    const double damageRigidityRatio = std::fma(damage, FrictionRigidityFloor - 1.0, 1.0);
    te *= core::approx::cbrt(damageRigidityRatio) * solid;
    return std::clamp(te, 0.0, localLid);
}

// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001): tracks the ~800 K
// olivine elastic core on oceans and coupled cold cratons (60-100 km), decouples to
// (h_uc^3 + h_ml^3)^(1/3) (12-25 km) across warm radiogenic quartz-feldspar lower crust
// in hot orogens, and weakens smoothly with fault damage and partial melt.
double effectiveElasticThicknessM(const ElasticThicknessInput& in, std::size_t i, bool includeDamage) {
    return effectiveElasticThicknessAt(in, i, includeDamage, mantle::radiogenicHeatAt(in.ageYears));
}

double referenceDatumM() {
    return ReferenceDatum;
}

double lithosphericFlexuralRigidity(double elasticThicknessM) {
    const double te = std::max(0.0, elasticThicknessM);
    return FlexRigidityPerTe3 * te * te * te;
}

double brittleCrustShareAt(const ElasticThicknessInput& in, std::size_t idx, double felsicM, double radScale) {
    const std::size_t nSize = std::size_t(in.grid.cells);
    const double localLid = in.lid.solidLid.empty() ? in.lithosphereM : double(in.lid.solidLid[idx]);
    const double mTemp = in.mantleTemp.size() == nSize ? double(in.mantleTemp[idx]) : 0.0;
    const double surfaceK = in.surfaceKelvin + in.surfaceThermalResponse * mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK + 100.0,
                                     in.mantlePotentialKelvin + mTemp));
    const double craton = cratonShareAt(in.crust, idx);
    const double radProdWm3 = crustalRadiogenicProductionWm3(radScale, craton);
    // Partition excess crustal thickening into supracrustal brittle thrust sheets
    // in exact proportion to the upper-crustal brittle fraction above the 600 K
    // wet-quartz décollement isotherm (Beaumont 1981; Burov & Diament 1995).
    const double upperCrustCapM = std::min(
        felsicM, crustalIsothermDepthM(QuartzElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
    return upperCrustCapM / felsicM;
}

} // namespace derivean::tectonics
