#include "isostasy/fn/ElasticThickness.hpp"

#include "core/fn/Approx.hpp"
#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "tectonics/fn/ColumnLoad.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::isostasy {

double effectiveElasticThicknessAt(const planet::Planet& planet, size_t i, bool includeDamage, double radScale) {
    const double localLid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[i]);
    if (!(localLid > 0.0)) return 0.0;
    const double solid = std::clamp(1.0 - double(planet.crust.magmaShare[i]), 0.0, 1.0);
    if (!(solid > 0.0)) return 0.0;
    const double mTemp = planet.mantleTemp.size() == size_t(planet.grid->cells) ? double(planet.mantleTemp[i]) : 0.0;
    const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
    const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK + 100.0, ambientK));
    const double spanK = std::max(100.0, lidBaseK - surfaceK);

    const double felsicM = planet.crust.felsic.size() == size_t(planet.grid->cells)
        ? planet.crust.felsic[i] / planet.grid->area[i] : 0.0;
    const double craton = tectonics::cratonShareAt(planet, i);
    // Smooth two-layer steady conductive + radiogenic geotherm across all felsic thicknesses
    // (no C0 cliff at 4 km; Jaupart & Mareschal 2015; Burov & Diament 1995; Watts 2001).
    const double radProdWm3 = felsicM > 0.0 ? tectonics::crustalRadiogenicProductionWm3(radScale, craton) : 0.0;
    // 800 K (~525 C) olivine elastic core isotherm (Burov & Diament 1995; Watts 2001).
    // Depleted cratons naturally obtain deeper zOlivine from their 0.42 uW/m³ radiogenic
    // production (Jaupart & Mareschal 2015 Table 4) without any artificial Te multiplier.
    const double zOlivine = felsicM > 0.0
        ? tectonics::crustalIsothermDepthM(OlivineElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3)
        : localLid * std::clamp((OlivineElasticK - surfaceK) / spanK, 0.0, 1.0);
    double te = std::min(localLid, zOlivine);
    if (felsicM > 0.0) {
        // Burov & Diament (1995) Eqs. 6-8: crust-mantle mechanical decoupling initiates once
        // the Moho exceeds the 600 K wet-quartz ductile threshold and completes across the
        // 600-800 K quartz-to-olivine ductile transition span.
        const double mohoK = tectonics::conductiveGeothermAt(felsicM, localLid, felsicM, surfaceK, lidBaseK, radProdWm3);
        const double decouple = std::clamp(
            (mohoK - QuartzElasticK) / (OlivineElasticK - QuartzElasticK), 0.0, 1.0);
        if (decouple > 0.0) {
            const double zQuartz = std::min(
                felsicM, tectonics::crustalIsothermDepthM(QuartzElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
            const double hMantle = std::max(0.0, zOlivine - felsicM);
            const double teDecoupled = core::approx::cbrt(zQuartz * zQuartz * zQuartz + hMantle * hMantle * hMantle);
            te = std::fma(decouple, teDecoupled - te, te);
        }
    }
    const double damage = (includeDamage && planet.tectonics.damage.size() == size_t(planet.grid->cells))
        ? std::clamp(double(planet.tectonics.damage[i]), 0.0, 1.0) : 0.0;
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
double effectiveElasticThicknessM(const planet::Planet& planet, size_t i, bool includeDamage) {
    return effectiveElasticThicknessAt(planet, i, includeDamage, mantle::radiogenicHeatAt(planet.time));
}

double referenceDatumM() {
    return ReferenceDatum;
}

double lithosphericFlexuralRigidity(double elasticThicknessM) {
    const double te = std::max(0.0, elasticThicknessM);
    return FlexRigidityPerTe3 * te * te * te;
}

double brittleCrustShareAt(const planet::Planet& planet, size_t idx, double felsicM, double radScale) {
    const size_t nSize = size_t(planet.grid->cells);
    const double localLid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[idx]);
    const double mTemp = planet.mantleTemp.size() == nSize ? double(planet.mantleTemp[idx]) : 0.0;
    const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK + 100.0,
                                     planet.state.mantlePotentialKelvin + mTemp));
    const double craton = tectonics::cratonShareAt(planet, idx);
    const double radProdWm3 = tectonics::crustalRadiogenicProductionWm3(radScale, craton);
    // Partition excess crustal thickening into supracrustal brittle thrust sheets
    // in exact proportion to the upper-crustal brittle fraction above the 600 K
    // wet-quartz décollement isotherm (Beaumont 1981; Burov & Diament 1995).
    const double upperCrustCapM = std::min(
        felsicM, tectonics::crustalIsothermDepthM(QuartzElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
    return upperCrustCapM / felsicM;
}

} // namespace derivean::isostasy
