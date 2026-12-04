#include "glaciology/fn/GlacialBasalHeat.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "glaciology/constant/Ice.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::glaciology {

double glenRateFactorPa3S(double kelvin) {
    // Cuffey & Paterson (2010) §3.4.6 / Table 3.4 two-regime Arrhenius rate factor:
    // Q_c = 60 kJ/mol below 263.15 K, Q_c = 115 kJ/mol above 263.15 K, anchored at
    // A(263.15 K) = 3.5e-25 Pa^-3 s^-1 (giving A(273.15 K) = 2.4e-24 Pa^-3 s^-1).
    const double t = std::clamp(kelvin, 180.0, IceMeltingPointK);
    const double qAct = t < GlenTransitionKelvin ? ColdIceActivationJMol : WarmIceActivationJMol;
    const double exponent = -(qAct / physics::MolarGasConstant) * (1.0 / t - 1.0 / GlenTransitionKelvin);
    return GlenRateAtTransitionPa3S * core::exact::exp(std::clamp(exponent, -40.0, 10.0));
}

BasalThermalState evaluateBasalThermalState(const BasalThermalInput& in) {
    const double h = std::max(0.0, in.iceThicknessM);
    const double beta = in.airSaturated ? ClausiusClapeyronAirSatKPerPa : ClausiusClapeyronPureKPerPa;
    const double tPmpK = std::max(IceTriplePointMinK, IceMeltingPointK - beta * IceDensityKgM3 * physics::Gravity * h);
    if (!(h > 0.0)) {
        const double tSurf = std::min(tPmpK, in.surfaceKelvin);
        return {tPmpK, 0.0, tSurf, in.surfaceKelvin, 0.0, 0.0, 0.0};
    }

    // Optional Robin (1955) / Paterson (1994) Ch. 10 downward snow-advection Peclet boundary layer.
    // When netAccumMYr == 0, hThermal == h identically (pure conductive profile).
    const double peclet = in.netAccumMYr > 0.0 ? (in.netAccumMYr * h / IceThermalDiffusivityM2Yr) : 0.0;
    const double hThermal = h / std::sqrt(1.0 + (2.0 / std::numbers::pi) * peclet);
    const double hEff = std::max(1.0, hThermal);

    const double qCond = IceConductivityWmK * std::max(0.0, tPmpK - in.surfaceKelvin) / hEff;
    const double qTotal = std::max(0.0, in.geothermalFluxWm2) + std::max(0.0, in.frictionalFluxWm2);
    const double tBasalCondK = in.surfaceKelvin + (qTotal * hEff) / IceConductivityWmK;
    const double qNet = qTotal - qCond;

    // Strict freezing gate: a bed with conductive energy deficit (T_{b,cond} < T_pmp or q_total <= q_cond)
    // has identically zero basal melt and zero temperate sliding factor.
    if (!(qNet > 0.0) || tBasalCondK < tPmpK) {
        return {tPmpK, qCond, std::min(tPmpK, tBasalCondK), tBasalCondK, 0.0, 0.0, 0.0};
    }

    const double meltMYr = (qNet / (IceDensityKgM3 * IceLatentHeatJkg)) * astronomy::JulianYear;
    return {tPmpK, qCond, tPmpK, tBasalCondK, qNet, meltMYr, 1.0};
}

} // namespace derivean::glaciology
