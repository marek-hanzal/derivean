#include "glaciology/fn/GiaRelaxation.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::glaciology {

double giaRelaxationYears(double mantlePotentialKelvin, double wavelengthM) {
    // Turcotte & Schubert (2014) Eq. 6.191; Peltier (1974); Lambeck (1993):
    // tau_GIA = 2 * eta_um(T_p) * k / (rho_a * g), with k = 2*pi / lambda.
    // At present Earth (T_p = 1600 K, eta = 1e21 Pa s, lambda = 2.5e6 m): tau_GIA ~ 4.92 kyr.
    const double viscRatio = std::clamp(mantle::mantleSolidViscosityRatio(mantlePotentialKelvin), 1.0e-4, 1.0e4);
    const double etaPaS = HaskellGiaRefViscosityPaS * viscRatio;
    const double k = (2.0 * std::numbers::pi) / std::max(1.0e5, wavelengthM);
    const double tauSec = (2.0 * etaPaS * k) / (petrology::AsthenosphereDensity * physics::Gravity);
    return tauSec / astronomy::JulianYear;
}

void relaxGiaLoad(IceState& ice, double dtYears, double mantlePotentialKelvin,
                  core::Workers* workers, double wavelengthM) {
    const size_t n = ice.thicknessM.size();
    if (ice.giaEffectiveLoadM.size() != n) ice.giaEffectiveLoadM.assign(n, 0.0f);
    if (!(dtYears > 0.0) || n == 0) return;

    const double tauYears = giaRelaxationYears(mantlePotentialKelvin, wavelengthM);
    const double alpha = tauYears > 0.0 ? -core::exact::expm1(-dtYears / tauYears) : 1.0;

    const auto relaxRange = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double cur = double(ice.giaEffectiveLoadM[i]);
            const double tgt = double(ice.thicknessM[i]);
            const double next = cur + (tgt - cur) * alpha;
            ice.giaEffectiveLoadM[i] = next > 1.0e-6 ? float(next) : 0.0f;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), relaxRange, 512);
    else relaxRange(0, int(n));
}

} // namespace derivean::glaciology
