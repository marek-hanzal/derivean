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

double relaxGiaLoadLinearScalar(double currentLoadM, double hStartM, double hEndM,
                                double dtYears, double tauYears) noexcept {
    const double w0 = std::max(0.0, currentLoadM);
    const double h0 = std::max(0.0, hStartM);
    const double h1 = std::max(0.0, hEndM);
    if (!(dtYears > 0.0)) return w0;
    if (!(tauYears > 0.0)) return h1;

    // Exact analytical integral of dw/dt = (h(t) - w) / tau_GIA for h(t) = h0 + (h1 - h0) * (t / dt)
    // (Peltier 1974; Turcotte & Schubert 2014 §6.10):
    //   w(dt) = w0 * exp(-x) + h0 * (phi1(x) - exp(-x)) + h1 * (1 - phi1(x)),  x = dt / tau,
    // where phi1(x) = (1 - exp(-x)) / x. Strict convex combination of (w0, h0, h1) for all x > 0.
    const double x = dtYears / tauYears;
    const double alpha = -core::exact::expm1(-x);
    const double eNegX = 1.0 - alpha;
    const double wH1 = (x < 1.0e-4)
        ? (0.5 * x * (1.0 - (x / 3.0) * (1.0 - (x / 4.0) * (1.0 - 0.2 * x))))
        : (1.0 - alpha / x);
    const double wH0 = std::max(0.0, alpha - wH1);
    return w0 * eNegX + h0 * wH0 + h1 * wH1;
}

void relaxGiaLoadLinear(std::span<double> giaLoadM, std::span<const double> hStartM,
                        std::span<const double> hEndM, double dtYears,
                        double mantlePotentialKelvin, core::Workers* workers,
                        double wavelengthM) {
    const size_t n = giaLoadM.size();
    if (!(dtYears > 0.0) || n == 0 || hStartM.size() != n || hEndM.size() != n) return;
    const double tauYears = giaRelaxationYears(mantlePotentialKelvin, wavelengthM);

    const auto relaxRange = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            giaLoadM[i] = relaxGiaLoadLinearScalar(giaLoadM[i], hStartM[i], hEndM[i], dtYears, tauYears);
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), relaxRange, 512);
    else relaxRange(0, int(n));
}

void advanceGiaSubstep(std::span<double> giaLoadM, std::span<float> occupancyYears,
                       std::span<const double> hStartM, std::span<const double> hEndM,
                       std::span<const double> meltDemandM, double dtSub, double tauGiaYears,
                       core::Workers* workers) {
    const size_t n = giaLoadM.size();
    if (!(dtSub > 0.0) || n == 0) return;
    const auto stepRange = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double h0 = hStartM[i], h1 = hEndM[i];
            if (h1 > GroundedIceOccupancyThresholdM) occupancyYears[i] += float(dtSub);
            if (h0 > 0.0 && h1 == 0.0 && meltDemandM[i] > h0) {
                const double dtUnload = dtSub * (h0 / meltDemandM[i]);
                const double wMid = relaxGiaLoadLinearScalar(giaLoadM[i], h0, 0.0, dtUnload, tauGiaYears);
                giaLoadM[i] = relaxGiaLoadLinearScalar(wMid, 0.0, 0.0, dtSub - dtUnload, tauGiaYears);
            } else {
                giaLoadM[i] = relaxGiaLoadLinearScalar(giaLoadM[i], h0, h1, dtSub, tauGiaYears);
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), stepRange, 512);
    else stepRange(0, int(n));
}

void relaxGiaLoad(IceState& ice, double dtYears, double mantlePotentialKelvin,
                  core::Workers* workers, double wavelengthM) {
    const size_t n = ice.thicknessM.size();
    if (ice.giaEffectiveLoadM.size() != n) ice.giaEffectiveLoadM.assign(n, 0.0f);
    if (!(dtYears > 0.0) || n == 0) return;

    const double tauYears = giaRelaxationYears(mantlePotentialKelvin, wavelengthM);
    const auto relaxRange = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double h = double(ice.thicknessM[i]);
            const double next = relaxGiaLoadLinearScalar(double(ice.giaEffectiveLoadM[i]), h, h, dtYears, tauYears);
            ice.giaEffectiveLoadM[i] = next > 1.0e-6 ? float(next) : 0.0f;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), relaxRange, 512);
    else relaxRange(0, int(n));
}

} // namespace derivean::glaciology
