#include "petrology/fn/BasaltCarbonSolubility.hpp"

#include "chemistry/constant/MolarMass.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Codata.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>

namespace derivean::petrology {
namespace {

constexpr double ReferenceKelvin = 1473.15;
constexpr double ReferencePa = 1.0e5;
constexpr double ReferenceCO2MassFraction = 0.5e-6;
constexpr double GasConstant = physics::MolarGasConstant;
constexpr double ReactionVolumeM3PerMol = 23.0e-6;

// Duan & Zhang (2006), Eqs. 9–11 and Table 4, credits/planet.md.
// The low-pressure end member is evaluated at Dixon's reference temperature.
constexpr std::array CO2Coefficients{
    1.14400435e-1, -9.38526684e-1, 7.21857006e-1,
    8.81072902e-3,  6.36473911e-2, -7.70822213e-2,
    9.01506064e-4, -6.81834166e-3, 7.32364258e-3,
   -1.10288237e-4,  1.26524193e-3, -1.49730823e-3,
    7.81940730e-3, -4.22918013, 1.58500000e-1,
};
constexpr double CriticalKelvin = 304.1282, CriticalPa = 73.773e5;
constexpr double ReducedInverseTemperature = CriticalKelvin / ReferenceKelvin;
constexpr double Tr2 = ReducedInverseTemperature * ReducedInverseTemperature;
constexpr double Tr3 = Tr2 * ReducedInverseTemperature;
constexpr double virial(std::size_t offset) {
    return CO2Coefficients[offset] + CO2Coefficients[offset + 1] * Tr2 + CO2Coefficients[offset + 2] * Tr3;
}
constexpr double B = virial(0), C = virial(3), D = virial(6), E = virial(9);
constexpr double F = CO2Coefficients[12] * Tr3;
constexpr double Beta = CO2Coefficients[13], Gamma = CO2Coefficients[14];

double compressibilityExcess(double density) {
    const double r2 = density * density;
    const double r4 = r2 * r2;
    const double x = Gamma * r2;
    return B * density + C * r2 + D * r4 + E * r4 * density +
        F * r2 * (Beta + x) * core::exact::exp(-x);
}

double logFugacityCoefficient(double pressurePa) {
    // r = Vc/V, with Vc = R Tc/Pc. Z is above unity and r Z
    // increases across this dilute-to-dense branch at 1473.15 K.
    const double reducedPressure = (pressurePa / CriticalPa) * ReducedInverseTemperature;
    double low = 0.0, high = reducedPressure;
    for (int i = 0; i < 48; ++i) {
        const double mid = std::midpoint(low, high);
        if (mid * (1.0 + compressibilityExcess(mid)) < reducedPressure) low = mid;
        else high = mid;
    }
    const double r = std::midpoint(low, high);
    const double r2 = r * r;
    const double r4 = r2 * r2;
    const double x = Gamma * r2;
    const double zExcess = compressibilityExcess(r);
    // ln(f/P) = Z−1−ln Z + integral of (Z−1) d ln r.
    const double integral = B * r + 0.5 * C * r2 + 0.25 * D * r4 + 0.2 * E * r4 * r +
        F / (2.0 * Gamma) * (-(Beta + 1.0) * core::exact::expm1(-x) - x * core::exact::exp(-x));
    return zExcess - core::exact::log1p(zExcess) + integral;
}

constexpr int DixonIntervals = 1000;
constexpr double DixonEndPa = DixonIntervals * ReferencePa;

const auto& dixonCapacity() {
    static const auto capacity = [] {
        std::array<double, DixonIntervals + 1> result{};
        const double referencePhi = logFugacityCoefficient(ReferencePa);
        for (int i = 1; i <= DixonIntervals; ++i) {
            const double pressure = i * ReferencePa;
            const double poynting = ReactionVolumeM3PerMol * (pressure - ReferencePa) / (GasConstant * ReferenceKelvin);
            result[i] = (ReferenceCO2MassFraction / chemistry::CarbonDioxideMolarKg) * i *
                core::exact::exp(logFugacityCoefficient(pressure) - referencePhi - poynting);
        }
        return result;
    }();
    return capacity;
}

struct PressureSaturation {
    double pressurePa{}, massFraction{};
};

// Pan, Holloway & Hervig (1991), Table 2 and Fig. 7, credits/planet.md.
// Higher-pressure data and their published curve close the model after
// the dilute Dixon relation has left its calibrated pressure range.
constexpr std::array PanSaturation{
    PressureSaturation{DixonEndPa, 543.0e-6},
    PressureSaturation{0.5e9, 0.0033},
    PressureSaturation{1.0e9, 0.0077},
    PressureSaturation{1.5e9, 0.0121},
    PressureSaturation{2.0e9, 0.0160},
};

} // namespace

double basaltCarbonCapacityMolPerKg(double pressurePa) {
    if (!(pressurePa > 0.0)) return 0.0;
    const auto& dixon = dixonCapacity();
    if (pressurePa < DixonEndPa) {
        const double coordinate = pressurePa / ReferencePa;
        const int below = std::min(int(coordinate), DixonIntervals - 1);
        return std::lerp(dixon[below], dixon[below + 1], coordinate - below);
    }
    const double scale = dixon.back() / PanSaturation.front().massFraction;
    const auto above = std::upper_bound(PanSaturation.begin(), PanSaturation.end(), pressurePa,
        [](double pressure, const PressureSaturation& point) { return pressure < point.pressurePa; });
    if (above == PanSaturation.end()) return scale * PanSaturation.back().massFraction;
    const auto& below = *(above - 1);
    const double share = (pressurePa - below.pressurePa) / (above->pressurePa - below.pressurePa);
    return scale * std::lerp(below.massFraction, above->massFraction, share);
}

double batchMeltCarbonFraction(double melt) {
    // The bulk partition coefficient for carbon in peridotite (Rosenthal et al. 2015, credits/planet.md).
    constexpr double Partition = 0.00055;
    return melt / (Partition + (1.0 - Partition) * melt);
}

} // namespace derivean::petrology
