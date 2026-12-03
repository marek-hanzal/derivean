#include "petrology/fn/FelsicCreep.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::petrology {
namespace {

constexpr double Exponent = FelsicStressExponent;
constexpr double Immobile = -std::numeric_limits<double>::infinity();

bool positiveFinite(double value) {
    return value > 0.0 && std::isfinite(value);
}

double logMobility(FelsicFaceSection section) {
    const auto [widthM, thicknessM, leftKelvin, rightKelvin] = section;
    if (!positiveFinite(widthM) || !positiveFinite(thicknessM) ||
        !positiveFinite(leftKelvin) || !positiveFinite(rightKelvin)) return Immobile;

    // Beaumont et al. (2004), §9, credits/planet.md. In a no-slip strip the
    // pressure drop at fixed flow scales with B^(-1/n). The two isothermal
    // halves of the strip add their resistances in series.
    constexpr double GasConstant = 8.31446261815324;
    constexpr double ActivationK = FelsicActivationJMol / (Exponent * GasConstant);
    const double coldActivation = ActivationK / std::min(leftKelvin, rightKelvin);
    if (!std::isfinite(coldActivation)) return Immobile;
    const double warmActivation = ActivationK / std::max(leftKelvin, rightKelvin);
    const double logResistance = coldActivation +
        (core::exact::log1p(core::exact::exp(warmActivation - coldActivation)) - std::numbers::ln2);
    return core::exact::log(widthM) + (Exponent + 2.0) * core::exact::log(thicknessM) - Exponent * logResistance;
}

double relaxPressure(double drivePa, double pressureDropPaPerM3, double logDrive, double logInitialVolume) {
    // Parallel strips experience the same drive, so their summed mobility
    // C obeys dx/dt = C (drive - k x)^n. The integrated volume approaches
    // drive/k even when the initial flow rate is very high.
    static const double logExponent = core::exact::log(Exponent - 1.0);
    static const double logResolution = core::exact::log(std::numeric_limits<double>::epsilon() / 2.0);
    const double logEquilibrium = logDrive - core::exact::log(pressureDropPaPerM3);
    const double logRelaxation = logExponent + logInitialVolume - logEquilibrium;
    const double equilibrium = drivePa / pressureDropPaPerM3;
    double volume = 0.0;
    if (logRelaxation <= logResolution) {
        // The pressure change is below roundoff. Avoid underflow of the ratio
        // to equilibrium when the volume moved itself is still representable.
        volume = core::exact::exp(logInitialVolume);
    } else {
        const double logOnePlusRelaxation = std::max(0.0, logRelaxation) +
                                           core::exact::log1p(core::exact::exp(-std::abs(logRelaxation)));
        const double fraction = -core::exact::expm1(-logOnePlusRelaxation / (Exponent - 1.0));
        volume = std::isfinite(equilibrium) ? equilibrium * fraction
                                          : core::exact::exp(logEquilibrium + core::exact::log(fraction));
    }
    volume = std::min({volume, equilibrium, std::numeric_limits<double>::max()});
    // A quotient rounded up by an ulp can still cross the exact pressure balance.
    if (std::fma(pressureDropPaPerM3, volume, -drivePa) > 0.0) volume = std::nextafter(volume, 0.0);
    return volume;
}

} // namespace

double advanceFelsicFaceM3(double pressureDifferencePa, double pressureDropPaPerM3, double distanceM,
                           std::span<const FelsicFaceSection> sections, double seconds, std::span<double> shares) {
    if (sections.empty() || sections.size() != shares.size() || pressureDifferencePa == 0.0 ||
        !std::isfinite(pressureDifferencePa) || !positiveFinite(pressureDropPaPerM3) ||
        !positiveFinite(distanceM) || !positiveFinite(seconds)) {
        std::ranges::fill(shares, 0.0);
        return 0.0;
    }

    // Wen et al. (2021), credits/planet.md. The axial lab strain rate is
    // |du/dz|/√3 in simple shear and the lab stress is √3 times shear stress.
    constexpr double SqrtThree = std::numbers::sqrt3;
    static const double logShearCoefficient = core::exact::log(SqrtThree * FelsicLabPrefactor) +
                                              Exponent * core::exact::log(SqrtThree * 1.0e-6);
    static const double logSectionScale = -(Exponent + 1.0) * std::numbers::ln2 - core::exact::log(Exponent + 2.0);
    const double drive = std::abs(pressureDifferencePa);
    const double logDrive = core::exact::log(drive);
    const double shared = core::exact::log(seconds) + logShearCoefficient + logSectionScale +
                          Exponent * (logDrive - core::exact::log(distanceM));

    if (sections.size() == 1) {
        const double mobility = logMobility(sections.front());
        const double volume = relaxPressure(drive, pressureDropPaPerM3, logDrive, shared + mobility);
        shares.front() = volume > 0.0 ? 1.0 : 0.0;
        return std::copysign(volume, pressureDifferencePa);
    }

    // Shares hold scratch log mobilities, then the scaled linear weights.
    // Subtracting the largest log keeps both very cold and hot strips finite.
    double largest = Immobile;
    for (std::size_t i = 0; i < sections.size(); ++i) {
        shares[i] = logMobility(sections[i]);
        largest = std::max(largest, shares[i]);
    }
    if (largest == Immobile) {
        std::ranges::fill(shares, 0.0);
        return 0.0;
    }
    double total = 0.0;
    for (double& share : shares) {
        share = core::exact::exp(share - largest);
        total += share;
    }
    const double volume = relaxPressure(drive, pressureDropPaPerM3, logDrive, shared + largest + core::exact::log(total));
    if (volume > 0.0) {
        const double inverse = 1.0 / total;
        for (double& share : shares) share *= inverse;
    } else {
        std::ranges::fill(shares, 0.0);
    }
    return std::copysign(volume, pressureDifferencePa);
}

double advanceFelsicFaceM3(double pressureDifferencePa, double pressureDropPaPerM3,
                           double widthM, double distanceM, double thicknessM,
                           double leftKelvin, double rightKelvin, double seconds) {
    const FelsicFaceSection section{widthM, thicknessM, leftKelvin, rightKelvin};
    double share{};
    return advanceFelsicFaceM3(pressureDifferencePa, pressureDropPaPerM3, distanceM, {&section, 1}, seconds, {&share, 1});
}

} // namespace derivean::petrology
