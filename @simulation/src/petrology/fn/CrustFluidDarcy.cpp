#include "petrology/fn/CrustFluidDarcy.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::petrology {
namespace {

// Lyubetskaya & Ague (2010), Appendix and Table A1, credits/planet.md.
// Linearized saturated storage uses their generous compressibility at
// 600 °C and 0.3 GPa. Darcy transport uses their representative viscosity.
constexpr double FluidCompressibility = 1.2e-9; // 1/Pa
constexpr double FluidViscosity = 1.15e-4;      // Pa s

double verticalResistance(double depthM) {
    // Ingebritsen & Manning (1999), credits/planet.md. Integrate the
    // inverse permeability down the path. Hold k fixed above 1 km.
    constexpr double ReferenceDepthM = 1000.0;
    constexpr double ReferencePermeability = 1e-14; // m² at 1 km
    constexpr double IntegratedExponent = 4.2;      // 1 + 3.2
    const double equivalentM = depthM <= ReferenceDepthM ? depthM : ReferenceDepthM *
        (1.0 + core::exact::expm1(IntegratedExponent * core::exact::log(depthM / ReferenceDepthM)) / IntegratedExponent);
    return (FluidViscosity / ReferencePermeability) * equivalentM;
}

} // namespace

double crustFluidDischargeM3(const CrustFluidPath& path, double stockM3, double seconds) {
    if (!(path.depthM > 0.0 && path.outletAreaM2 > 0.0 && path.hostedRockM3 > 0.0 &&
          path.hydrostaticPa >= 0.0 && path.lithostaticPa > path.hydrostaticPa && seconds > 0.0) ||
        !std::isfinite(path.depthM) || !std::isfinite(path.outletAreaM2) || !std::isfinite(path.hostedRockM3) ||
        !std::isfinite(path.lithostaticPa) || !std::isfinite(stockM3) || !std::isfinite(seconds)) return 0.0;

    // Boussinesq volume. At hydrostatic pressure the connected pore volume
    // is saturated. Extra fluid raises pressure until the lithostatic cap.
    const double hydrostaticM3 = CrustFluidPorosity * path.hostedRockM3;
    const double excessM3 = stockM3 - hydrostaticM3;
    if (excessM3 <= 0.0) return 0.0;
    const double storageM3PerPa = FluidCompressibility * hydrostaticM3;
    const double headPa = path.lithostaticPa - path.hydrostaticPa;
    const double conductanceM3PerPaS = path.outletAreaM2 / verticalResistance(path.depthM);
    if (conductanceM3PerPaS <= 0.0) return 0.0;

    const double compressedM3 = std::min(excessM3, storageM3PerPa * headPa);
    const double overfilledM3 = excessM3 - compressedM3;
    // Extra fluid above the compressed pore capacity supplies the capped
    // rate. After that stock runs out, pore pressure relaxes exponentially.
    if (overfilledM3 > 0.0) {
        const double cappedM3S = conductanceM3PerPaS * headPa;
        const double drawdownS = overfilledM3 / cappedM3S;
        if (seconds <= drawdownS) return std::min(overfilledM3, cappedM3S * seconds);
        seconds -= drawdownS;
    }
    if (compressedM3 <= 0.0) return overfilledM3;
    const double drawdownShare = -core::exact::expm1(-seconds * (conductanceM3PerPaS / storageM3PerPa));
    return std::min(excessM3, overfilledM3 + compressedM3 * drawdownShare);
}

} // namespace derivean::petrology
