#pragma once

namespace derivean::petrology {

inline constexpr double CrustFluidPorosity = 5.0e-4; // connected reference porosity, Lyubetskaya & Ague (2010), Table A1

struct CrustFluidPath {
    double depthM{}, outletAreaM2{}, hostedRockM3{};
    double hydrostaticPa{}, lithostaticPa{}; // evaluated at the donor, with the same outlet pressure
};

// Volume at the common liquid-equivalent density. The path's host and
// stock cover the same connected portion of the resolved rock interval.
double crustFluidDischargeM3(const CrustFluidPath&, double stockM3, double seconds);

} // namespace derivean::petrology
