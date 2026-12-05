#include "petrology/fn/SedimentCompaction.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::petrology {

SedimentCompactionParams sedimentCompactionParams(double felsicSolidM, double basaltSolidM) {
    const double fel = std::max(0.0, felsicSolidM);
    const double bas = std::max(0.0, basaltSolidM);
    const double solid = fel + bas;
    if (!(solid > 0.0) || !std::isfinite(solid)) {
        return {ShalySandstoneSurfacePorosity, ShalySandstoneCompactionScaleM, FelsicDensity};
    }
    // Linearly blend surface porosity phi_0 and compaction decay c = 1 / z_c by solid volume
    // share, matching Sclater & Christie (1980) Table 2a (shaly sandstone is the exact midpoint
    // in phi_0 and c between sandstone and shale; credits/planet.md).
    const double felsicShare = fel / solid;
    const double basaltShare = bas / solid;
    const double phi0 = felsicShare * SandstoneSurfacePorosity
                      + basaltShare * ShalySandstoneSurfacePorosity;
    const double invScale = felsicShare * (1.0 / SandstoneCompactionScaleM)
                          + basaltShare * (1.0 / ShalySandstoneCompactionScaleM);
    const double grainDensity = (fel * FelsicDensity + bas * BasaltDensity) / solid;
    return {phi0, 1.0 / invScale, grainDensity};
}

double sedimentPorosityAtDepth(double depthM, double surfacePorosity, double compactionScaleM) {
    if (!(surfacePorosity > 0.0) || !(compactionScaleM > 0.0) || !std::isfinite(depthM)) return 0.0;
    const double z = std::max(0.0, depthM);
    const double phi0 = std::clamp(surfacePorosity, 0.0, 0.99);
    return phi0 * core::exact::exp(-z / compactionScaleM);
}

double sedimentLocalBulkDensityKgM3(double depthM, const SedimentCompactionParams& params,
                                    double poreFluidDensityKgM3) {
    const double phi = sedimentPorosityAtDepth(depthM, params.surfacePorosity, params.compactionScaleM);
    const double fluidRho = std::max(0.0, poreFluidDensityKgM3);
    return std::fma(phi, fluidRho - params.grainDensityKgM3, params.grainDensityKgM3);
}

CompactedSediment compactSedimentColumn(double solidThicknessM, const SedimentCompactionParams& params,
                                        double poreFluidDensityKgM3) {
    if (!(solidThicknessM > 0.0) || !std::isfinite(solidThicknessM)) return {};
    const double grainRho = std::max(0.0, params.grainDensityKgM3);
    const double fluidRho = std::max(0.0, poreFluidDensityKgM3);
    const double phi0 = std::clamp(params.surfacePorosity, 0.0, 0.95);
    const double zc = params.compactionScaleM;
    const double solidMass = solidThicknessM * grainRho;
    if (!(phi0 > 0.0) || !(zc > 0.0) || !std::isfinite(zc)) {
        return {solidThicknessM, 0.0, 0.0, grainRho, solidMass, 0.0};
    }

    // Solve F(h) = (h - h_s) + phi_0 * z_c * expm1(-h / z_c) = 0 (Athy 1930; Sclater & Christie 1980).
    // F is strictly increasing and strictly convex on [0, inf), and the initial upper bound
    // h_0 = min(h_s / (1 - phi_0), h_s + phi_0 * z_c) satisfies F(h_0) >= 0, guaranteeing global
    // monotone quadratic Newton-Raphson convergence in 4-6 iterations to machine precision.
    const double invZc = 1.0 / zc;
    const double phi0Zc = phi0 * zc;
    double h = std::min(solidThicknessM / (1.0 - phi0), solidThicknessM + phi0Zc);
    for (int iter = 0; iter < 12; ++iter) {
        const double e = core::exact::expm1(-h * invZc);
        const double f = (h - solidThicknessM) + phi0Zc * e;
        const double df = (1.0 - phi0) - phi0 * e;
        const double dh = f / df;
        h -= dh;
        if (std::abs(dh) <= 1.0e-15 * std::max(1.0, h)) break;
    }

    // Cancellation-free pore height from the exact integral identity h_p = -phi_0 * z_c * expm1(-h / z_c).
    const double poreHeight = std::max(0.0, -phi0Zc * core::exact::expm1(-h * invZc));
    const double compactedH = solidThicknessM + poreHeight;
    const double meanPorosity = compactedH > 0.0 ? std::clamp(poreHeight / compactedH, 0.0, 1.0) : 0.0;
    const double poreWaterMass = poreHeight * fluidRho;
    const double bulkDensity = compactedH > 0.0 ? (solidMass + poreWaterMass) / compactedH : grainRho;
    return {compactedH, poreHeight, meanPorosity, bulkDensity, solidMass, poreWaterMass};
}

CompactedSediment compactSedimentColumn(double felsicSolidM, double basaltSolidM,
                                        double poreFluidDensityKgM3) {
    const double fel = std::max(0.0, felsicSolidM);
    const double bas = std::max(0.0, basaltSolidM);
    const double solid = fel + bas;
    if (!(solid > 0.0) || !std::isfinite(solid)) return {};
    const auto params = sedimentCompactionParams(fel, bas);
    auto out = compactSedimentColumn(solid, params, poreFluidDensityKgM3);
    // Preserve exact two-lithology solid mass sum without intermediate division rounding.
    out.solidMassKgM2 = fel * FelsicDensity + bas * BasaltDensity;
    if (out.compactedThicknessM > 0.0)
        out.bulkDensityKgM3 = (out.solidMassKgM2 + out.poreWaterMassKgM2) / out.compactedThicknessM;
    return out;
}

double sedimentDiagenesisShare(double compactedThicknessM, double compactionScaleM,
                               double thermalDiffusivityM2S, double seconds) {
    if (!(compactedThicknessM > SedimentDiagenesisDepthM) || !(compactionScaleM > 0.0)
        || !(thermalDiffusivityM2S > 0.0) || !(seconds > 0.0))
        return 0.0;
    // C1-smooth burial diagenesis / low-grade metamorphic lithification below SedimentDiagenesisDepthM
    // (4000 m): thermal equilibration across the fixed diagenetic transition horizon z_d^2 / kappa
    // (~0.53 Myr; Turcotte & Schubert 2014 §4.15; Sclater & Christie 1980, credits/planet.md).
    // Scaling by z_d^2 (rather than H^2) keeps deep burial strictly stabilizing against tectonic
    // convergence instead of slowing as 1/H^2 into a runaway unlithified sediment column.
    const double excessM = compactedThicknessM - SedimentDiagenesisDepthM;
    const double progress = -core::exact::expm1(-excessM / compactionScaleM);
    const double condRatePerSec = thermalDiffusivityM2S / (SedimentDiagenesisDepthM * SedimentDiagenesisDepthM);
    const double share = (excessM / compactedThicknessM)
        * (-core::exact::expm1(-progress * condRatePerSec * seconds));
    return std::clamp(share, 0.0, 1.0);
}

} // namespace derivean::petrology
