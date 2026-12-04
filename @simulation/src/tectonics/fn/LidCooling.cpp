#include "tectonics/fn/LidCooling.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::tectonics {

double lithosphereDepthAt(const rheology::LidState& lid, double lithosphereM, std::size_t cell) {
    return lid.solidLid.empty() ? lithosphereM : double(lid.solidLid[cell]);
}

double unstableLidAfter(double thicknessM, double crustDepthM, double contrastK, double viscosityPaS, double seconds,
                        double chemicalDensityKgM3) {
    const double thickness = std::max(0.0, thicknessM);
    const double crust = std::max(0.0, crustDepthM);
    const double root = thickness - crust;
    if (!(root > 0.0 && contrastK > 0.0 && viscosityPaS > 0.0 && seconds > 0.0) || !std::isfinite(thickness))
        return thickness;

    // Linear geotherm through the lid. Only the colder mantle below the
    // crust supplies the root density contrast (Houseman et al. 1981).
    // Compositional buoyancy enters the Conrad & Molnar (1997) Eq. 61 RT growth rate
    // on the same basis as twice the depth-mean thermal density anomaly.
    const double bareBuoyancy = petrology::MantleDensity * petrology::LithosphereExpansion * contrastK * physics::Gravity / viscosityPaS;
    const double mantleShare = root / thickness;
    const double chemicalRate = 2.0 * chemicalDensityKgM3 * physics::Gravity / viscosityPaS;
    const double buoyancyRate = bareBuoyancy * mantleShare + chemicalRate;
    if (!(buoyancyRate > 0.0)) return thickness;

    // Conrad & Molnar (1997), Eq. 61 and Fig. 12, credits/planet.md.
    // Compare thermal diffusion with RT growth using the full density span.
    constexpr double CriticalRayleigh = 100.0;
    constexpr double NeutralRate = CriticalRayleigh * mantle::SilicateThermalDiffusivity;
    double stableRoot;
    if (chemicalRate == 0.0) {
        const double neutralCube = NeutralRate / bareBuoyancy;
        if (mantleShare * root * root * root <= neutralCube) return thickness;

        // The span diminishes as the root thins. At neutrality, d⁴/(C+d) is
        // neutralCube. Scale by the neutral thickness a of a crust-free lid.
        const double bareRoot = core::approx::cbrt(neutralCube);
        stableRoot = bareRoot;
        if (crust > 0.0 && bareRoot > 0.0) {
            const double cover = crust / bareRoot;
            // The tangent at y=1 and 1+cover^(1/4) both bound the convex root
            // of y⁴-y-cover from above. The original unstable thickness does too.
            double y = std::min({1.0 + cover / 3.0, 1.0 + std::sqrt(std::sqrt(cover)), root / bareRoot});
            for (int i = 0; i < 8; ++i) {
                const double square = y * y;
                const double residual = square * square - y - cover;
                if (residual <= 0.0) break;
                y -= residual / (4.0 * square * y - 1.0);
            }
            stableRoot *= y;
        }
    } else {
        if (buoyancyRate * root * root * root <= NeutralRate) return thickness;
        // Freeze the composition at its representative pressure for this step.
        // The positive Rayleigh number increases strictly monotonically with root thickness;
        // safeguarded Newton converges to machine precision in ~5-6 steps vs 32 bisections.
        double low = 0.0, high = root;
        double d = (bareBuoyancy + chemicalRate > 0.0)
            ? std::clamp(core::approx::cbrt(NeutralRate / (bareBuoyancy + chemicalRate)), 0.0, root)
            : 0.5 * root;
        for (int i = 0; i < 32; ++i) {
            const double invDen = 1.0 / (crust + d);
            const double d2 = d * d;
            const double d3 = d2 * d;
            const double rate = bareBuoyancy * d * invDen + chemicalRate;
            const double f = rate * d3 - NeutralRate;
            if (f <= 0.0) low = d;
            else high = d;
            if (high - low <= 1.0e-12 * root) break;
            const double df = d2 * (bareBuoyancy * d * (4.0 * crust + 3.0 * d) * invDen * invDen + 3.0 * chemicalRate);
            if (df > 0.0) {
                const double step = f / df;
                if (f > 0.0 && step <= 1.0e-12 * root) break;
                const double next = d - step;
                d = (next > low && next < high) ? next : std::midpoint(low, high);
            } else {
                d = std::midpoint(low, high);
            }
        }
        stableRoot = high;
    }
    const double excess = root - stableRoot;
    if (excess <= 0.0) return thickness;

    // Viscous Rayleigh-Taylor growth rate prefactor C ~ 0.15 for a cold boundary
    // layer over a viscous mantle half-space (Houseman & Molnar 1997; Conrad &
    // Molnar 1997). Hold the sinking coefficient fixed and integrate x' = -C * Δρ g x² / η.
    constexpr double ViscousRtPrefactor = 0.15;
    const double remaining = excess / (1.0 + ViscousRtPrefactor * buoyancyRate * excess * seconds);
    return std::min(thickness, crust + stableRoot + remaining);
}

void stepLid(const LidStepView& view, std::size_t cell, double surfaceKelvin, double energyJm2,
             double seconds, double localMantleKelvin, double plumeExcessK) {
    if (seconds <= 0.0 || view.lid.solidLid.empty()) return;
    // Open magma ocean: Stefan freezing removes both latent heat of fusion and
    // sensible cooling of the newly solidified crust (Turcotte & Schubert 2014, §4.18).
    // Once sealed, lithospheric thickening cools already-solid asthenosphere using the
    // actual local mantle base temperature capped at PrimordialSolidusK, while genuine
    // hot mantle plumes (lateral excess > +80 K above ambient Tp) thermally erode the
    // lithospheric root from below (Davies 1994; Sleep 1994), enabling continental rifting.
    const double baseKelvin = std::min(petrology::PrimordialSolidusK, std::max(surfaceKelvin, localMantleKelvin));
    const double deltaK = baseKelvin - surfaceKelvin;
    const double coolingEnergy = view.magmaOceanClosed
        ? petrology::MantleDensity * (0.5 * petrology::SilicateHeatCapacity * std::max(50.0, deltaK))
        : petrology::MantleDensity * (petrology::SilicateFusionJkg + 0.5 * petrology::SilicateHeatCapacity * std::max(0.0, deltaK));
    const double conduction = petrology::SilicateConductivity * deltaK;
    const double thickness = view.lid.solidLid[cell];
    double plumeErosionJm2 = 0.0;
    if (view.magmaOceanClosed && plumeExcessK > mantle::MantlePlumeExcessK && thickness > 0.0) {
        const double activeExcessK = plumeExcessK - mantle::MantlePlumeExcessK;
        const double viscScale = std::max(0.05, core::approx::cbrt(mantle::mantleSolidViscosityRatio(localMantleKelvin)));
        constexpr double PlumeBoundaryM = 5'000.0; // Davies (1994); Sleep (1994) impinging plume-head TBL
        const double plumeFluxWm2 = petrology::SilicateConductivity * activeExcessK / (PlumeBoundaryM * viscScale);
        plumeErosionJm2 = plumeFluxWm2 * seconds;
    }
    // Magmatic emplacement already heats and remelts its local host stock.
    // The cooling heat that reached the surface bypasses this Stefan front.
    const double mantleHeat = (energyJm2 + plumeErosionJm2) / coolingEnergy;
    const double frozenArea = seconds * conduction / coolingEnergy;
    double next;
    if (frozenArea > 0.0) {
        const double hEq = mantleHeat > 0.0 ? frozenArea / mantleHeat : 0.0;
        const double tau = (mantleHeat > 0.0 && std::isfinite(hEq) && hEq > 0.0) ? mantleHeat / hEq : 0.0;
        if (!(mantleHeat > 0.0) || !std::isfinite(hEq) || !(tau > 0.0)) {
            // Exact integral of H * dH/dt = c (Turcotte & Schubert 2014 §4.18): H = sqrt(H_0^2 + 2 c dt).
            next = std::sqrt(thickness * thickness + 2.0 * frozenArea);
        } else if (thickness < hEq) {
            // Exact analytical integral of dH/dt = c/H - q formulated in d(s) = s + expm1(-s) = d0 + tau
            // (zero cancellation for tiny u0 or tau, quadratic convergence from asymptotic guess).
            const double u0 = thickness / hEq;
            const double d0 = u0 < 1.0e-4
                ? u0 * u0 * (0.5 + u0 * (1.0 / 3.0 + u0 * (0.25 + 0.2 * u0)))
                : -core::exact::log1p(-u0) - u0;
            const double target = d0 + tau;
            if (target > 40.0) {
                next = hEq;
            } else {
                double s = target < 1.0 ? (std::sqrt(2.0 * target) + target / 3.0) : (1.0 + target);
                for (int it = 0; it < 8; ++it) {
                    const double dVal = s < 1.0e-2
                        ? s * s * (0.5 + s * (-1.0 / 6.0 + s * (1.0 / 24.0 + s * (-1.0 / 120.0 + s * (1.0 / 720.0 - s / 5040.0)))))
                        : s + core::exact::expm1(-s);
                    const double df = -core::exact::expm1(-s);
                    if (!(df > 0.0)) break;
                    const double delta = (dVal - target) / df;
                    s = std::max(0.0, s - delta);
                    if (std::abs(delta) <= 1.0e-14 * (1.0 + s)) break;
                }
                next = hEq * (-core::exact::expm1(-s));
            }
        } else if (thickness > hEq) {
            const double w0 = thickness / hEq - 1.0;
            if (!std::isfinite(w0) || !(w0 > 0.0)) {
                next = std::max(hEq, thickness - mantleHeat);
            } else {
                const double s0 = core::exact::log(w0);
                const double rhs = s0 + w0 - tau;
                if (rhs < -40.0) {
                    next = rhs < -700.0 ? hEq : hEq * (1.0 + core::exact::exp(rhs));
                } else {
                    const double sInit = rhs > 1.0
                        ? core::exact::log(rhs)
                        : rhs - core::exact::exp(std::min(0.0, rhs));
                    double s = std::clamp(std::min(s0, sInit), -700.0, 700.0);
                    for (int it = 0; it < 8; ++it) {
                        const double e = core::exact::exp(s);
                        const double delta = (s + e - rhs) / (1.0 + e);
                        s = std::clamp(s - delta, -700.0, 700.0);
                        if (std::abs(delta) <= 1.0e-14 * (1.0 + std::abs(s))) break;
                    }
                    next = hEq * (1.0 + core::exact::exp(s));
                }
            }
        } else {
            next = hEq;
        }
    } else {
        const double heatedLid = std::sqrt(std::max(0.0, thickness * thickness + 2.0 * frozenArea));
        // Basal cooling can build an existing front. An open hot surface
        // cannot nucleate a surface lid from cooling below it alone.
        next = heatedLid > 0.0 ? std::max(0.0, heatedLid - mantleHeat) : 0.0;
    }

    view.lid.solidLid[cell] = float(next);
    const double solidDepth = view.lid.solidLid[cell];
    // Total remelting into open magma wipes mechanical fault memory; conductive basal
    // thickening at the bottom of a solid plate preserves shallow brittle rift/ridge damage.
    if (!view.tectonics.damage.empty() && solidDepth <= 0.0) {
        view.tectonics.damage[cell] = 0.0f;
    }
    if (view.tectonics.faultPlasticSlipM.size() == std::size_t(view.grid.cells) && solidDepth <= 0.0) {
        view.tectonics.faultPlasticSlipM[cell] = 0.0f;
    }
    // Quench a finite local mafic liquid stock. Only growth of the solid lid
    // can crystallize more of it, and it never supplies later ridge eruptions.
    const double addedM = std::max(0.0, solidDepth - thickness);
    const double frozen = std::min(view.crust.primordialMafic[cell], view.grid.area[cell] * addedM);
    const double oldBasalt = view.crust.basalt[cell];
    view.crust.primordialMafic[cell] -= frozen;
    view.crust.basalt[cell] += frozen;
    if (frozen > 0.0) view.crust.crustAge[cell] *= float(oldBasalt / view.crust.basalt[cell]);
}

} // namespace derivean::tectonics
