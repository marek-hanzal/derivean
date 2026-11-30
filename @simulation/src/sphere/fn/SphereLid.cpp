#include "sphere/fn/SphereLid.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

double lithosphereDepthAt(const SpherePlanet& planet, size_t cell) {
    return planet.solidLid.empty() ? planet.state.lithosphereM : planet.solidLid[cell];
}

double unstableLidAfter(double thicknessM, double crustDepthM, double contrastK, double viscosityPaS, double seconds) {
    const double thickness = std::max(0.0, thicknessM);
    const double crust = std::max(0.0, crustDepthM);
    const double root = thickness - crust;
    if (!(root > 0.0 && contrastK > 0.0 && viscosityPaS > 0.0 && seconds > 0.0) || !std::isfinite(thickness))
        return thickness;

    // Linear geotherm through the lid. Only the colder mantle below the
    // crust supplies the root density contrast (Houseman et al. 1981).
    const double bareBuoyancy = MantleDensity * LithosphereExpansion * contrastK * Gravity / viscosityPaS;
    const double mantleShare = root / thickness;
    const double buoyancyRate = bareBuoyancy * mantleShare;
    if (!(buoyancyRate > 0.0)) return thickness;

    // Conrad & Molnar (1997), Eq. 61 and Fig. 12, credits/planet.md.
    // Compare thermal diffusion with RT growth using the full density span.
    constexpr double CriticalRayleigh = 100.0;
    constexpr double ThermalDiffusivity = 1e-6; // m²/s in silicate rock
    const double neutralCube = CriticalRayleigh * ThermalDiffusivity / bareBuoyancy;
    if (mantleShare * root * root * root <= neutralCube) return thickness;

    // The span diminishes as the root thins. At neutrality, d⁴/(C+d) is
    // neutralCube. Scale by the neutral thickness a of a crust-free lid.
    const double bareRoot = exact::cbrt(neutralCube);
    double stableRoot = bareRoot;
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
    const double excess = root - stableRoot;
    if (excess <= 0.0) return thickness;

    // The initial depth-mean contrast is half the span. Hold the sinking
    // rate coefficient fixed and integrate x' = -Δρ g x² / η.
    const double remaining = excess / (1.0 + 0.5 * buoyancyRate * excess * seconds);
    return std::min(thickness, crust + stableRoot + remaining);
}

void stepSphereLid(SpherePlanet& planet, size_t cell, double surfaceKelvin, double energyJm2, double seconds) {
    if (seconds <= 0.0 || planet.solidLid.empty()) return;
    // Stefan boundary: conduction through the lid removes both latent heat
    // and the sensible heat of cooling the newly frozen rock (Turcotte & Schubert 2014, §4.18).
    // At deltaK == 0 this reduces strictly to pure fusion enthalpy.
    const double deltaK = PrimordialSolidusK - surfaceKelvin;
    const double fusionEnergy = SilicateDensity * (SilicateFusionJkg + 0.5 * SilicateHeatCapacity * std::max(0.0, deltaK));
    const double conduction = SilicateConductivity * deltaK;
    const double thickness = planet.solidLid[cell];
    // Magmatic emplacement already heats and remelts its local host stock.
    // The cooling heat that reached the surface bypasses this Stefan front.
    const double mantleHeat = energyJm2 / fusionEnergy;
    const double netThickness = thickness - mantleHeat;
    const double frozenArea = seconds * conduction / fusionEnergy;
    double next;
    if (frozenArea > 0.0) {
        // Positive root of the implicit thickness equation H - H₀ = a/H - b.
        const double discriminant = std::sqrt(netThickness * netThickness + 4.0 * frozenArea);
        next = netThickness >= 0.0 ? 0.5 * (netThickness + discriminant)
                                 : 2.0 * frozenArea / (discriminant - netThickness);
    } else {
        const double heatedLid = std::sqrt(std::max(0.0, thickness * thickness + 2.0 * frozenArea));
        // Basal cooling can build an existing front. An open hot surface
        // cannot nucleate a surface lid from cooling below it alone.
        next = heatedLid > 0.0 ? std::max(0.0, heatedLid - mantleHeat) : 0.0;
    }

    planet.solidLid[cell] = float(next);
    const double solidDepth = planet.solidLid[cell];
    // Freshly frozen lid has no inherited deformation. Retreat removes the
    // same share of support and its history, up to complete remelting.
    if (!planet.tectonics.damage.empty()) {
        if (solidDepth <= 0.0) planet.tectonics.damage[cell] = 0.0f;
        else if (solidDepth > thickness) planet.tectonics.damage[cell] *= float(thickness / solidDepth);
    }
    // Quench a finite local mafic liquid stock. Only growth of the solid lid
    // can crystallize more of it, and it never supplies later ridge eruptions.
    const double addedM = std::max(0.0, solidDepth - thickness);
    const double frozen = std::min(planet.primordialMafic[cell], planet.grid->area[cell] * addedM);
    const double oldBasalt = planet.basalt[cell];
    planet.primordialMafic[cell] -= frozen;
    planet.basalt[cell] += frozen;
    if (frozen > 0.0) planet.crustAge[cell] *= float(oldBasalt / planet.basalt[cell]);
}

} // namespace derivean::sim
