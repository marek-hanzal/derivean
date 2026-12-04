#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::impacts {

ImpactEnvironment impactEnvironment(const ImpactView& view, size_t cell) {
    const double height = ocean::exposedSurfaceAt(view.ocean, view.topography.elevation, view.hydrology.freshwaterLevel, cell);
    const size_t n = view.grid ? size_t(view.grid->cells) : 0;
    const double mTemp = view.mantleTemp.size() == n ? double(view.mantleTemp[cell]) : 0.0;
    const double tempK = std::max(100.0, view.climate.surfaceKelvin + view.surfaceThermalResponse * mTemp);
    // Atmospheric mean molar mass from N2 + CO2 + O2 + uncondensed H2O vapour (Pa -> bar).
    constexpr double GasConstant = 8.314462618;
    constexpr double N2BackgroundBar = 0.78;
    const double pTotalBar = std::max(1.0e-6, view.surfacePressurePa * 1.0e-5);
    const double pCo2 = std::max(0.0, view.co2Bar);
    const double pO2 = std::max(0.0, view.oxygenBar);
    const double pN2 = std::min(N2BackgroundBar, std::max(0.0, pTotalBar - pCo2 - pO2));
    const double pH2o = std::max(0.0, pTotalBar - pCo2 - pO2 - pN2);
    const double pSum = std::max(1.0e-9, pN2 + pCo2 + pO2 + pH2o);
    const double molarMass = (pN2 * 0.028013 + pCo2 * 0.044010 + pO2 * 0.031999 + pH2o * 0.018015) / pSum;
    const double scaleHeight = std::clamp((GasConstant * tempK) / (molarMass * physics::Gravity), 1000.0, 60000.0);
    const double pressure = view.surfacePressurePa *
        core::exact::exp((weather::weatherDatum(view.climate) - height) / scaleHeight);

    // Sample exposed upper-crust rock density (top ~15 km excavation column: sediment / felsic / basalt).
    double rockDensity = 2700.0;
    if (view.grid && cell < n && view.crust.felsic.size() == n && view.crust.basalt.size() == n) {
        const double area = view.grid->area[cell];
        const double sedM = view.crust.sediment.size() == n ? tectonics::sedimentVolume(view.crust, cell) / area : 0.0;
        const double felM = view.crust.felsic[cell] / area;
        const double basM = view.crust.basalt[cell] / area;
        constexpr double SampleDepthM = 15'000.0;
        const double useSed = std::min(sedM, SampleDepthM);
        const double useFel = std::min(felM, std::max(0.0, SampleDepthM - useSed));
        const double useBas = std::min(basM, std::max(0.0, SampleDepthM - useSed - useFel));
        const double tot = useSed + useFel + useBas;
        if (tot > 1.0)
            rockDensity = (useSed * petrology::SedimentDensity + useFel * petrology::FelsicDensity + useBas * petrology::BasaltDensity) / tot;
    }
    return {
        .airDensityKgM3 = pressure / (physics::Gravity * scaleHeight),
        .scaleHeightM = scaleHeight,
        .rockDensityKgM3 = rockDensity,
        .gravityMs2 = physics::Gravity,
        .waterDepthM = height - view.topography.elevation[cell],
    };
}

ImpactSummary summarizeImpacts(const ImpactView& view, const std::vector<ImpactEvent>& events, geometry::Vec3 unitDir) {
    ImpactSummary sum{};
    sum.preservedCraters = int(view.impacts.craters.size());
    sum.activeBolides = int(events.size());
    const geometry::Vec3 u = normalized(unitDir);
    for (const ImpactCrater& c : view.impacts.craters) {
        const double cd = std::clamp(dot(u, c.unitDir), -1.0, 1.0);
        const double r = core::exact::acos(cd) * geometry::PlanetRadius;
        const double distKm = r * 0.001;
        if (distKm < sum.nearestCraterKm) {
            sum.nearestCraterKm = distKm;
            sum.nearestCraterDiamKm = (2.0 * c.radiusM) * 0.001;
            sum.nearestCraterAgeMyr = std::max(0.0, view.time - c.formedAtYears) * 1.0e-6;
            sum.nearestCraterFreshness = c.freshness;
            sum.nearestCraterAngleDeg = c.impactAngleDeg;
            sum.nearestCraterEllipticity = c.ellipticity;
            double rhoEll = c.radiusM > 1.0 ? (r / c.radiusM) : 1e9;
            const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
            if (c.radiusM > 1.0 && length(fwd) > 0.5 && r > 1.0) {
                const geometry::Vec3 side = cross(c.unitDir, fwd);
                const geometry::Vec3 radDir = projectTangent(u - c.unitDir * cd, c.unitDir);
                const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
                const double aSemi = c.radiusM * std::sqrt(ell);
                const double bSemi = c.radiusM / std::sqrt(ell);
                const double xPar = r * dot(radDir, fwd);
                const double xPerp = r * dot(radDir, side);
                rhoEll = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
            }
            sum.insideCrater = rhoEll <= 1.15;
        }
    }
    return sum;
}

} // namespace derivean::impacts
