#include "sphere/fn/SphereCrust.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

void remeltOpenCrust(SpherePlanet& planet) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        if (lithosphereDepthAt(planet, size_t(i)) > 0.0) continue;
        // With no solid lid the column rejoins the melt reservoir, keeping
        // its lithological inventory even when the last rigid cell is lost.
        returnedBasalt += planet.basalt[i] + planet.basaltSediment[i];
        returnedFelsic += planet.felsic[i] + planet.sediment[i];
        if (!planet.alteredCrust.empty()) {
            auto& altered = planet.alteredCrust[i];
            returnedBasalt += altered.residue;
            dissolvedWater += altered.shallowWater + altered.buriedWater;
            altered = {};
        }
        planet.basalt[i] = planet.basaltSediment[i] = planet.felsic[i] = planet.sediment[i] = 0.0;
        planet.crustAge[i] = planet.tectonics.damage[i] = 0.0f;
    }
    planet.ledger.interiorBasalt += returnedBasalt;
    planet.ledger.interiorFelsic += returnedFelsic;
    releaseBoundWater(planet, dissolvedWater, CrustWaterDestination::MantleMelt);
}

void exchangeSphereCrust(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    double remeltedWater = 0.0, founderedWater = 0.0, dewateredSurface = 0.0;
    // Reduce local returns before touching the much larger mantle reservoirs.
    double returnedBasalt = 0.0;
    const bool hasLid = !planet.solidLid.empty();
    double lidVolume = 0.0, surfaceArea = 0.0;
    const double seconds = dtYears * JulianYear;
    const double basalViscosity = basalLidViscosity();
    const bool hasLocalWater = !planet.marineCellM3.empty();
    const bool liquidSurface = planet.surfaceWater > 0.0 && planet.surfaceKelvin < planet.state.boilingKelvin;
    // Metamorphic greenschist->amphibolite->granulite/eclogite dehydration expels ~94%
    // of bound crustal H2O upward before basalt reaches basal remelting or foundering
    // temperatures (Hacker et al. 2003; van Keken et al. 2011).
    constexpr double DewaterSurfaceShare = 0.94;

    for (int i = 0; i < n; ++i) {
        const double area = grid.area[i];
        const auto column = sphereColumnLoadAt(planet, size_t(i));
        // Early high heat flow keeps the rigid lid shallow. Material
        // buried below it returns to the hot reservoir as the root reheats.
        // A conductive 8 km basal layer at κ=10⁻⁶ m²/s sets the lag
        // (Turcotte & Schubert 2014, credits/planet.md).
        constexpr double heatDiffusivity = 1.0e-6;
        constexpr double basalLayer = 8000.0;
        const double rigidDepth = lithosphereDepthAt(planet, size_t(i));
        const double basaltM = planet.basalt[i] / area;
        const double hotRoot = std::clamp(column.basaltBaseM - rigidDepth, 0.0, basaltM);
        const double meltRate = heatDiffusivity * JulianYear / (basalLayer * basalLayer);
        const double remelted = std::min(planet.basalt[i], area * hotRoot * -exact::expm1(-dtYears * meltRate));
        auto* altered = planet.alteredCrust.empty() ? nullptr : &planet.alteredCrust[i];
        double localSurfaceWater = 0.0;
        if (altered && remelted > 0.0) {
            const double w = cutCrustWater(*altered, area, planet.basalt[i], remelted, CrustSide::Base);
            localSurfaceWater += w * DewaterSurfaceShare;
            remeltedWater += w * (1.0 - DewaterSurfaceShare);
        }
        planet.basalt[i] -= remelted;
        returnedBasalt += remelted;

        // The pressure transition applies only within the solid mafic
        // layer. Dense residue from earlier melting can already founder.
        // Kay & Kay (1993), Jull & Kelemen (2001), credits/planet.md.
        constexpr double transitionPressure = 1.55e9; // Pa, reduced mafic transition
        const double residue = altered ? altered->residue : 0.0;
        const double basaltBasePressure = sphereSurfaceOverburden(planet, size_t(i))
            + Gravity * (column.basaltBaseLoadKgM2 - BasaltDensity * remelted / area);
        const double denseBasalt = std::clamp((basaltBasePressure - transitionPressure) / (Gravity * BasaltDensity),
                                              0.0, planet.basalt[i] / area);
        // Compare the compacted thickness of both stocks to the mantle.
        const double unstableRoot = residueVolume(residue + denseBasalt * area) / area;
        // Evaluate the reference resistance at the hot Stefan interface.
        // The surrounding mantle scales the vertical sinking resistance.
        const double ambientK = planet.state.mantlePotentialKelvin
            + (planet.mantleTemp.empty() ? 0.0 : planet.mantleTemp[i]);
        const double rootViscosity = basalViscosity * mantleSolidViscosityRatio(ambientK);
        const double rootRate = (ResidualDensity - MantleDensity) * Gravity * unstableRoot * JulianYear / rootViscosity;
        const double detached = unstableRoot > 0.0 ? -exact::expm1(-dtYears * rootRate) : 0.0;
        const double founderedResidue = residue * detached;
        const double founderedBasalt = denseBasalt * area * detached;
        if (altered) {
            altered->residue -= founderedResidue;
            if (founderedBasalt > 0.0) {
                const double w = cutCrustWater(*altered, area, planet.basalt[i], founderedBasalt, CrustSide::Base);
                localSurfaceWater += w * DewaterSurfaceShare;
                founderedWater += w * (1.0 - DewaterSurfaceShare);
            }
            // Progressive burial metamorphism (greenschist -> amphibolite -> granulite,
            // ~500-750 C; Hacker et al. 2003; Alt et al. 1996) limits deep buried H2O
            // to the amphibolite stability zone (~0.8 wt% below 750 C), returning
            // excess metamorphic fluid upward to the surface/ocean.
            if (altered->buriedWater > 0.0 && rigidDepth > 0.0) {
                const double surfaceK = planet.surfaceKelvin
                    + planet.state.surfaceThermalResponse * (planet.mantleTemp.empty() ? 0.0 : planet.mantleTemp[i]);
                const double spanK = std::max(1.0, PrimordialSolidusK - surfaceK);
                const double coverM = (planet.felsic[i] + sedimentVolume(planet, i)) / area;
                const double amphDepth = rigidDepth * std::clamp((1023.15 - surfaceK) / spanK, 0.0, 1.0);
                const double buriedBasaltM = std::max(0.0,
                    std::min(planet.basalt[i] / area, std::max(0.0, amphDepth - coverM)) - CrustHydrationDepthM);
                constexpr double AmphiboliteWaterFraction = 0.008; // 0.8 wt% H2O (Hacker et al. 2003; Pourteau et al. 2020)
                double maxBuriedWater = buriedBasaltM * area * (BasaltDensity * AmphiboliteWaterFraction / LiquidEquivalentDensity);
                // Cool damaged oceanic lithosphere also stabilizes bend-fault serpentinite
                // below ~673 K (Ranero et al. 2003; Faccenda et al. 2009; van Keken et al. 2011).
                const double dmg = planet.tectonics.damage.empty() ? 0.0
                    : std::clamp(double(planet.tectonics.damage[i]), 0.0, 1.0);
                const double bendShare = std::clamp((dmg - 0.35) / 0.65, 0.0, 1.0);
                if (bendShare > 0.0 && rigidDepth >= 35'000.0 && planet.felsic[i] / area < 8'000.0
                    && planet.basalt[i] / area > CrustHydrationDepthM) {
                    const double serpDepth = rigidDepth * std::clamp((673.15 - surfaceK) / spanK, 0.0, 1.0);
                    const double bendRoom = std::min(std::max(0.0, serpDepth - coverM - CrustHydrationDepthM), 3'000.0 * bendShare);
                    constexpr double SerpentiniteWaterFraction = 0.020;
                    maxBuriedWater = std::max(maxBuriedWater,
                        bendRoom * area * (MantleDensity * SerpentiniteWaterFraction / LiquidEquivalentDensity));
                }
                if (altered->buriedWater > maxBuriedWater) {
                    const double excess = altered->buriedWater - maxBuriedWater;
                    const double expelled = excess * -exact::expm1(-dtYears / (25.0 * Myr));
                    altered->buriedWater -= expelled;
                    localSurfaceWater += expelled;
                }
            }
        }
        if (localSurfaceWater > 0.0) {
            dewateredSurface += localSurfaceWater;
            if (liquidSurface && hasLocalWater) placeSphereSurfaceWater(planet, size_t(i), localSurfaceWater);
        }
        planet.basalt[i] -= founderedBasalt;
        returnedBasalt += founderedBasalt + founderedResidue;

        if (hasLid) {
            // The conductive root beneath the crust can detach between
            // plate contacts. Depleted cratonic keels are compositionally
            // buoyant (Jordan 1978), reducing their effective thermal contrast
            // for Rayleigh-Taylor dripping so continental keels survive.
            const double crustM = sphereColumnLoadAt(planet, size_t(i)).crustM;
            const double surfaceK = planet.surfaceKelvin
                + planet.state.surfaceThermalResponse * (planet.mantleTemp.empty() ? 0.0 : planet.mantleTemp[i]);
            const double cratonShare = std::clamp((planet.felsic[i] / area - 15'000.0) / 17'000.0, 0.0, 1.0);
            const double effectiveContrast = std::max(0.0, (PrimordialSolidusK - surfaceK) * (1.0 - 0.65 * cratonShare));
            planet.solidLid[i] = float(unstableLidAfter(rigidDepth, crustM,
                                                       effectiveContrast, rootViscosity, seconds));
            lidVolume += area * planet.solidLid[i];
            surfaceArea += area;
        }
        const bool hasSupport = hasLid ? planet.solidLid[i] > 0.0f : planet.basalt[i] + planet.felsic[i] > 0.0;
        if (!hasSupport) planet.tectonics.damage[i] = 0.0f;
        const double felsicM = planet.felsic[i] / area;
        if (planet.magmaShare[i] > 0.35) planet.basement[i] = Basement::Primordial;
        else if (planet.basement[i] == Basement::Arc && planet.meltTime[i] == float(planet.time)) continue;
        else if (felsicM > 8000.0 && planet.divergence[i] < -1.0e-8) planet.basement[i] = Basement::Orogen;
        else planet.basement[i] = felsicM > 8000.0 ? Basement::Craton : Basement::Oceanic;
    }
    if (hasLid) planet.state.lithosphereM = lidVolume / surfaceArea;
    planet.ledger.interiorBasalt += returnedBasalt;
    releaseBoundWater(planet, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);
    const double felsicInventory = planet.ledger.initialFelsic + planet.ledger.felsicFromBasalt;
    planet.state.felsicMaturity = felsicInventory > 0.0
        ? std::clamp(planet.ledger.differentiated / felsicInventory, 0.0, 1.0) : 0.0;
}

} // namespace derivean::sim
