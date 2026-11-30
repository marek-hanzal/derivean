#include "sphere/fn/SphereCrust.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "sphere/constant/Crust.hpp"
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
    double remeltedWater = 0.0, founderedWater = 0.0;
    // Reduce local returns before touching the much larger mantle reservoirs.
    double returnedBasalt = 0.0;
    const bool hasLid = !planet.solidLid.empty();
    double lidVolume = 0.0, surfaceArea = 0.0;
    const double seconds = dtYears * JulianYear;
    const double basalViscosity = basalLidViscosity();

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
        if (altered && remelted > 0.0)
            remeltedWater += cutCrustWater(*altered, area, planet.basalt[i], remelted, CrustSide::Base);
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
            if (founderedBasalt > 0.0)
                founderedWater += cutCrustWater(*altered, area, planet.basalt[i], founderedBasalt, CrustSide::Base);
        }
        planet.basalt[i] -= founderedBasalt;
        returnedBasalt += founderedBasalt + founderedResidue;

        if (hasLid) {
            // The conductive root beneath the crust can detach between
            // plate contacts. Only its cold mantle cross-section returns.
            const double crustM = sphereColumnLoadAt(planet, size_t(i)).crustM;
            const double surfaceK = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
            planet.solidLid[i] = float(unstableLidAfter(rigidDepth, crustM,
                                                       PrimordialSolidusK - surfaceK, rootViscosity, seconds));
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
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);
    const double felsicInventory = planet.ledger.initialFelsic + planet.ledger.felsicFromBasalt;
    planet.state.felsicMaturity = felsicInventory > 0.0
        ? std::clamp(planet.ledger.differentiated / felsicInventory, 0.0, 1.0) : 0.0;
}

} // namespace derivean::sim
