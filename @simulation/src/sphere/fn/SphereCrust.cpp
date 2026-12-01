#include "sphere/fn/SphereCrust.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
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
#include <utility>
#include <vector>

namespace derivean::sim {

void remeltOpenCrust(SpherePlanet& planet) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        if (lithosphereDepthAt(planet, size_t(i)) > 0.0) continue;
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

void exchangeSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasLid = !planet.solidLid.empty();
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasMantleTemp = !planet.mantleTemp.empty();
    const bool hasDamage = !planet.tectonics.damage.empty();
    const double seconds = dtYears * JulianYear;
    const double basalViscosity = basalLidViscosity();
    const bool hasLocalWater = !planet.marineCellM3.empty();
    const bool liquidSurface = planet.surfaceWater > 0.0 && planet.surfaceKelvin < planet.state.boilingKelvin;
    const bool placeWater = liquidSurface && hasLocalWater;
    // Metamorphic greenschist->amphibolite->granulite/eclogite dehydration expels ~94%
    // of bound crustal H2O upward before basalt reaches basal remelting or foundering
    // temperatures (Hacker et al. 2003; van Keken et al. 2011).
    constexpr double DewaterSurfaceShare = 0.94;
    constexpr double heatDiffusivity = 1.0e-6;
    constexpr double basalLayer = 8000.0;
    constexpr double meltRate = heatDiffusivity * JulianYear / (basalLayer * basalLayer);
    const double meltFraction = -exact::expm1(-dtYears * meltRate);
    const double buriedExpelShare = -exact::expm1(-dtYears / (25.0 * Myr));

    constexpr int BlockSize = 2048;
    const int blockCount = (n + BlockSize - 1) / BlockSize;
    struct BlockResult {
        double remeltedWater{};
        double founderedWater{};
        double dewateredSurface{};
        double returnedBasalt{};
        double lidVolume{};
        double surfaceArea{};
        std::vector<std::pair<size_t, double>> surfaceWater;
    };
    std::vector<BlockResult> results(static_cast<size_t>(blockCount));

    const auto processBlocks = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& res = results[size_t(b)];
            const int first = b * BlockSize;
            const int last = std::min(first + BlockSize, n);
            for (int i = first; i < last; ++i) {
                const size_t idx = size_t(i);
                const double area = grid.area[idx];
                const auto column = sphereColumnLoadAt(planet, idx);
                const double rigidDepth = lithosphereDepthAt(planet, idx);
                const double basaltM = planet.basalt[idx] / area;
                const double hotRoot = std::clamp(column.basaltBaseM - rigidDepth, 0.0, basaltM);
                const double remelted = std::min(planet.basalt[idx], area * hotRoot * meltFraction);
                auto* altered = hasAltered ? &planet.alteredCrust[idx] : nullptr;
                double localSurfaceWater = 0.0;
                if (altered && remelted > 0.0) {
                    const double w = cutCrustWater(*altered, area, planet.basalt[idx], remelted, CrustSide::Base);
                    localSurfaceWater += w * DewaterSurfaceShare;
                    res.remeltedWater += w * (1.0 - DewaterSurfaceShare);
                }
                planet.basalt[idx] -= remelted;
                res.returnedBasalt += remelted;

                // Garnet-granulite / eclogite densification in mafic lower crust begins
                // above ~1.15 GPa (~39 km; Green & Ringwood 1967; Ito & Kennedy 1971; Jull & Kelemen 2001).
                constexpr double transitionPressure = 1.15e9; // Pa
                const double residue = altered ? altered->residue : 0.0;
                const double basaltBasePressure = sphereSurfaceOverburden(planet, idx)
                    + Gravity * (column.basaltBaseLoadKgM2 - BasaltDensity * remelted / area);
                const double denseBasalt = std::clamp((basaltBasePressure - transitionPressure) / (Gravity * BasaltDensity),
                                                      0.0, planet.basalt[idx] / area);
                const double unstableRoot = residueVolume(residue + denseBasalt * area) / area;
                const double mTemp = hasMantleTemp ? double(planet.mantleTemp[idx]) : 0.0;
                const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
                const double rootViscosity = basalViscosity * mantleSolidViscosityRatio(ambientK);
                const double rootRate = (ResidualDensity - MantleDensity) * Gravity * unstableRoot * JulianYear / rootViscosity;
                const double detached = unstableRoot > 0.0 ? -exact::expm1(-dtYears * rootRate) : 0.0;
                const double founderedResidue = residue * detached;
                const double founderedBasalt = denseBasalt * area * detached;
                const double surfaceK = planet.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
                if (altered) {
                    altered->residue -= founderedResidue;
                    if (founderedBasalt > 0.0) {
                        const double w = cutCrustWater(*altered, area, planet.basalt[idx], founderedBasalt, CrustSide::Base);
                        localSurfaceWater += w * DewaterSurfaceShare;
                        res.founderedWater += w * (1.0 - DewaterSurfaceShare);
                    }
                    if (altered->buriedWater > 0.0 && rigidDepth > 0.0) {
                        const double spanK = std::max(1.0, PrimordialSolidusK - surfaceK);
                        const double coverM = (planet.felsic[idx] + sedimentVolume(planet, idx)) / area;
                        // Upper amphibolite stability reaches ~800 °C (1073.15 K; Rapp & Watson
                        // 1995; Palin et al. 2016), so normal ~30 km oceanic crust dehydrates
                        // before melting while thickened (>36 km) Archean plateaus carry bound
                        // water into the >= 0.72 GPa TTG partial-melting window.
                        const double amphDepth = rigidDepth * std::clamp((1073.15 - surfaceK) / spanK, 0.0, 1.0);
                        const double buriedBasaltM = std::max(0.0,
                            std::min(planet.basalt[idx] / area, std::max(0.0, amphDepth - coverM)) - CrustHydrationDepthM);
                        constexpr double AmphiboliteWaterFraction = 0.008;
                        double maxBuriedWater = buriedBasaltM * area * (BasaltDensity * AmphiboliteWaterFraction / LiquidEquivalentDensity);
                        const double dmg = hasDamage ? std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0) : 0.0;
                        const double bendShare = std::clamp((dmg - 0.35) / 0.65, 0.0, 1.0);
                        if (bendShare > 0.0 && rigidDepth >= 35'000.0 && planet.felsic[idx] / area < 8'000.0
                            && planet.basalt[idx] / area > CrustHydrationDepthM) {
                            const double serpDepth = rigidDepth * std::clamp((673.15 - surfaceK) / spanK, 0.0, 1.0);
                            const double bendRoom = std::min(std::max(0.0, serpDepth - coverM - CrustHydrationDepthM), 3'000.0 * bendShare);
                            constexpr double SerpentiniteWaterFraction = 0.020;
                            maxBuriedWater = std::max(maxBuriedWater,
                                bendRoom * area * (MantleDensity * SerpentiniteWaterFraction / LiquidEquivalentDensity));
                        }
                        if (altered->buriedWater > maxBuriedWater) {
                            const double excess = altered->buriedWater - maxBuriedWater;
                            const double expelled = excess * buriedExpelShare;
                            altered->buriedWater -= expelled;
                            localSurfaceWater += expelled;
                        }
                    }
                }
                if (localSurfaceWater > 0.0) {
                    res.dewateredSurface += localSurfaceWater;
                    if (placeWater) res.surfaceWater.emplace_back(idx, localSurfaceWater);
                }
                planet.basalt[idx] -= founderedBasalt;
                res.returnedBasalt += founderedBasalt + founderedResidue;

                const double felsicM = planet.felsic[idx] / area;
                if (hasLid) {
                    const double crustM = std::max(0.0, column.crustM - (remelted + founderedBasalt + residueVolume(founderedResidue)) / area);
                    const double cratonShare = std::clamp((felsicM - 15'000.0) / 17'000.0, 0.0, 1.0);
                    const double effectiveContrast = std::max(0.0, (PrimordialSolidusK - surfaceK) * (1.0 - 0.65 * cratonShare));
                    const double lidVisc = lidRootViscosity(cratonShare) * mantleSolidViscosityRatio(ambientK);
                    planet.solidLid[idx] = float(unstableLidAfter(rigidDepth, crustM,
                                                                   effectiveContrast, lidVisc, seconds));
                    res.lidVolume += area * planet.solidLid[idx];
                    res.surfaceArea += area;
                }
                const bool hasSupport = hasLid ? planet.solidLid[idx] > 0.0f : planet.basalt[idx] + planet.felsic[idx] > 0.0;
                if (!hasSupport) planet.tectonics.damage[idx] = 0.0f;
                if (planet.magmaShare[idx] > 0.35) planet.basement[idx] = Basement::Primordial;
                else if (planet.basement[idx] == Basement::Arc && planet.meltTime[idx] == float(planet.time)) continue;
                else if (felsicM > 8000.0 && planet.divergence[idx] < -1.0e-8) planet.basement[idx] = Basement::Orogen;
                else planet.basement[idx] = felsicM > 8000.0 ? Basement::Craton : Basement::Oceanic;
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, processBlocks);
    else processBlocks(0, blockCount);

    double remeltedWater = 0.0, founderedWater = 0.0, dewateredSurface = 0.0;
    double returnedBasalt = 0.0, lidVolume = 0.0, surfaceArea = 0.0;
    for (const auto& res : results) {
        remeltedWater += res.remeltedWater;
        founderedWater += res.founderedWater;
        dewateredSurface += res.dewateredSurface;
        returnedBasalt += res.returnedBasalt;
        lidVolume += res.lidVolume;
        surfaceArea += res.surfaceArea;
        for (const auto& [cell, w] : res.surfaceWater) placeSphereSurfaceWater(planet, cell, w);
    }
    if (hasLid) planet.state.lithosphereM = lidVolume / surfaceArea;
    planet.ledger.interiorBasalt += returnedBasalt;
    releaseBoundWater(planet, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);
}

} // namespace derivean::sim
