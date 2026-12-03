// Magmatic emplacement (1026 lines). Mass, enthalpy and volatiles use the same
// column update and share its deterministic reductions.
#include "sphere/fn/SphereHeatPipes.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "material/definition/Basalt.hpp"
#include "material/definition/Granite.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcFractionation.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereCrustMelt.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/fn/SphereMeltSupply.hpp"
#include "planet/type/Planet.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace derivean::sim {
namespace {

// Active mid-ocean ridge / volcanic-arc axial neovolcanic dike-injection zone width
// (1–2 km observed axial zone; Macdonald 1982; Perfit & Chadwick 1998, credits/planet.md),
// keeping axial flux per unit strike length independent of mesh spacing and time-step size.
constexpr double NeovolcanicBeltWidthM = 1'500.0;
// Anhydrous dacitic/rhyolitic melt density at ~950 °C (Bottinga & Weill 1970 Table 3;
// Lange & Carmichael 1987 Table 5, credits/planet.md).
constexpr double SilicicLiquidDensityKgM3 = 2380.0;
// Silicate melt thermal expansion (Lange & Carmichael 1987; Marsh 1989) and roof
// solidification-front crystal-mush viscosities (Marsh 1989; Giordano et al. 2008; Costa et al. 2009).
constexpr double MagmaThermalExpansion = 5.0e-5;       // K^-1
constexpr double BasaltMushViscosityPaS = 1.0e11;      // Pa s, basaltic roof crystal-mush zone
constexpr double FelsicMushViscosityPaS = 1.0e13;      // Pa s, silicic/granitic roof crystal-mush zone
// Lister (1974, Table 1 & §4) submarine thermal-contraction cracking front advance speed (~10 m/yr).
constexpr double HydrothermalCrackSpeedMps = 3.0e-7;   // m/s

// Internal Rayleigh-Bénard Nusselt number for a crustal magma chamber or lava body
// (Priestley 1959; Marsh 1989; Turcotte & Schubert 2014): Nu = max(1, 0.089 * Ra^(1/3)).
double magmaChamberNusselt(double densityKgM3, double deltaTK, double thicknessM, double viscosityPaS) {
    if (!(thicknessM > 0.0) || !(deltaTK > 0.0) || !(viscosityPaS > 0.0)) return 1.0;
    const double ra = (densityKgM3 * physics::Gravity * MagmaThermalExpansion * deltaTK
                       * thicknessM * thicknessM * thicknessM)
                    / (mantle::SilicateThermalDiffusivity * viscosityPaS);
    return std::max(1.0, 0.089 * core::approx::cbrt(ra));
}

size_t buildColumnRoof(double roofM, double sedM, double felsicM, double basaltM,
                       double surfaceKelvin, double lidBaseKelvin, std::array<petrology::DikeRoofLayer, 4>& layers) {
    if (!(roofM > 0.0)) return 0;
    size_t count = 0;
    double cursor = 0.0;
    const auto push = [&](double rawThickness, double density) {
        const double thick = std::min(rawThickness, roofM - cursor);
        if (!(thick > 0.0)) return;
        const double mid = (cursor + 0.5 * thick) / roofM;
        layers[count++] = {thick, density, std::fma(std::clamp(mid, 0.0, 1.0), lidBaseKelvin - surfaceKelvin, surfaceKelvin)};
        cursor += thick;
    };
    push(sedM, petrology::SedimentDensity);
    push(felsicM, petrology::FelsicDensity);
    push(basaltM, petrology::BasaltDensity);
    push(roofM - cursor, mantle::MantleDensity);
    return count;
}

tectonics::MagmaticStock coolStock(tectonics::MagmaticStock& stock, const tectonics::MagmaticStock& incoming,
                        double depth, double surfaceKelvin, double seconds,
                        double solidus = mantle::PrimordialSolidusK, double quenchFactor = 1.0) {
    if (stock.volume <= 0.0 && incoming.volume <= 0.0) {
        stock.water += incoming.water;
        stock.carbonMol += incoming.carbonMol;
        return {};
    }
    // First conductive mode of a layer cooled through its upper face. The
    // Stefan number reduces the rate to pay the silicate latent heat.
    // Submarine / ocean-edge hydrothermal cracking accelerates lava quenching (Lister 1974).
    const double sensible = mantle::SilicateHeatCapacity * std::max(0.0, solidus - surfaceKelvin);
    const double stefan = sensible / (sensible + mantle::SilicateFusionJkg);
    const double mode = std::numbers::pi / (2.0 * depth);
    const double interval = stefan > 0.0
        ? seconds * mantle::SilicateThermalDiffusivity * std::max(1.0, quenchFactor) * stefan * mode * mode
        : 0.0;
    const double cooled = interval > 0.0 ? -core::approx::expm1(-interval) : 0.0;
    // An eruption supplies melt throughout the interval. Integrate uniform
    // input into the decaying stock so it cools for less time than old melt.
    const double arrivingLiquid = interval > 0.0 ? std::min(1.0, cooled / interval) : 1.0;
    const tectonics::MagmaticStock solid{cooled * stock.volume + (1.0 - arrivingLiquid) * incoming.volume,
                              cooled * stock.enthalpy + (1.0 - arrivingLiquid) * incoming.enthalpy};
    stock = {(1.0 - cooled) * stock.volume + arrivingLiquid * incoming.volume,
             (1.0 - cooled) * stock.enthalpy + arrivingLiquid * incoming.enthalpy,
             stock.water + incoming.water,
             stock.carbonMol + incoming.carbonMol};
    return solid;
}

double exsolveWater(tectonics::MagmaticStock& melt, tectonics::MagmaticStock& crystals, double pressure, double density,
                    double partition, bool silicic = false) {
    if (melt.water <= 0.0) return 0.0;
    const auto water = petrology::partitionMagmaticWater(melt.water, melt.volume * density, crystals.volume * density,
                                              pressure, partition, silicic);
    melt.water = water.melt;
    crystals.water = water.rock;
    return water.fluid;
}

double exsolveCarbon(tectonics::MagmaticStock& melt, double pressurePa, double densityKgM3) {
    if (!(melt.carbonMol > 0.0)) return 0.0;
    // CO2 is strongly incompatible in silicate crystals (D ~ 5.5e-4; Rosenthal et al. 2015),
    // so crystallization concentrates dissolved CO2 past pressure-dependent melt saturation
    // (Dixon et al. 1995; Dasgupta & Hirschmann 2010) and exsolves the excess conservatively.
    const double capacity = melt.volume > 0.0
        ? melt.volume * densityKgM3 * petrology::basaltCarbonCapacityMolPerKg(pressurePa)
        : 0.0;
    const double released = std::max(0.0, melt.carbonMol - capacity);
    melt.carbonMol -= released;
    return released;
}

tectonics::MagmaticStock remeltBasalt(const tectonics::MagmaticStock& cooling, double layerVolume, double surfaceKelvin) {
    // Heat below the solidus leaves through the lid. Superheat above it can
    // melt the neighbouring host. Charge the new melt's full enthalpy above
    // the same surface reference as the arriving magma.
    const double rockEnthalpy = petrology::BasaltDensity * (mantle::SilicateFusionJkg
        + mantle::SilicateHeatCapacity * std::max(0.0, mantle::PrimordialSolidusK - surfaceKelvin));
    const double superheat = std::max(0.0, cooling.enthalpy - cooling.volume * rockEnthalpy);
    const double melted = std::min(layerVolume, superheat / rockEnthalpy);
    return {melted, melted * rockEnthalpy};
}

struct MeltTransfer {
    double heatAtSurface{};
    double heatToMantle{};
    double volumeToMantle{};
    double felsicToMantle{};
    double felsicMade{};
    double waterMelted{};
    double waterCrystallized{};
    double waterExsolved{};
    double waterToMantle{};
    double waterInMagma{};
    double carbonExsolved{};
    double carbonToMantle{};
    double carbonInMagma{};
    double ridgeVolume{};
    double arcVolume{};
    double plumeVolume{};
    bool molten{};
};

} // namespace

double magmaticCrustCarbonMol(const planet::Planet& planet) {
    double total = 0.0;
    for (const auto& m : planet.crust.magmaticCrust)
        total += m.intrusion.carbonMol + m.lava.carbonMol + m.felsic.carbonMol;
    return total;
}

void stepSphereHeatPipes(planet::Planet& planet, double dtYears, core::Workers* workers) {
    if (dtYears <= 0.0) return;
    planet.state.heatPipeFlux = 0.0;
    planet.state.magmaExtractionFlux = 0.0;
    planet.state.volcanicExtrusionKgM2s = 0.0;
    planet.state.ridgeMagmaKm3Yr = 0.0;
    planet.state.arcMagmaKm3Yr = 0.0;
    planet.state.plumeMagmaKm3Yr = 0.0;
    planet.volcanism.feed.clear();
    const bool canExtract = planet.state.lithosphereM > 0.0 && planet.ledger.interiorBasalt > 0.0;
    const auto arc = std::exchange(planet.tectonics.arcSupply, {});
    if (!canExtract && planet.crust.magmaticCrust.empty()) return;

    const auto& mantle = planet.mantle;
    const auto& samples = *planet.mantleCellSamples;
    const auto& grid = *planet.grid;
    const int cells = grid.cells;
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const int cellsPerBlock = cells <= 8192 ? 256 : 1024;
    const int blocks = (cells + cellsPerBlock - 1) / cellsPerBlock;
    // Both reductions use fixed spatial blocks and a fixed merge order.
    const auto forBlocks = [&](const auto& work) {
        const auto range = [&](int begin, int end) {
            for (int block = begin; block < end; ++block) {
                const int first = block * cellsPerBlock;
                work(block, first, std::min(first + cellsPerBlock, cells));
            }
        };
        if (workers && blocks > 1) workers->parallelFor(blocks, range);
        else range(0, blocks);
    };
    struct ActiveVolcanicCell {
        int32_t cell{-1};
        uint64_t plumeId{};
        double plumeVolumeM3{};
        double plumeEnthalpyJ{};
        double silicicVolumeM3{};
        double silicicEnthalpyJ{};
    };
    struct HeatPipesWorkspace {
        std::vector<MeltSupply> arrival, demand;
        std::vector<double> arcWaterAbsorbed, waterAtVent, blockErupted;
        std::vector<MeltTransfer> transfers;
        std::vector<std::vector<ActiveVolcanicCell>> blockActive;
    };
    static thread_local HeatPipesWorkspace tlsHp;
    auto& arrival = tlsHp.arrival;
    auto& demand = tlsHp.demand;
    arrival.assign(size_t(cells), MeltSupply{});
    demand.assign(size_t(blocks), MeltSupply{});
    if (canExtract) {
        const double solidMantleMass = mantle::mantleSolidMassKgM2(planet.state.mantlePotentialKelvin) * planetArea;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(planet.ledger.trappedWater * physics::LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        const auto waterLookup = mantle::prepareMantleWaterLookup(mantleWaterFraction);
        const double basaltFraction = mantleBasaltFraction(planet);
        forBlocks([&](int block, int begin, int end) {
            auto& total = demand[block];
            for (int i = begin; i < end; ++i) {
                const auto supply = mantleMeltSupply(planet, i, arc.empty() ? tectonics::ArcSupply{} : arc[i],
                                                     dtYears, &waterLookup, basaltFraction);
                arrival[i] = supply;
                if (supply.magma.volume <= 0.0) {
                    arrival[i].carbonSourceVolume = 0.0;
                    arrival[i].waterSourceVolume = 0.0;
                }
                total.magma.volume += arrival[i].magma.volume;
                total.magma.enthalpy += arrival[i].magma.enthalpy;
                total.waterSourceVolume += arrival[i].waterSourceVolume;
                total.carbonSourceVolume += arrival[i].carbonSourceVolume;
                total.buoyantVolume += arrival[i].buoyantVolume;
                total.buoyantEnthalpy += arrival[i].buoyantEnthalpy;
            }
        });
    }
    MeltSupply requested;
    for (const auto& part : demand) {
        requested.magma.volume += part.magma.volume;
        requested.magma.enthalpy += part.magma.enthalpy;
        requested.waterSourceVolume += part.waterSourceVolume;
        requested.carbonSourceVolume += part.carbonSourceVolume;
        requested.buoyantVolume += part.buoyantVolume;
        requested.buoyantEnthalpy += part.buoyantEnthalpy;
    }
    if (requested.magma.volume <= 0.0 && planet.crust.magmaticCrust.empty()) return;

    const double seconds = dtYears * astronomy::JulianYear;
    // Physical heat-pipe / plume magma advection fraction (Moore & Webb 2013; Lourenço et al. 2020;
    // Davies 1988; Sleep 1990): in a mobile-lid plate regime plumes draw from the bottom-heated CMB
    // heat flux, while in a stagnant/squishy-lid heat-pipe regime magmatic advection competes in
    // parallel with conduction for the total mantle heat flux: f_adv = q_req / (q_avail + q_req).
    // No artificial mantleHeatFlux floor: plume power dies cleanly as mantle heat flux vanishes.
    const double potential = planet.state.mantlePotentialKelvin;
    if (requested.buoyantVolume > 0.0 && requested.buoyantEnthalpy > 0.0) {
        const double mantleFluxW = std::max(0.0, planet.state.mantleHeatFlux);
        const double cmbFluxW = planet.state.cmbHeatFlux > 0.0
            ? std::min(mantleFluxW, planet.state.cmbHeatFlux)
            : mantleFluxW;
        const double availablePlumeFluxW = std::lerp(mantleFluxW, cmbFluxW, mobileLidShareFor(planet));
        const double requestedPlumeFluxW = requested.buoyantEnthalpy / (planetArea * seconds);
        const double maxPlumeFluxW = availablePlumeFluxW > 0.0
            ? availablePlumeFluxW * (requestedPlumeFluxW / (availablePlumeFluxW + requestedPlumeFluxW))
            : 0.0;
        if (requestedPlumeFluxW > maxPlumeFluxW) {
            const double plumeScale = maxPlumeFluxW > 0.0 ? maxPlumeFluxW / requestedPlumeFluxW : 0.0;
            const double cutRatio = 1.0 - plumeScale;
            requested = {};
            forBlocks([&](int block, int begin, int end) {
                auto& total = demand[block];
                total = {};
                for (int i = begin; i < end; ++i) {
                    auto& s = arrival[i];
                    if (s.buoyantVolume > 0.0) {
                        // Scale ONLY the plume stream (volume, enthalpy, water, carbon) so co-located
                        // ridge and arc melts keep their exact physical enthalpy and volatiles.
                        s.magma.volume = std::max(0.0, s.magma.volume - cutRatio * s.buoyantVolume);
                        s.magma.enthalpy = std::max(0.0, s.magma.enthalpy - cutRatio * s.buoyantEnthalpy);
                        s.waterSourceVolume = std::max(0.0, s.waterSourceVolume - cutRatio * s.buoyantWaterSource);
                        s.carbonSourceVolume = std::max(0.0, s.carbonSourceVolume - cutRatio * s.buoyantCarbonSource);
                        s.buoyantVolume *= plumeScale;
                        s.buoyantEnthalpy *= plumeScale;
                        s.buoyantWaterSource *= plumeScale;
                        s.buoyantCarbonSource *= plumeScale;
                    }
                    if (s.magma.volume <= 0.0) {
                        s.waterSourceVolume = 0.0;
                        s.carbonSourceVolume = 0.0;
                    }
                    total.magma.volume += s.magma.volume;
                    total.magma.enthalpy += s.magma.enthalpy;
                    total.waterSourceVolume += s.waterSourceVolume;
                    total.carbonSourceVolume += s.carbonSourceVolume;
                    total.buoyantVolume += s.buoyantVolume;
                    total.buoyantEnthalpy += s.buoyantEnthalpy;
                }
            });
            for (const auto& part : demand) {
                requested.magma.volume += part.magma.volume;
                requested.magma.enthalpy += part.magma.enthalpy;
                requested.waterSourceVolume += part.waterSourceVolume;
                requested.carbonSourceVolume += part.carbonSourceVolume;
                requested.buoyantVolume += part.buoyantVolume;
                requested.buoyantEnthalpy += part.buoyantEnthalpy;
            }
        }
    }

    // Moore and Webb (2013), credits/planet.md. The same finite melt supplies
    // both the volume of incoming rock and the transported heat.
    const double extracted = std::min(planet.ledger.interiorBasalt, requested.magma.volume);
    const double fraction = requested.magma.volume > 0.0 ? extracted / requested.magma.volume : 0.0;
    const double mantleMass = planetArea * (mantle::mantleSolidMassKgM2(potential) + mantle::mantleMeltMassKgM2(potential));
    const double mantleCarbonShare = mantleMass > 0.0
        ? std::min(1.0, fraction * requested.carbonSourceVolume * petrology::BasaltDensity / mantleMass) : 0.0;
    const double drawnCarbon = planet.carbon.mantleMol * mantleCarbonShare;
    const double carbonPerSourceVolume = requested.carbonSourceVolume > 0.0
        ? drawnCarbon / requested.carbonSourceVolume : 0.0;
    const double carbonBeforeMagma = magmaticCrustCarbonMol(planet);
    // Each reacting parcel samples the bulk mantle water concentration.
    // Batch partition weights the processed mass by its local degree of melting.
    const double mantleWaterShare = std::min(1.0, fraction * requested.waterSourceVolume * petrology::BasaltDensity / mantleMass);
    const double drawnDissolved = planet.ledger.dissolvedWater * mantleWaterShare;
    const double drawnTrapped = planet.ledger.trappedWater * mantleWaterShare;
    const double waterPerSourceVolume = requested.waterSourceVolume > 0.0
        ? (drawnDissolved + drawnTrapped) / requested.waterSourceVolume : 0.0;

    // Route slab-released arc water directly into ascending hydrous arc magmas
    // (Grove et al. 2012; Syracuse & Abers 2006) rather than bypassing them straight
    // to surfaceWater. Debit local standing water first; for emergent subaerial arcs
    // whose previous-step slab water ran off into the ocean during basin settling,
    // reclaim conservatively from marineCellM3 so both submarine and Andean arcs
    // receive their actual slab-supplied water while keeping surfaceWater exact.
    auto& arcWaterAbsorbed = tlsHp.arcWaterAbsorbed;
    arcWaterAbsorbed.assign(size_t(cells), 0.0);
    double totalArcWaterAbsorbed = 0.0;
    if (canExtract && planet.ocean.surfaceWater > 0.0) {
        const bool hasLocalMarine = !planet.ocean.marineCellM3.empty();
        const bool hasLocalFresh = !planet.hydrology.freshwaterCellM3.empty();
        double availSurface = planet.ocean.surfaceWater;
        static thread_local std::vector<double> arcShortfall;
        double totalShortfall = 0.0;
        if (hasLocalMarine) arcShortfall.assign(size_t(cells), 0.0);
        for (int i = 0; i < cells; ++i) {
            const double want = fraction * arrival[size_t(i)].arcDissolvedWaterM3;
            if (!(want > 0.0) || !(availSurface > 0.0)) continue;
            const double cappedWant = std::min(want, availSurface);
            double taken = cappedWant;
            if (hasLocalMarine) {
                const double localMarine = planet.ocean.marineCellM3[size_t(i)];
                const double localFresh = hasLocalFresh ? planet.hydrology.freshwaterCellM3[size_t(i)] : 0.0;
                taken = std::min(taken, localMarine + localFresh);
                if (taken > 0.0) {
                    const double fromFresh = std::min(taken, localFresh);
                    const double fromMarine = std::min(localMarine, taken - fromFresh);
                    taken = fromFresh + fromMarine;
                    if (fromFresh > 0.0) {
                        planet.hydrology.freshwaterCellM3[size_t(i)] -= fromFresh;
                        planet.hydrology.freshwaterVolume = std::max(0.0, planet.hydrology.freshwaterVolume - fromFresh);
                    }
                    if (fromMarine > 0.0) planet.ocean.marineCellM3[size_t(i)] -= fromMarine;
                }
                const double miss = cappedWant - taken;
                if (miss > 0.0) {
                    arcShortfall[size_t(i)] = miss;
                    totalShortfall += miss;
                }
            }
            if (taken > 0.0) {
                arcWaterAbsorbed[size_t(i)] = taken;
                availSurface -= taken;
                totalArcWaterAbsorbed += taken;
            }
        }
        if (hasLocalMarine && totalShortfall > 0.0 && availSurface > 0.0) {
            double totalMarine = 0.0;
            int largestCell = -1;
            double largestMarine = 0.0;
            for (int j = 0; j < cells; ++j) {
                const double m = planet.ocean.marineCellM3[size_t(j)];
                if (m > 0.0) {
                    totalMarine += m;
                    if (m > largestMarine) { largestMarine = m; largestCell = j; }
                }
            }
            const double reclaim = std::min({totalShortfall, availSurface, totalMarine});
            if (reclaim > 0.0 && largestCell >= 0) {
                const double marineScale = reclaim / totalMarine;
                double debited = 0.0;
                for (int j = 0; j < cells; ++j) {
                    if (j == largestCell) continue;
                    const double m = planet.ocean.marineCellM3[size_t(j)];
                    if (m > 0.0) {
                        const double cut = std::min(m, m * marineScale);
                        planet.ocean.marineCellM3[size_t(j)] -= cut;
                        debited += cut;
                    }
                }
                const double lastCut = std::min(planet.ocean.marineCellM3[size_t(largestCell)],
                                                std::max(0.0, reclaim - debited));
                planet.ocean.marineCellM3[size_t(largestCell)] -= lastCut;
                debited += lastCut;
                if (debited > 0.0) {
                    const double creditScale = debited / totalShortfall;
                    double credited = 0.0;
                    int lastArc = -1;
                    for (int i = 0; i < cells; ++i) {
                        const double miss = arcShortfall[size_t(i)];
                        if (miss > 0.0) {
                            const double add = miss * creditScale;
                            arcWaterAbsorbed[size_t(i)] += add;
                            credited += add;
                            lastArc = i;
                        }
                    }
                    if (lastArc >= 0) arcWaterAbsorbed[size_t(lastArc)] += (debited - credited);
                    availSurface -= debited;
                    totalArcWaterAbsorbed += debited;
                }
            }
        }
        planet.ocean.surfaceWater -= totalArcWaterAbsorbed;
    }

    const double diffusionDepth = std::sqrt(mantle::SilicateThermalDiffusivity * seconds);
    planet.crust.magmaticCrust.resize(cells);
    if (extracted > 0.0) planet.volcanism.feed.resize(cells);
    if (planet.crust.alteredCrust.empty() && (waterPerSourceVolume > 0.0 || planet.ledger.magmaticWater > 0.0 || !arc.empty()))
        planet.crust.alteredCrust.resize(cells);
    auto& transfers = tlsHp.transfers;
    auto& waterAtVent = tlsHp.waterAtVent;
    auto& blockErupted = tlsHp.blockErupted;
    auto& blockActive = tlsHp.blockActive;
    transfers.assign(size_t(blocks), MeltTransfer{});
    waterAtVent.assign(planet.ocean.marineCellM3.size(), 0.0);
    blockErupted.assign(size_t(blocks), 0.0);
    blockActive.resize(size_t(blocks));
    for (auto& v : blockActive) v.clear();
    forBlocks([&](int block, int begin, int end) {
        auto& transfer = transfers[block];
        double localErupted = 0.0;
        auto& localActive = blockActive[size_t(block)];
        for (int i = begin; i < end; ++i) {
            auto& hot = planet.crust.magmaticCrust[i];
            const double depth = planet.lid.solidLid[i];
            if (depth <= 0.0) {
                transfer.volumeToMantle += hot.intrusion.volume + hot.lava.volume;
                transfer.felsicToMantle += hot.felsic.volume;
                transfer.heatToMantle += hot.intrusion.enthalpy + hot.lava.enthalpy + hot.felsic.enthalpy;
                transfer.waterToMantle += hot.intrusion.water + hot.lava.water + hot.felsic.water;
                transfer.carbonToMantle += hot.intrusion.carbonMol + hot.lava.carbonMol + hot.felsic.carbonMol;
                hot = {};
                continue;
            }
            const double area = grid.area[i];
            auto drainMagmaStock = [&](tectonics::MagmaticStock& stock, double maxDrainVol, bool isFelsic) -> double {
                if (!(maxDrainVol > 0.0) || !(stock.volume > 0.0)) return 0.0;
                const double drainVol = std::min(stock.volume, maxDrainVol);
                const bool drainAll = drainVol >= stock.volume;
                const double frac = drainAll ? 1.0 : drainVol / stock.volume;
                const double drainH = drainAll ? stock.enthalpy : stock.enthalpy * frac;
                const double drainW = drainAll ? stock.water : stock.water * frac;
                const double drainC = drainAll ? stock.carbonMol : stock.carbonMol * frac;
                if (isFelsic) transfer.felsicToMantle += drainVol;
                else transfer.volumeToMantle += drainVol;
                transfer.heatToMantle += drainH;
                transfer.waterToMantle += drainW;
                transfer.carbonToMantle += drainC;
                stock.volume = drainAll ? 0.0 : stock.volume - drainVol;
                stock.enthalpy = drainAll ? 0.0 : stock.enthalpy - drainH;
                stock.water = drainAll ? 0.0 : stock.water - drainW;
                stock.carbonMol = drainAll ? 0.0 : stock.carbonMol - drainC;
                return drainVol;
            };
            // Any dense mafic liquid magma (intrusion/lava) whose own molten column exceeds the
            // solid conductive lithosphere thickness (solidLid) protrudes into the convecting
            // asthenosphere and drains back to the mantle conservatively (volume, enthalpy, water),
            // preventing stagnant 30-80 km molten pile-ups. Buoyant granitic/felsic melt
            // (2420-2550 kg/m³ vs 3300 kg/m³ mantle) never sinks into the mantle while a solid lid
            // exists (depth > 0); thin hot arc/ridge chambers (< depth) remain hosted in the crust
            // and solidify via convective roof cooling.
            auto drainSubLidMagma = [&]() {
                const double maficMagmaM = (hot.lava.volume + hot.intrusion.volume) / area;
                if (maficMagmaM <= depth) return;
                double excessVol = (maficMagmaM - depth) * area;
                excessVol -= drainMagmaStock(hot.intrusion, excessVol, false);
                if (hot.lava.volume / area > depth)
                    drainMagmaStock(hot.lava, hot.lava.volume - depth * area, false);
            };
            drainSubLidMagma();
            const double volume = fraction * arrival[i].magma.volume;
            const double enthalpy = fraction * arrival[i].magma.enthalpy;
            const double mantleWater = waterPerSourceVolume * arrival[i].waterSourceVolume;
            const double arcSlabWater = arcWaterAbsorbed[size_t(i)];
            const double water = mantleWater + arcSlabWater;
            if (volume <= 0.0 && hot.intrusion.volume <= 0.0 && hot.lava.volume <= 0.0 && hot.felsic.volume <= 0.0
                && hot.intrusion.carbonMol <= 0.0 && hot.lava.carbonMol <= 0.0 && hot.felsic.carbonMol <= 0.0) continue;
            const double surfacePressure = ocean::surfaceOverburden(planet, size_t(i));
            const double anomaly = mantle::interpolateMantle(samples[i], mantle.temp);
            const double localSurface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * anomaly;
            const double felsicCover = planet.crust.felsic[i];
            const double felsicMeltDepth = hot.felsic.volume / area;
            const double sedimentCover = isostasy::sedimentVolume(planet, i);
            const double sedM = sedimentCover / area;
            const double felsicM = felsicCover / area;
            const double basaltM = planet.crust.basalt[i] / area;
            const double arcPart = volume > 0.0 ? std::min(volume, fraction * arrival[i].arcVolume) : 0.0;
            const double plumePart = volume > 0.0 ? std::min(volume - arcPart, fraction * arrival[i].buoyantVolume) : 0.0;
            const double ridgePart = std::max(0.0, volume - arcPart - plumePart);
            if (volume > 0.0) {
                transfer.arcVolume += arcPart;
                transfer.plumeVolume += plumePart;
                transfer.ridgeVolume += ridgePart;
            }
            const double ridgeOpenPart = volume > 0.0
                ? std::min(ridgePart, fraction * arrival[i].ridgeOpenVolume) : 0.0;
            const double bgPart = std::max(0.0, volume - ridgeOpenPart - arcPart);
            const double ridgeMantleWater = volume > 0.0 ? mantleWater * (ridgeOpenPart / volume) : 0.0;
            const double arcMantleWater = volume > 0.0 ? mantleWater * (arcPart / volume) : 0.0;
            const double bgMantleWater = std::max(0.0, mantleWater - ridgeMantleWater - arcMantleWater);
            const double arcTotalWater = arcMantleWater + arcSlabWater;
            const mantle::PlumeSample plumeHit = volume > 0.0
                ? mantle::samplePlumeAt(mantle, grid.centre[size_t(i)]) : mantle::PlumeSample{};
            double ridgeExtrusiveVol = 0.0;
            double arcExtrusiveVol = 0.0;
            double bgExtrusiveVol = 0.0;
            if (volume > 0.0) {
                const double magmaK = localSurface
                    + std::max(0.0, enthalpy / (volume * petrology::BasaltDensity) - mantle::SilicateFusionJkg) / mantle::SilicateHeatCapacity;
                const double localMantleK = planet.state.mantlePotentialKelvin
                    + std::max(double(planet.mantleTemp[i]), plumeHit.excessKelvin);
                const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(localSurface, localMantleK));
                const auto streamExtrusive = [&](double partVol, double partWater, double streamArea, double roofM,
                                                 double rSed, double rFel, double rBas,
                                                 double liquidDensityKgM3 = petrology::BasaltLiquidDensityKgM3) {
                    if (!(partVol > 0.0) || !(streamArea > 0.0)) return 0.0;
                    std::array<petrology::DikeRoofLayer, 4> layers{};
                    const size_t nLayers = buildColumnRoof(roofM, rSed, rFel, rBas, localSurface, lidBaseK, layers);
                    return partVol * petrology::dikeExtrusiveShare({streamArea, partVol, partWater, magmaK, seconds,
                                                         mantle::MantleDensity, liquidDensityKgM3},
                                                        std::span(layers.data(), nLayers));
                };
                const double beltArea = std::min(area, NeovolcanicBeltWidthM * std::sqrt(area));
                if (ridgeOpenPart > 0.0) {
                    const double meltRoof = arrival[i].ridgeOpenRoofM;
                    const double dikeRoof = arrival[i].ridgeDikeRoofM;
                    // Below the axial brittle lid (dikeRoof), melt fills the opening lower-crustal
                    // gabbroic section intrusively (Alt et al. 1996); only the upper-crustal share
                    // ascends through dikeRoof to feed seafloor dikes and pillow lavas.
                    const double upperShare = meltRoof > 0.0 ? std::clamp(dikeRoof / meltRoof, 0.0, 1.0) : 1.0;
                    ridgeExtrusiveVol = std::min(ridgeOpenPart,
                        streamExtrusive(ridgeOpenPart * upperShare, ridgeMantleWater * upperShare,
                                        beltArea, dikeRoof, 0.0, 0.0, basaltM));
                }
                if (arcPart > 0.0) {
                    const double arcColumnM = std::min(depth, petrology::ArcSourceDepthM);
                    // Derive brittle-ductile arc conduit roof directly from the ~873 K brittle-ductile
                    // isotherm rather than arbitrary 4-14 km clamps (Crisp 1984; White et al. 2006).
                    const double arcIsothermM = lidBaseK > localSurface
                        ? depth * std::clamp((873.15 - localSurface) / (lidBaseK - localSurface), 0.0, 1.0)
                        : arcColumnM;
                    const double arcDikeRoofM = std::clamp(arcIsothermM, std::min(2'000.0, arcColumnM), arcColumnM);
                    const double upperArcShare = arcColumnM > 0.0 ? std::clamp(arcDikeRoofM / arcColumnM, 0.0, 1.0) : 1.0;
                    const double arcUpperWater = arcTotalWater * upperArcShare;
                    // Derive differentiated arc melt density from Moho fractionation pressure and
                    // actual slab-supplied water via ideal-mixing specific volume between basaltic
                    // and silicic liquid (Bottinga & Weill 1970; Lange & Carmichael 1987; Nandedkar et al. 2014).
                    const double mohoPrePa = surfacePressure + physics::Gravity * (
                        (felsicCover * petrology::FelsicDensity + sedimentCover * petrology::SedimentDensity + planet.crust.basalt[i] * petrology::BasaltDensity) / area);
                    const petrology::ArcFractionation prePhase = petrology::arcFractionation(std::min(mohoPrePa, 1.0e9));
                    const double preWaterPerDry = (arcSlabWater * physics::LiquidEquivalentDensity) / (arcPart * petrology::BasaltDensity);
                    const double preEligibility = prePhase.waterPerDryMass > 0.0
                        ? std::clamp(preWaterPerDry / prePhase.waterPerDryMass, 0.0, 1.0) : 0.0;
                    const double diffShare = std::clamp(prePhase.liquidShare * preEligibility, 0.0, 1.0);
                    const double arcMeltDensity = 1.0
                        / ((1.0 - diffShare) / petrology::BasaltLiquidDensityKgM3 + diffShare / SilicicLiquidDensityKgM3);
                    arcExtrusiveVol = std::min(arcPart,
                        streamExtrusive(arcPart * upperArcShare, arcUpperWater, beltArea, arcDikeRoofM,
                                        sedM, felsicM, basaltM, arcMeltDensity));
                }
                if (bgPart > 0.0) {
                    // Discrete deep-mantle plumes ascend through localized volcanic rift / radiating
                    // dike-swarm feeder zones rather than uniformly across a 50,000 km² Voronoi cell
                    // (Richards et al. 1989; White et al. 2006; Macdonald 1982).
                    const double bgArea = plumeHit.plumeId > 0 ? beltArea : area;
                    bgExtrusiveVol = std::min(bgPart,
                        streamExtrusive(bgPart, bgMantleWater, bgArea, depth, sedM, felsicM, basaltM));
                }
            }
            const double extrusiveVol = std::min(volume, ridgeExtrusiveVol + arcExtrusiveVol + bgExtrusiveVol);
            const double extrusiveShare = volume > 0.0 ? std::clamp(extrusiveVol / volume, 0.0, 1.0) : 0.0;
            const double ridgeExtrusiveWater = ridgeOpenPart > 0.0
                ? ridgeMantleWater * std::clamp(ridgeExtrusiveVol / ridgeOpenPart, 0.0, 1.0) : 0.0;
            const double arcExtrusiveFrac = arcPart > 0.0 ? std::clamp(arcExtrusiveVol / arcPart, 0.0, 1.0) : 0.0;
            const double arcExtrusiveWater = arcTotalWater * arcExtrusiveFrac;
            const double bgExtrusiveWater = bgPart > 0.0
                ? bgMantleWater * std::clamp(bgExtrusiveVol / bgPart, 0.0, 1.0) : 0.0;
            const double extrusiveWater = std::min(water, ridgeExtrusiveWater + arcExtrusiveWater + bgExtrusiveWater);
            tectonics::MagmaticStock extrusive{extrusiveVol, enthalpy * extrusiveShare, extrusiveWater, 0.0};
            tectonics::MagmaticStock intrusive{volume - extrusive.volume, enthalpy - extrusive.enthalpy, water - extrusive.water, 0.0};
            const double arcIntrusiveVol = std::min(intrusive.volume, std::max(0.0, arcPart - arcExtrusiveVol));
            const double arcIntrusiveSlabWater = arcSlabWater * (1.0 - arcExtrusiveFrac);
            const double arcIntrusiveWater = std::min(intrusive.water, arcTotalWater - arcExtrusiveWater);
            localErupted += extrusive.volume;
            if (extrusive.volume > 0.0)
                planet.volcanism.feed[i] = {extrusive.volume / seconds, std::min(extrusive.volume, arcExtrusiveVol) / seconds};
            const double lavaDepth = (hot.lava.volume + 0.5 * extrusive.volume) / area;
            const double basaltTop = (felsicCover + sedimentCover) / area + lavaDepth;
            const double coverMass = (felsicCover * petrology::FelsicDensity + sedimentCover * petrology::SedimentDensity) / area
                                   + lavaDepth * petrology::BasaltDensity;
            const double basaltBottom = basaltTop + basaltM;
            if (arrival[i].carbonSourceVolume > 0.0 && carbonPerSourceVolume > 0.0) {
                const double extractedCarbon = arrival[i].carbonSourceVolume * carbonPerSourceVolume;
                const double extrusiveCarbon = extractedCarbon * extrusiveShare;
                const double intrusiveCarbon = extractedCarbon - extrusiveCarbon;
                // Extrusive lava equilibrates at seafloor/surface hydrostatic pressure, while
                // intrusive plutons crystallize at mid-to-lower crustal confining pressure;
                // oversaturated CO2 degasses immediately while undegassed CO2 stays dissolved
                // in the melt stock until crystallization exsolves it (Dixon et al. 1995;
                // Dasgupta & Hirschmann 2010, credits/planet.md).
                const double extrusiveCap = extrusive.volume * petrology::BasaltDensity * petrology::basaltCarbonCapacityMolPerKg(surfacePressure);
                const double intrusivePressure = surfacePressure
                    + physics::Gravity * (coverMass + 0.5 * petrology::BasaltDensity * (planet.crust.basalt[i] / area));
                const double intrusiveCap = intrusive.volume * petrology::BasaltDensity * petrology::basaltCarbonCapacityMolPerKg(intrusivePressure);
                const double extrusiveDegassed = std::max(0.0, extrusiveCarbon - extrusiveCap);
                const double intrusiveDegassed = std::max(0.0, intrusiveCarbon - intrusiveCap);
                transfer.carbonExsolved += extrusiveDegassed + intrusiveDegassed;
                extrusive.carbonMol = extrusiveCarbon - extrusiveDegassed;
                intrusive.carbonMol = intrusiveCarbon - intrusiveDegassed;
            }
            auto* alteration = planet.crust.alteredCrust.empty() ? nullptr : &planet.crust.alteredCrust[i];
            // Hydrous arc magma fractionation (Nandedkar 2014; Nandedkar et al. 2014;
            // Ulmer et al. 2018; Müntener & Ulmer 2006, credits/planet.md): experimental
            // 0.4–1.0 GPa liquid line of descent to 64 wt% dry SiO2 dacite at extractKelvin,
            // plus early ultramafic/gabbroic cumulate (earlyCumulateShare) and dense garnet
            // cumulate residue (deepCumulateShare). Clamp high Moho pressures to 1.0 GPa so
            // >35 km Andean arcs continue differentiating along the deep experimental curve.
            tectonics::MagmaticStock maficIntrusive = intrusive;
            tectonics::MagmaticStock arcFelsicIncoming{};
            double earlyMaficCumulate = 0.0;
            if (arcIntrusiveVol > 0.0 && arcIntrusiveSlabWater > 0.0 && intrusive.volume > 0.0) {
                const double mohoPressure = surfacePressure
                    + physics::Gravity * (coverMass + petrology::BasaltDensity * (planet.crust.basalt[i] / area));
                constexpr double MaxArcFractionationPa = 1.0e9;
                const petrology::ArcFractionation phase = petrology::arcFractionation(std::min(mohoPressure, MaxArcFractionationPa));
                if (phase.liquidShare > 0.0) {
                    const double arcWaterPerDry = (arcIntrusiveSlabWater * physics::LiquidEquivalentDensity)
                        / (arcIntrusiveVol * petrology::BasaltDensity);
                    const double waterEligibility = phase.waterPerDryMass > 0.0
                        ? std::clamp(arcWaterPerDry / phase.waterPerDryMass, 0.0, 1.0) : 0.0;
                    const double reactedBasalt = std::min(maficIntrusive.volume,
                                                          arcIntrusiveVol * phase.liquidShare * waterEligibility);
                    if (reactedBasalt > 0.0) {
                        const double volFrac = reactedBasalt / maficIntrusive.volume;
                        const double felsicVol = reactedBasalt * (petrology::BasaltDensity / petrology::FelsicDensity);
                        const double reactedEnthalpy = maficIntrusive.enthalpy * volFrac;
                        const double daciteEnthalpy = felsicVol * petrology::FelsicDensity
                            * (mantle::SilicateFusionJkg + mantle::SilicateHeatCapacity * std::max(0.0, phase.extractKelvin - localSurface));
                        const double felsicEnthalpy = std::min(reactedEnthalpy, daciteEnthalpy);
                        const double felsicWater = std::min(maficIntrusive.water,
                            arcIntrusiveWater * std::clamp(reactedBasalt / arcIntrusiveVol, 0.0, 1.0));
                        const double felsicCarbon = maficIntrusive.carbonMol * volFrac;
                        maficIntrusive.volume -= reactedBasalt;
                        maficIntrusive.enthalpy -= reactedEnthalpy;
                        maficIntrusive.water -= felsicWater;
                        maficIntrusive.carbonMol -= felsicCarbon;
                        transfer.heatAtSurface += reactedEnthalpy - felsicEnthalpy;
                        arcFelsicIncoming = {felsicVol, felsicEnthalpy, felsicWater, felsicCarbon};
                        transfer.felsicMade += felsicVol;
                        double remainingArcBasalt = std::max(0.0, arcIntrusiveVol - reactedBasalt);
                        if (alteration && phase.deepCumulateShare > 0.0 && remainingArcBasalt > 0.0 && maficIntrusive.volume > 0.0) {
                            const double arcCumulate = std::min({maficIntrusive.volume, remainingArcBasalt,
                                                                 arcIntrusiveVol * phase.deepCumulateShare * waterEligibility});
                            const double cumulateHeat = maficIntrusive.enthalpy * (arcCumulate / maficIntrusive.volume);
                            maficIntrusive.volume -= arcCumulate;
                            maficIntrusive.enthalpy -= cumulateHeat;
                            remainingArcBasalt -= arcCumulate;
                            transfer.heatAtSurface += cumulateHeat;
                            alteration->residue += arcCumulate;
                        }
                        const double shallowEarlyShare = std::max(0.0, phase.earlyCumulateShare - phase.deepCumulateShare);
                        if (shallowEarlyShare > 0.0 && remainingArcBasalt > 0.0 && maficIntrusive.volume > 0.0) {
                            earlyMaficCumulate = std::min({maficIntrusive.volume, remainingArcBasalt,
                                                           arcIntrusiveVol * shallowEarlyShare * waterEligibility});
                            const double earlyHeat = maficIntrusive.enthalpy * (earlyMaficCumulate / maficIntrusive.volume);
                            maficIntrusive.volume -= earlyMaficCumulate;
                            maficIntrusive.enthalpy -= earlyHeat;
                            transfer.heatAtSurface += earlyHeat;
                        }
                        if (maficIntrusive.volume <= 0.0 && maficIntrusive.carbonMol > 0.0) {
                            transfer.carbonExsolved += maficIntrusive.carbonMol;
                            maficIntrusive.carbonMol = 0.0;
                        }
                    }
                }
            }
            // Match the terrain column order. Felsic melt sits below solid
            // basalt and above the incoming mafic intrusion and dense residue.
            const double felsicBottom = basaltBottom + felsicMeltDepth;
            const double emplacementDepth = felsicBottom > 0.0 ? std::min(depth, felsicBottom) : depth;
            // Crustal magma-chamber cooling combines the solid conductive roof (bounded by the
            // <= 35 km host-rock cooling halo; Marsh 1989; Annen et al. 2006) with internal
            // Rayleigh-Bénard magma convection (Nu = max(1, 0.089 * Ra^(1/3)); Priestley 1959;
            // Marsh 1989; Turcotte & Schubert 2014) using distinct basaltic vs felsic viscosities.
            constexpr double MaxChamberCoolingHaloM = 35'000.0;
            constexpr double BasaltMeltSpanK = double(material::definition::Basalt.liquidus - material::definition::Basalt.solidus);
            constexpr double FelsicMeltSpanK = double(material::definition::Granite.liquidus - material::definition::Granite.solidus);
            const double coolingHaloM = std::min(depth, MaxChamberCoolingHaloM);
            const double solidRoofM = std::min(depth, (sedimentCover + felsicCover + planet.crust.basalt[i]) / area);
            const double intrusionRoofM = std::clamp(
                solidRoofM > 0.0 ? solidRoofM : depth, std::min(1'000.0, depth), std::max(1'000.0, coolingHaloM));
            const double felsicRoofM = std::clamp(
                solidRoofM > 0.0 ? solidRoofM : basaltBottom, std::min(1'000.0, depth), std::max(1'000.0, coolingHaloM));
            const double intrusionThickM = (hot.intrusion.volume + 0.5 * maficIntrusive.volume) / area;
            const double felsicThickM = (hot.felsic.volume + 0.5 * arcFelsicIncoming.volume) / area;
            const double intrusionConvect = magmaChamberNusselt(
                petrology::BasaltLiquidDensityKgM3, BasaltMeltSpanK, intrusionThickM, BasaltMushViscosityPaS);
            const double felsicConvect = magmaChamberNusselt(
                SilicicLiquidDensityKgM3, FelsicMeltSpanK, felsicThickM, FelsicMushViscosityPaS);
            auto crystallizedIntrusion = coolStock(hot.intrusion, maficIntrusive, intrusionRoofM, localSurface, seconds,
                                                   mantle::PrimordialSolidusK, intrusionConvect);
            // Exposed extrusive lava cools through its actual lava column via Rayleigh-Bénard
            // internal mush convection (Hardee 1980; Priestley 1959) plus submarine hydrothermal
            // fracture-penetration quenching (Lister 1974: Nu_hydro = u_crack * H / kappa) on
            // wet ocean cells below boiling; both Nu terms scale with H so thick flows cool cleanly.
            const bool submarineCell = planet.ocean.surfaceWater > 0.0 && planet.climate.surfaceKelvin < planet.state.boilingKelvin
                && planet.ocean.oceanWet.size() == size_t(cells) && planet.ocean.oceanWet[i] != 0;
            const double lavaRbNu = magmaChamberNusselt(
                petrology::BasaltLiquidDensityKgM3, BasaltMeltSpanK, lavaDepth, BasaltMushViscosityPaS);
            const double lavaHydroNu = submarineCell
                ? (HydrothermalCrackSpeedMps * lavaDepth) / mantle::SilicateThermalDiffusivity
                : 0.0;
            auto crystallizedLava = coolStock(hot.lava, extrusive, lavaDepth, localSurface, seconds,
                                              mantle::PrimordialSolidusK, lavaRbNu + lavaHydroNu);
            auto crystallizedFelsic = coolStock(hot.felsic, arcFelsicIncoming,
                                                felsicRoofM,
                                                localSurface, seconds, material::definition::Granite.solidus, felsicConvect);
            const double contact = std::min(emplacementDepth, basaltBottom);
            const double gap = emplacementDepth - contact;
            const double reach = std::max(0.0, diffusionDepth - gap);
            const auto reaction = meltHydratedCrust(planet, i, crystallizedIntrusion,
                                                   {basaltTop, contact, gap, coverMass, surfacePressure}, diffusionDepth, localSurface,
                                                   planet.state.mantlePotentialKelvin + anomaly);
            crystallizedIntrusion.enthalpy -= reaction.felsic.enthalpy + reaction.conductedHeat;
            hot.felsic.volume += reaction.felsic.volume;
            hot.felsic.enthalpy += reaction.felsic.enthalpy;
            hot.felsic.water += reaction.releasedWater;
            transfer.felsicMade += reaction.felsic.volume;
            transfer.waterMelted += reaction.releasedWater;
            // Only the basalt inside the lid and within thermal reach of the
            // intrusion can melt. Return that rock and its enthalpy to the
            // hot stock before publishing the through-lid surface release.
            const double layer = area * std::clamp(contact - basaltTop, 0.0, reach);
            const auto basalMelt = remeltBasalt(crystallizedIntrusion,
                                               std::min(planet.crust.basalt[i], layer), localSurface);
            if (alteration && basalMelt.volume > 0.0) {
                const double remelted = cutCrustWater(*alteration, area, planet.crust.basalt[i], basalMelt.volume, CrustSide::Base);
                hot.intrusion.water += remelted;
                transfer.waterMelted += remelted;
            }
            planet.crust.basalt[i] -= basalMelt.volume;
            hot.intrusion.volume += basalMelt.volume;
            hot.intrusion.enthalpy += basalMelt.enthalpy;
            const bool hasMagmaWater = hot.intrusion.water > 0.0 || hot.lava.water > 0.0 || hot.felsic.water > 0.0;
            const bool hasMagmaCarbon = hot.intrusion.carbonMol > 0.0 || hot.lava.carbonMol > 0.0 || hot.felsic.carbonMol > 0.0;
            if (hasMagmaWater || hasMagmaCarbon) {
                const double aboveBasalt = basaltTop > 0.0 ? std::min(1.0, emplacementDepth / basaltTop) * coverMass : 0.0;
                const double aboveIntrusion = aboveBasalt + petrology::BasaltDensity * std::max(0.0, contact - basaltTop)
                                            + petrology::FelsicDensity * std::clamp(emplacementDepth - basaltBottom, 0.0, felsicMeltDepth)
                                            + mantle::MantleDensity * std::max(0.0, emplacementDepth - felsicBottom);
                const double aboveFelsic = (petrology::FelsicDensity * (felsicCover + crystallizedFelsic.volume + 0.5 * hot.felsic.volume)
                    + petrology::BasaltDensity * (planet.crust.basalt[i] + crystallizedIntrusion.volume + crystallizedLava.volume
                                       + earlyMaficCumulate + hot.lava.volume)
                    + petrology::SedimentDensity * sedimentCover) / area;
                const double intrusionPa = surfacePressure + physics::Gravity * aboveIntrusion;
                const double felsicPa = surfacePressure + physics::Gravity * aboveFelsic;
                if (hasMagmaWater) {
                    double released = exsolveWater(hot.intrusion, crystallizedIntrusion,
                        intrusionPa, petrology::BasaltDensity, petrology::MaficCrystalWaterPartition);
                    released += exsolveWater(hot.lava, crystallizedLava,
                        surfacePressure, petrology::BasaltDensity, petrology::MaficCrystalWaterPartition);
                    // Rhyolitic/granitic felsic melt uses silicic H2O solubility (Newman & Lowenstern 2002);
                    // reduced felsic mineral assemblage retains no bound-water carrier on crystallization.
                    released += exsolveWater(hot.felsic, crystallizedFelsic,
                        felsicPa, petrology::FelsicDensity, 0.0, true);
                    transfer.waterExsolved += released;
                    if (!waterAtVent.empty()) waterAtVent[i] = released;
                }
                if (hasMagmaCarbon) {
                    // Surface lava, felsic plutons, and shallow intrusions (<= CrustHydrationDepthM)
                    // vent exsolved CO2 to the atmosphere, whereas deep lower-crustal gabbroic
                    // intrusions sequester their undegassed CO2 in solid rock / deep recycling
                    // (Dixon et al. 1995; Dasgupta & Hirschmann 2010; Kelemen & Manning 2015).
                    const double intrReleasedC = exsolveCarbon(hot.intrusion, intrusionPa, petrology::BasaltDensity);
                    if (emplacementDepth <= petrology::CrustHydrationDepthM) transfer.carbonExsolved += intrReleasedC;
                    else transfer.carbonToMantle += intrReleasedC;
                    transfer.carbonExsolved += exsolveCarbon(hot.lava, surfacePressure, petrology::BasaltDensity);
                    transfer.carbonExsolved += exsolveCarbon(hot.felsic, felsicPa, petrology::FelsicDensity);
                }
            }
            // Crustal basal remelting consumes basalt (already debited above), NOT the
            // conductive mantle lithosphere thickness solidLid (W3-H1).
            transfer.heatAtSurface += crystallizedIntrusion.enthalpy - basalMelt.enthalpy
                                    + crystallizedLava.enthalpy + crystallizedFelsic.enthalpy + reaction.conductedHeat;
            const double solid = crystallizedIntrusion.volume + crystallizedLava.volume + earlyMaficCumulate;
            if (solid > 0.0 || crystallizedFelsic.volume > 0.0) {
                const double oldBasalt = planet.crust.basalt[i];
                planet.crust.basalt[i] += solid;
                planet.crust.felsic[i] += crystallizedFelsic.volume;
                if (solid > 0.0) planet.crust.crustAge[i] *= float(oldBasalt / planet.crust.basalt[i]);
                if (alteration) {
                    buryCrustWater(*alteration, area, crystallizedLava.volume, planet.crust.basalt[i]);
                    alteration->shallowWater += crystallizedLava.water;
                    double& hostWater = emplacementDepth <= petrology::CrustHydrationDepthM ? alteration->shallowWater : alteration->buriedWater;
                    hostWater += crystallizedIntrusion.water;
                    transfer.waterCrystallized += crystallizedLava.water + crystallizedIntrusion.water;
                }
            }
            drainSubLidMagma();
            transfer.waterInMagma += hot.intrusion.water + hot.lava.water + hot.felsic.water;
            transfer.carbonInMagma += hot.intrusion.carbonMol + hot.lava.carbonMol + hot.felsic.carbonMol;
            transfer.molten |= hot.intrusion.volume > 0.0 || hot.lava.volume > 0.0 || hot.felsic.volume > 0.0;
            // Active surface volcanism (dike breached surface via Davis et al. 2020 fracture
            // threshold) updates meltTime/Basement::Arc and collects actual integrated erupted
            // volume & enthalpy per active volcanic cell for province-scale clustering (no
            // extrapolated pulse scaling; Bryan & Ernst 2008 §2; Mason et al. 2004).
            if (extrusive.volume > 0.0) {
                planet.crust.meltTime[i] = float(planet.time + dtYears);
                const bool arcDominated = arcExtrusiveVol > 0.5 * extrusive.volume;
                if (arcDominated) {
                    planet.crust.basement[i] = petrology::Basement::Arc;
                } else if (planet.crust.basement[i] == petrology::Basement::Arc) {
                    planet.crust.basement[i] = petrology::Basement::Oceanic;
                }
                const double totalRawExtr = ridgeExtrusiveVol + arcExtrusiveVol + bgExtrusiveVol;
                const double extrRatio = totalRawExtr > 0.0 ? extrusive.volume / totalRawExtr : 0.0;
                const double hPerVol = extrusive.enthalpy / extrusive.volume;
                const bool silicicEvent = arcDominated || reaction.felsic.volume > 0.25 * extrusive.volume;
                double plumeVolActual = 0.0;
                if (!silicicEvent && bgExtrusiveVol > 0.0 && bgPart > 0.0 && plumePart > 0.0) {
                    plumeVolActual = (bgExtrusiveVol * extrRatio) * std::min(1.0, plumePart / bgPart);
                }
                const double silicicVolActual = silicicEvent ? extrusive.volume : 0.0;
                if (plumeVolActual > 0.0 || silicicVolActual > 0.0) {
                    localActive.push_back(ActiveVolcanicCell{
                        .cell = int32_t(i),
                        .plumeId = plumeHit.plumeId,
                        .plumeVolumeM3 = plumeVolActual,
                        .plumeEnthalpyJ = plumeVolActual * hPerVol,
                        .silicicVolumeM3 = silicicVolActual,
                        .silicicEnthalpyJ = silicicVolActual * hPerVol,
                    });
                }
            }
        }
        blockErupted[block] = localErupted;
    });
    const double erupted = std::accumulate(blockErupted.begin(), blockErupted.end(), 0.0);

    double surfaceRelease = 0.0, recycledHeat = 0.0, recycledVolume = 0.0, recycledFelsic = 0.0;
    double felsicMade = 0.0;
    double waterMelted = 0.0, waterCrystallized = 0.0, waterExsolved = 0.0, waterToMantle = 0.0, waterInMagma = 0.0;
    double carbonExsolved = 0.0, carbonToMantle = 0.0, carbonInMagma = 0.0;
    double ridgeVol = 0.0, arcVol = 0.0, plumeVol = 0.0;
    bool hasMelt = false;
    for (const auto& transfer : transfers) {
        surfaceRelease += transfer.heatAtSurface;
        recycledHeat += transfer.heatToMantle;
        recycledVolume += transfer.volumeToMantle;
        recycledFelsic += transfer.felsicToMantle;
        felsicMade += transfer.felsicMade;
        waterMelted += transfer.waterMelted;
        waterCrystallized += transfer.waterCrystallized;
        waterExsolved += transfer.waterExsolved;
        waterToMantle += transfer.waterToMantle;
        waterInMagma += transfer.waterInMagma;
        carbonExsolved += transfer.carbonExsolved;
        carbonToMantle += transfer.carbonToMantle;
        carbonInMagma += transfer.carbonInMagma;
        ridgeVol += transfer.ridgeVolume;
        arcVol += transfer.arcVolume;
        plumeVol += transfer.plumeVolume;
        hasMelt |= transfer.molten;
    }
    if (!hasMelt) planet.crust.magmaticCrust.clear();
    planet.ledger.interiorBasalt += recycledVolume - extracted;
    planet.ledger.interiorFelsic += recycledFelsic;
    planet.ledger.felsicFromBasalt += felsicMade;
    planet.ledger.differentiated += felsicMade;
    planet.ledger.dissolvedWater += waterToMantle - drawnDissolved;
    planet.ledger.trappedWater -= drawnTrapped;
    planet.ledger.boundWater += waterCrystallized;
    releaseBoundWater(planet, waterMelted, CrustWaterDestination::Magma);
    // Vapor is inferred from the global inventory. Reconcile this transfer
    // independently so a loss in a magmatic column cannot appear as vapor.
    const double available = planet.ledger.magmaticWater + drawnDissolved + drawnTrapped + totalArcWaterAbsorbed;
    const double accounted = waterInMagma + waterCrystallized + waterExsolved + waterToMantle;
    const double roundoff = std::numeric_limits<double>::epsilon() * (8.0 + 8.0 * cells);
    if (!std::isfinite(accounted) || std::abs(accounted - available) > roundoff * std::max(accounted, available))
        throw std::logic_error("magmatic water stocks do not balance");
    planet.ledger.magmaticWater = waterInMagma;
    planet.ocean.surfaceWater += waterExsolved;
    if (waterExsolved > 0.0)
        for (size_t cell = 0; cell < waterAtVent.size(); ++cell)
            ocean::placeSurfaceWater(planet, cell, waterAtVent[cell]);
    const double carbonAvailable = carbonBeforeMagma + drawnCarbon;
    const double carbonAccounted = carbonInMagma + carbonExsolved + carbonToMantle;
    if (!std::isfinite(carbonAccounted)
        || std::abs(carbonAccounted - carbonAvailable) > roundoff * std::max(carbonAccounted, carbonAvailable))
        throw std::logic_error("magmatic carbon stocks do not balance");
    if (drawnCarbon > 0.0 && planet.carbon.mantleMol > 0.0)
        planet.carbon.equilibratingMol *= std::max(0.0, 1.0 - drawnCarbon / planet.carbon.mantleMol);
    planet.carbon.mantleMol = std::max(0.0, planet.carbon.mantleMol - drawnCarbon + carbonToMantle);
    if (carbonExsolved > 0.0) {
        constexpr double CarbonMolPerBar = 1.0e5 * planetArea / (physics::Gravity * carbon::CarbonDioxideMolarKg);
        planet.state.co2Bar += carbonExsolved / CarbonMolPerBar;
        updateSurfaceBoilingPoint(planet);
    }
    planet.ledger.erupted += erupted;
    planet.state.magmaExtractionFlux = (fraction * requested.magma.enthalpy - recycledHeat) / (planetArea * seconds);
    planet.state.heatPipeFlux = surfaceRelease / (planetArea * seconds);
    planet.state.volcanicExtrusionKgM2s = erupted * petrology::BasaltDensity / (planetArea * seconds);
    const double km3PerYear = 1.0e9 * dtYears;
    planet.state.ridgeMagmaKm3Yr = ridgeVol / km3PerYear;
    planet.state.arcMagmaKm3Yr = arcVol / km3PerYear;
    planet.state.plumeMagmaKm3Yr = plumeVol / km3PerYear;
    // Authoritative spatial & physical continuity volcanic clustering (Bryan & Ernst 2008 §2 & Table 1;
    // Richards et al. 1989; Mason et al. 2004): integrate ACTUAL erupted volume, mass, and enthalpy
    // per independent volcanic province / plume conduit (zero pulse extrapolation, zero global cooldown),
    // allowing simultaneous independent LIPs or VEI-8 super-eruptions on opposite hemispheres while
    // merging consecutive steps of the same active province within its spatial radius & pulse window.
    if (planet.state.magmaOceanClosed) {
        constexpr double LipMinVolumeKm3 = 1.0e5;             // >= 1e5 km³ actual erupted LIP volume (Bryan & Ernst 2008 §2)
        constexpr double SuperEruptionMinVolumeKm3 = 1.0e3;   // >= 1e3 km³ actual VEI-8 silicic volume (Mason et al. 2004)
        constexpr double LipPulseWindowYr = 5.0 * chronology::Myr;        // 1–5 Myr main LIP pulse continuity (Bryan & Ernst 2008 §2)
        constexpr double SuperEruptionWindowYr = 2.0 * chronology::Myr;   // caldera flare-up continuity window (Mason et al. 2004)
        constexpr double LipProvinceRadiusM = 1'500'000.0;    // flattened plume-head diameter (~1500 km, Campbell & Griffiths 1990)
        constexpr double SilicicClusterRadiusM = 500'000.0;   // volcanic arc / caldera complex scale
        const double cosLipSep = core::exact::cos(LipProvinceRadiusM / geometry::PlanetRadius);
        const double cosSilicicSep = core::exact::cos(SilicicClusterRadiusM / geometry::PlanetRadius);
        const double eventAge = planet.time + dtYears;

        struct ProvinceCluster {
            uint64_t plumeId{};
            geometry::Vec3 weightedDir{};
            double volumeM3{};
            double enthalpyJ{};
            geometry::Vec3 unitDir() const { return normalized(weightedDir); }
        };
        std::vector<ProvinceCluster> lipClusters;
        std::vector<ProvinceCluster> silicicClusters;

        for (const auto& blockVec : blockActive) {
            for (const auto& cell : blockVec) {
                const geometry::Vec3 pos = grid.centre[size_t(cell.cell)];
                if (cell.plumeVolumeM3 > 0.0) {
                    ProvinceCluster* match = nullptr;
                    if (cell.plumeId > 0) {
                        for (auto& c : lipClusters) {
                            if (c.plumeId == cell.plumeId) { match = &c; break; }
                        }
                    } else {
                        for (auto& c : lipClusters) {
                            if (c.plumeId == 0 && dot(c.unitDir(), pos) >= cosLipSep) { match = &c; break; }
                        }
                    }
                    if (!match) {
                        lipClusters.push_back({cell.plumeId, pos * cell.plumeVolumeM3, cell.plumeVolumeM3, cell.plumeEnthalpyJ});
                    } else {
                        match->weightedDir = match->weightedDir + pos * cell.plumeVolumeM3;
                        match->volumeM3 += cell.plumeVolumeM3;
                        match->enthalpyJ += cell.plumeEnthalpyJ;
                    }
                }
                if (cell.silicicVolumeM3 > 0.0) {
                    ProvinceCluster* match = nullptr;
                    for (auto& c : silicicClusters) {
                        if (dot(c.unitDir(), pos) >= cosSilicicSep) { match = &c; break; }
                    }
                    if (!match) {
                        silicicClusters.push_back({0, pos * cell.silicicVolumeM3, cell.silicicVolumeM3, cell.silicicEnthalpyJ});
                    } else {
                        match->weightedDir = match->weightedDir + pos * cell.silicicVolumeM3;
                        match->volumeM3 += cell.silicicVolumeM3;
                        match->enthalpyJ += cell.silicicEnthalpyJ;
                    }
                }
            }
        }

        for (const auto& c : lipClusters) {
            if (!(c.volumeM3 > 0.0)) continue;
            planet.events.recordOrMerge(planet::PlanetaryEventKind::LargeIgneousProvince, eventAge, c.unitDir(),
                                             std::max(0.0, c.enthalpyJ), c.volumeM3 * petrology::BasaltDensity,
                                             c.volumeM3 * 1.0e-9, cosLipSep, LipPulseWindowYr, LipMinVolumeKm3);
        }
        for (const auto& c : silicicClusters) {
            if (!(c.volumeM3 > 0.0)) continue;
            planet.events.recordOrMerge(planet::PlanetaryEventKind::SuperEruption, eventAge, c.unitDir(),
                                             std::max(0.0, c.enthalpyJ), c.volumeM3 * petrology::BasaltDensity,
                                             c.volumeM3 * 1.0e-9, cosSilicicSep, SuperEruptionWindowYr,
                                             SuperEruptionMinVolumeKm3);
        }
    }
}

} // namespace derivean::sim
