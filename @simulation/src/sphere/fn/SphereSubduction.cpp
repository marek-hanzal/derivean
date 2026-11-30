// Contact motion, attached rock and water all use the same swept area.
// Transit and arc projection stay in that contact's owner (472 lines).
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereSubduction.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <span>
#include <stdexcept>
#include <utility>

namespace derivean::sim {

struct ArcGeometry {
    std::shared_ptr<const IcoGrid> grid;
    std::vector<std::array<TriangleSample, 2>> wedge;
};

namespace {

std::shared_ptr<const ArcGeometry> buildArcGeometry(std::shared_ptr<const IcoGrid> grid, Workers* workers) {
    auto geometry = std::make_shared<ArcGeometry>();
    geometry->grid = std::move(grid);
    const IcoGrid& mesh = *geometry->grid;
    geometry->wedge.resize(mesh.edges.size());

    // Syracuse & Abers (2006), Fig. 8b, credits/planet.md. Use the midpoint
    // of the measured interquartile interval for the trench-to-arc distance.
    constexpr double angle = SlabArcOffsetM / PlanetRadius;
    const double across = exact::sin(angle), along = exact::cos(angle);
    const auto build = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = mesh.edges[e];
            const Vec3 trench = normalized(mesh.centre[edge.left] + mesh.centre[edge.right]) * along;
            for (int side = 0; side < 2; ++side) {
                const Vec3 toward = edge.normal * (side == 0 ? 1.0 : -1.0);
                const int32_t overriding = side == 0 ? edge.right : edge.left;
                auto wedge = locateTriangle(mesh, trench + toward * across, overriding);
                double weight = 0.0;
                for (size_t k = 0; k < wedge.v.size(); ++k) {
                    if (dot(mesh.centre[wedge.v[k]], toward) <= 0.0) wedge.w[k] = 0.0;
                    weight += wedge.w[k];
                }
                if (weight > 0.0) {
                    for (double& share : wedge.w) share /= weight;
                } else {
                    wedge = {{overriding, overriding, overriding}, {1.0, 0.0, 0.0}};
                }
                geometry->wedge[e][side] = wedge;
            }
        }
    };
    const int edges = int(mesh.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, build, 2048);
    else build(0, edges);
    return geometry;
}

void supplyWedge(std::span<ArcSupply> arc, const TriangleSample& wedge, ArcSupply released) {
    const size_t largest = size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    ArcSupply remainder = released;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double basalt = released.basalt * wedge.w[k];
        const double water = released.water * wedge.w[k];
        arc[wedge.v[k]].basalt += basalt;
        arc[wedge.v[k]].water += water;
        remainder.basalt -= basalt;
        remainder.water -= water;
    }
    arc[wedge.v[largest]].basalt += remainder.basalt;
    arc[wedge.v[largest]].water += remainder.water;
}

SlabWater withdrawSlabHydration(CrustAlteration& crust, double area, double basalt, double attached, double swept) {
    if (attached <= 0.0 || swept <= 0.0) return {};
    const double upper = std::min(basalt, area * CrustHydrationDepthM);
    const double lower = basalt - upper;
    const double shallowShare = std::min(1.0, attached / upper);
    const double buriedShare = lower > 0.0 ? std::max(0.0, (attached - upper) / lower) : shallowShare;
    const SlabWater withdrawn{(swept * shallowShare) * crust.shallowWater, (swept * buriedShare) * crust.buriedWater};
    crust.shallowWater -= withdrawn.shallow;
    crust.buriedWater -= withdrawn.buried;
    const double remainingLower = lower * (1.0 - swept * buriedShare);
    if (remainingLower > 0.0) {
        // The exposed column is averaged after losing its swept area. Fill
        // that layer's vacated capacity from the remaining buried basalt.
        const double exposed = crust.buriedWater * std::min(1.0, swept * shallowShare * upper / remainingLower);
        crust.buriedWater -= exposed;
        crust.shallowWater += exposed;
    }
    return withdrawn;
}

double forcedSlideM(const IcoEdge& edge, double compression, double donorLid,
                    double damage, double massExcess, double attachedExcess, double wantedM) {
    // Intact lithosphere resists bending (~12 MPa across the ~25% elastic core;
    // Conrad & Hager 1999; Gurnis et al. 2004), while damaged plate boundaries
    // weaken strongly (97%, aligned with LidStrength's 90% yield weakening) so mature
    // trenches stay open while intact plate interiors remain locked.
    constexpr double contactStressPa = 12e6;
    const double elasticLid = 0.25 * donorLid;
    const double hinge = contactStressPa * elasticLid * (1.0 - 0.97 * damage);
    const double slope = slabPathBurialM(1.0);
    // A net positive attachment already contributes through the membrane.
    // Charge only the unresolved buoyant load of a net floating attachment.
    const double resisted = Gravity * slope * std::max(0.0, -attachedExcess) / edge.length;
    const double spare = compression - hinge - resisted;
    if (spare <= 0.0) return 0.0;
    // At most the extra closure that can pay for the untransformed intake.
    // Using its original buoyancy here also bounds a step that crosses a phase.
    const double addedResistancePerM = Gravity * slope * std::max(0.0, -massExcess);
    return addedResistancePerM > 0.0 ? std::min(wantedM, spare / addedResistancePerM) : wantedM;
}

} // namespace

Vec3 slabPullForceAt(const SpherePlanet& planet, std::size_t cell, std::span<const uint8_t> openedCells) {
    const auto& mass = planet.tectonics.slabPullMass;
    const auto& paths = planet.tectonics.underthrust;
    if ((mass.empty() && paths.empty()) || lithosphereDepthAt(planet, cell) <= 0.0 ||
        (!openedCells.empty() && openedCells[cell])) return {};
    const auto& grid = *planet.grid;
    const Vec3 up = grid.centre[cell];
    std::array<double, 6> attached{};
    if (!mass.empty()) attached = mass[cell];
    auto next = std::ranges::lower_bound(paths, int32_t(cell), {}, &SlabPathContact::donor);
    for (; next != paths.end() && next->donor == int32_t(cell); ++next) {
        const auto& edge = grid.edges[next->edge];
        const int other = edge.left == int32_t(cell) ? edge.right : edge.left;
        if (lithosphereDepthAt(planet, size_t(other)) <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
        for (int k = 0; k < grid.degree[cell]; ++k)
            if (grid.cellEdges[cell][k] == next->edge) attached[k] += next->path.signedAttachedKg;
    }
    Vec3 pull{};
    // The stress guide transmits a net horizontal fraction of the weight
    // along the descending contact (Schellart 2004, credits/planet.md).
    constexpr double forcePerMass = 0.14 * Gravity;
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const Vec3 across = grid.centre[grid.neighbors[cell][k]];
        const Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * (attached[k] * forcePerMass);
    }
    return pull;
}

std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers,
                                        std::span<const double> compression, std::span<const uint8_t> openedCells,
                                        std::span<double> edgeFlux) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    if ((!compression.empty() && compression.size() != grid.edges.size()) ||
        (!openedCells.empty() && openedCells.size() != size_t(n)) ||
        (!edgeFlux.empty() && edgeFlux.size() != grid.edges.size())) throw std::invalid_argument("subduction fields do not match the grid");
    std::vector<ArcSupply> arcSupply(n);
    if (dtYears <= 0.0) return arcSupply;
    struct Column {
        double lidM;
        SphereColumnLoad load;
    };
    std::vector<Column> columns(n);
    const bool hasLid = !planet.solidLid.empty();
    auto& slabWater = planet.tectonics.slabWater;
    auto& slabPullMass = planet.tectonics.slabPullMass;
    auto& arcGeometry = planet.tectonics.arcGeometry;
    auto& paths = planet.tectonics.underthrust;
    if (!planet.alteredCrust.empty() && slabWater.empty()) slabWater.resize(n);
    // van Keken et al. (2011) & Parai & Mukhopadhyay (2012), credits/planet.md.
    // Forearc and sub-arc dehydration returns ~96% of shallow upper-crust water
    // and ~92% of deeper gabbro/serpentinite water to the wedge and surface,
    // keeping long-term net mantle regassing within ~0.1 ocean masses over 4.6 Gyr.
    constexpr double shallowReturn = 0.96;
    constexpr double buriedReturn = 0.92;

    const auto prepareColumns = [&](int first, int last) {
        for (int i = first; i < last; ++i) {
            columns[i] = {lithosphereDepthAt(planet, size_t(i)), sphereColumnLoadAt(planet, size_t(i))};
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, prepareColumns, 2048);
    else prepareColumns(0, n);
    const double drained = -exact::expm1(-dtYears / (24.0 * Myr));
    double sinkingFelsic = 0.0, recycledBasalt = 0.0, sinkingWater = 0.0;
    double remainingWater = 0.0, returnedWater = 0.0, retainedWater = 0.0;
    double remainingLid = 0.0, surfaceArea = 0.0;
    std::vector<double> accretedFelsic(size_t(n), 0.0);
    double maficHost = 0.0, sunkMaficHost = 0.0;
    if (planet.carbon.carbonateMol > 0.0)
        for (int i = 0; i < n; ++i) maficHost += planet.basalt[i] + planet.basaltSediment[i];
    const double carbonatePerMafic = maficHost > 0.0 ? planet.carbon.carbonateMol / maficHost : 0.0;
    double shallowCarbon = 0.0, arrivingCarbon = 0.0, detachedCarbon = 0.0;
    std::vector<int> pathSlot(!compression.empty() || !paths.empty() ? grid.edges.size() : 0, -1);
    // Precompute which cells belong to an active subduction trench (or its immediate
    // rollback neighborhood) so a migrating trench does not reset to a brand-new
    // 250 km initiation queue every time it shifts across one mesh cell (Schellart et al. 2008).
    std::vector<uint8_t> nearActiveTrench(size_t(n), 0);
    for (int i = 0; i < n; ++i) {
        if (slabVolumeAt(planet, size_t(i)) <= 0.0) continue;
        nearActiveTrench[size_t(i)] = 1;
        for (uint8_t k = 0; k < grid.degree[i]; ++k)
            nearActiveTrench[size_t(grid.neighbors[i][k])] = 1;
    }

    for (size_t slot = 0; slot < paths.size(); ++slot) {
        auto& contact = paths[slot];
        const auto& edge = grid.edges[contact.edge];
        const double closing = dot(planet.velocity[edge.left] - planet.velocity[edge.right], edge.normal);
        // Detach an embryonic shallow path if the lid opens/remelts or convergence
        // ceases before the stub achieves negative buoyancy, preventing dead stubs
        // from permanently clogging migrated boundaries.
        const bool disconnected = columns[edge.left].lidM <= 0.0 || columns[edge.right].lidM <= 0.0 ||
            (!openedCells.empty() && (openedCells[edge.left] || openedCells[edge.right])) ||
            (!compression.empty() && closing <= 0.0 && contact.path.signedAttachedKg <= 0.0);
        if (!disconnected) {
            pathSlot[contact.edge] = int(slot);
            continue;
        }
        const auto rock = slabPathInventory(contact.path);
        recycledBasalt += rock.basalt + rock.basaltSediment + rock.residue;
        sinkingFelsic += rock.felsicSediment;
        const double stubWater = rock.shallowWater + rock.buriedWater;
        // Shallow un-subducted stubs that stall before reaching arc depth
        // dewater upward to the surface when an ocean/cool lid exists, rather
        // than injecting shallow seawater into the deep mantle.
        const bool thermalDisconnect = columns[edge.left].lidM <= 0.0 || columns[edge.right].lidM <= 0.0 ||
            (!openedCells.empty() && (openedCells[edge.left] || openedCells[edge.right]));
        if (!thermalDisconnect && planet.surfaceWater > 0.0 && planet.surfaceKelvin < planet.state.boilingKelvin) {
            returnedWater += stubWater;
            if (!planet.marineCellM3.empty())
                placeSphereSurfaceWater(planet, size_t(contact.donor), stubWater);
        } else {
            retainedWater += stubWater;
        }
        detachedCarbon += rock.carbonateMol;
        contact.path.pending.clear();
    }
    for (int i = 0; i < n; ++i) {
        std::array<double, 6> swept{};
        std::array<bool, 6> staged{};
        double closingArea = 0.0;
        const Column& column = columns[i];
        const auto& rock = column.load.sinking;
        const double solid = 1.0 - planet.magmaShare[i];
        const double buoyancy = std::clamp(solid * rock.excessKgM2 / 1.0e6, 0.0, 1.0);
        // Coherent slab subduction requires a sufficiently cooled, rigid plate
        // (>= 32 km conductive lid; Stern 2002; van Hunen & van den Berg 2008);
        // hot thin Hadean lids operate in a plutonic-squishy-lid regime instead.
        const bool coherentSlab = !rock.continental && column.lidM >= 32'000.0;
        const double deepBuoyancy = coherentSlab ? std::clamp(solid * rock.eclogiteExcessKgM2 / 1.0e6, 0.0, 1.0) : 0.0;
        if (column.lidM > 0.0 && (openedCells.empty() || !openedCells[i])) {
            int bestEdge = -1;
            double bestSlide = 0.0;
            std::array<double, 6> candidateSlide{};
            std::array<bool, 6> candidateStaged{};
            for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                const int edgeIndex = grid.cellEdges[i][k];
                const auto& edge = grid.edges[edgeIndex];
                const int other = grid.neighbors[i][k];
                if (columns[other].lidM <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
                const bool established = planet.tectonics.slabBasalt[i][k] > 0.0;
                const int slot = pathSlot.empty() ? -1 : pathSlot[edgeIndex];
                if (slot >= 0) {
                    if (paths[slot].donor != i) continue;
                    staged[k] = true;
                } else if (!established) {
                    if (rock.continental) continue;
                    if (!columns[other].load.sinking.continental &&
                        rock.excessKgM2 <= columns[other].load.sinking.excessKgM2) continue;
                }
                const double closing = dot(planet.velocity[edge.left] - planet.velocity[edge.right], edge.normal);
                if (closing <= 0.0) continue;
                const bool rollbackTrench = nearActiveTrench[size_t(i)] != 0 && coherentSlab && deepBuoyancy > 0.0;
                const double deepPull = slabPullMass.empty() ? 0.0 : slabPullMass[i][k];
                if (compression.empty() && !staged[k] && established && buoyancy > 0.0) {
                    swept[k] = closing * edge.length * buoyancy;
                } else if (!compression.empty() && (staged[k] || (column.load.sinkingLidM > 0.0 && (deepBuoyancy > 0.0 || rock.excessKgM2 > columns[other].load.sinking.excessKgM2)))) {
                    const double damage = std::max(planet.tectonics.damage[i], planet.tectonics.damage[other]);
                    const double attached = deepPull + (slot >= 0 ? paths[slot].path.signedAttachedKg : 0.0);
                    double slide = 0.0;
                    if (slot < 0 && ((established && deepPull > 0.0 && deepBuoyancy > 0.0) ||
                        (rollbackTrench && damage > 0.20))) {
                        // Active or rolling-back trench feeds directly into the deep slab
                        // at the convergence rate without re-paying initiation from zero depth.
                        slide = closing * dtYears * solid * deepBuoyancy;
                        candidateSlide[k] = slide;
                        candidateStaged[k] = false;
                    } else if (staged[k] || coherentSlab || rock.excessKgM2 > columns[other].load.sinking.excessKgM2) {
                        const double effectiveExcess = deepBuoyancy > 0.0
                            ? std::max(rock.excessKgM2, 0.5 * rock.eclogiteExcessKgM2) : rock.excessKgM2;
                        const double effectiveAttached = deepBuoyancy > 0.0 ? std::max(0.0, attached) : attached;
                        slide = forcedSlideM(edge, compression[edgeIndex], column.lidM, damage,
                                             effectiveExcess, effectiveAttached,
                                             closing * dtYears * solid);
                        candidateSlide[k] = slide;
                        candidateStaged[k] = staged[k] || slide > 0.0;
                    }
                    if (slide > bestSlide) {
                        bestSlide = slide;
                        bestEdge = k;
                    }
                }
            }
            // A plate cell subducts along its dominant trench face (plus any already
            // staged path), avoiding chaotic multi-edge checkerboard subduction.
            for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                if (candidateSlide[k] > 0.0 && (int(k) == bestEdge || staged[k])) {
                    const int edgeIndex = grid.cellEdges[i][k];
                    const auto& edge = grid.edges[edgeIndex];
                    swept[k] = candidateSlide[k] * edge.length / dtYears;
                    staged[k] = candidateStaged[k];
                }
                if (swept[k] > 0.0 && !edgeFlux.empty()) {
                    const int edgeIndex = grid.cellEdges[i][k];
                    const auto& edge = grid.edges[edgeIndex];
                    const double sign = edge.left == i ? 1.0 : -1.0;
                    if (edgeFlux[edgeIndex] * sign > 0.0)
                        edgeFlux[edgeIndex] -= sign * std::min(std::abs(edgeFlux[edgeIndex]), swept[k]);
                }
                closingArea += swept[k];
            }
        }

        const double area = grid.area[i];
        const double sinking = -exact::expm1(-dtYears * closingArea / area);
        // The accepted area carries the deep HP excess weight (thermal root + eclogitized
        // basalt) when entering an active deep slab, or surface excess when called without
        // compression in unit fixtures.
        const double activeExcess = compression.empty() ? std::max(0.0, rock.excessKgM2)
            : std::max(0.0, std::max(rock.excessKgM2, rock.eclogiteExcessKgM2));
        const double enteredMass = sinking * area * activeExcess;
        if (hasLid) {
            // Debited lid covers the sinking layers and their mantle root.
            planet.solidLid[i] = float(column.lidM - column.load.sinkingLidM * sinking);
            remainingLid += area * planet.solidLid[i];
            surfaceArea += area;
        }
        const double fullBasaltM = planet.basalt[i] / area;
        const double attachedBasalt = planet.basalt[i] * rock.basaltShare;
        const double basalt = attachedBasalt * sinking;
        const double sedimentShare = sinking * rock.sedimentShare;
        const double basaltSediment = planet.basaltSediment[i] * sedimentShare;
        const double felsicSediment = planet.sediment[i] * sedimentShare;
        // When integrated with surface edgeFlux (which deducts subducted area
        // before moveSphereCrust), buoyant felsic terranes riding on the
        // subducting plate cannot sink (Cloos 1993; Cawood et al. 2009) and
        // scrape off onto the overriding plate margin across the trench.
        const double scrapedFelsic = (!edgeFlux.empty() && closingArea > 0.0) ? planet.felsic[i] * sinking : 0.0;
        planet.felsic[i] -= scrapedFelsic;
        double residue = 0.0;
        SlabWater withdrawn;
        if (!planet.alteredCrust.empty() && sinking > 0.0) {
            auto& altered = planet.alteredCrust[i];
            residue = altered.residue * (sinking * rock.residueShare);
            altered.residue -= residue;
            withdrawn = withdrawSlabHydration(altered, area, planet.basalt[i], attachedBasalt, sinking);
            sinkingWater += withdrawn.shallow + withdrawn.buried;
        }
        planet.basalt[i] -= basalt;
        planet.basaltSediment[i] -= basaltSediment;
        planet.sediment[i] -= felsicSediment;
        for (uint8_t k = 0; k < grid.degree[i]; ++k) {
            // Each buried contact retains its dip direction as it drains.
            double& slab = planet.tectonics.slabBasalt[i][k];
            const double recycled = slab * drained;
            recycledBasalt += recycled;
            const double share = closingArea > 0.0 ? swept[k] / closingArea : 0.0;
            if (scrapedFelsic > 0.0 && share > 0.0)
                accretedFelsic[size_t(grid.neighbors[i][k])] += scrapedFelsic * share;
            SlabPathAdvance delivery;
            if (staged[k]) {
                const int edgeIndex = grid.cellEdges[i][k];
                int& slot = pathSlot[edgeIndex];
                if (slot < 0) {
                    slot = int(paths.size());
                    paths.push_back({i, edgeIndex, {}});
                }
                const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
                const double basaltTop = column.load.basaltBaseM - fullBasaltM;
                const double solidBasaltM = attachedBasalt / area;
                const double topPressure = sphereSurfaceOverburden(planet, size_t(i)) + Gravity *
                    std::max(0.0, column.load.basaltBaseLoadKgM2 - BasaltDensity * fullBasaltM);
                const double middle = column.lidM > 0.0 ? (basaltTop + 0.5 * solidBasaltM) / column.lidM : 0.0;
                const double basaltKelvin = std::lerp(localSurface, PrimordialSolidusK, std::clamp(middle, 0.0, 1.0));
                const double depth = sinking * area * share / grid.edges[edgeIndex].length;
                const double carbonate = (basalt + basaltSediment) * share * carbonatePerMafic;
                shallowCarbon += carbonate;
                delivery = advanceSlabPath(paths[slot].path, depth,
                    {{basalt * share, basaltSediment * share, felsicSediment * share, residue * share,
                      withdrawn.shallow * share, withdrawn.buried * share, carbonate},
                     topPressure, topPressure + Gravity * BasaltDensity * solidBasaltM, basaltKelvin,
                     sinking * area * share * rock.thermalExcessKgM2, column.load.sinkingLidM},
                     dtYears, planet.state.mantlePotentialKelvin + planet.mantleTemp[i]);
            } else {
                delivery = {{basalt * share, basaltSediment * share, felsicSediment * share, residue * share,
                             withdrawn.shallow * share, withdrawn.buried * share}, enteredMass * share};
                sunkMaficHost += (basalt + basaltSediment) * share;
            }
            const auto material = delivery.delivered;
            arrivingCarbon += material.carbonateMol;
            slab += material.basalt + material.basaltSediment + material.residue - recycled;
            sinkingFelsic += material.felsicSediment;
            if (delivery.deliveredExcessKg != 0.0 && slabPullMass.empty()) slabPullMass.resize(n);
            if (!slabPullMass.empty()) {
                double& mass = slabPullMass[i][k];
                mass = column.lidM > 0.0 ? mass * (1.0 - drained) + delivery.deliveredExcessKg : 0.0;
            }
            double released = 0.0;
            if (!slabWater.empty()) {
                // Arrivals start transit before they can dehydrate.
                auto& water = slabWater[i][k];
                const double shallow = water.shallow * drained;
                const double buried = water.buried * drained;
                water.shallow += material.shallowWater - shallow;
                water.buried += material.buriedWater - buried;
                remainingWater += water.shallow + water.buried;
                released = shallow * shallowReturn + buried * buriedReturn;
                returnedWater += released;
                retainedWater += (shallow + buried) - released;
            }
            if (recycled <= 0.0 && released <= 0.0) continue;
            if (!arcGeometry || arcGeometry->grid != planet.grid)
                arcGeometry = buildArcGeometry(planet.grid, workers);
            const int32_t edge = grid.cellEdges[i][k];
            const int side = grid.edges[edge].left == i ? 0 : 1;
            supplyWedge(arcSupply, arcGeometry->wedge[edge][side], {recycled, released});
        }
    }
    for (int i = 0; i < n; ++i) planet.felsic[i] += accretedFelsic[size_t(i)];
    std::erase_if(paths, [](const SlabPathContact& contact) { return contact.path.pending.empty(); });
    std::sort(paths.begin(), paths.end(), [](const SlabPathContact& a, const SlabPathContact& b) {
        return a.donor < b.donor || (a.donor == b.donor && a.edge < b.edge);
    });
    for (const auto& contact : paths) {
        const auto material = slabPathInventory(contact.path);
        remainingWater += material.shallowWater + material.buriedWater;
    }
    planet.ledger.interiorFelsic += sinkingFelsic;
    planet.ledger.interiorBasalt += recycledBasalt;
    releaseBoundWater(planet, sinkingWater, CrustWaterDestination::Slab);
    releaseSlabWater(planet, remainingWater, returnedWater, retainedWater);
    if (returnedWater > 0.0 && !planet.marineCellM3.empty())
        for (size_t cell = 0; cell < arcSupply.size(); ++cell)
            placeSphereSurfaceWater(planet, cell, arcSupply[cell].water);
    // Bulk marine carbonate follows the turnover of its mafic substrate.
    const double carbonateSinking = maficHost > 0.0 ? sunkMaficHost / maficHost : 0.0;
    stepSlabCarbon(planet, carbonateSinking, drained);
    planet.carbon.carbonateMol = std::max(0.0, planet.carbon.carbonateMol - shallowCarbon);
    planet.carbon.slabMol += arrivingCarbon;
    planet.carbon.mantleMol += detachedCarbon;
    planet.carbon.silicateCalciumMol += detachedCarbon;
    if (hasLid) planet.state.lithosphereM = remainingLid / surfaceArea;
    return arcSupply;
}

} // namespace derivean::sim
