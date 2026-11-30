// Contact motion, attached rock and water all use the same swept area.
// Transit and arc projection stay in that contact's owner (380 lines).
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
    // McKenzie's effective bending and fault resistance for an incipient
    // dipping contact (Gurnis et al. 2004, §3, credits/planet.md). The
    // descending column sets the bending section. Damage weakens the contact.
    constexpr double contactStressPa = 80e6;
    const double hinge = contactStressPa * donorLid * (1.0 - 0.96 * damage);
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
    constexpr double forcePerMass = 0.10 * Gravity;
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const Vec3 across = grid.centre[grid.neighbors[cell][k]];
        const Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * (attached[k] * forcePerMass);
    }
    return pull;
}

std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers,
                                        std::span<const double> compression, std::span<const uint8_t> openedCells) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    if ((!compression.empty() && compression.size() != grid.edges.size()) ||
        (!openedCells.empty() && openedCells.size() != size_t(n))) throw std::invalid_argument("subduction fields do not match the grid");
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
    // van Keken et al. (2011), §§25, 30 and Table 3, credits/planet.md.
    // Use the upper-crust water loss and the lower-crust loss as end members.
    constexpr double shallowReturn = 0.89;
    constexpr double buriedReturn = 0.34;

    const auto prepareColumns = [&](int first, int last) {
        for (int i = first; i < last; ++i) {
            columns[i] = {lithosphereDepthAt(planet, size_t(i)), sphereColumnLoadAt(planet, size_t(i))};
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, prepareColumns, 2048);
    else prepareColumns(0, n);
    const double drained = -exact::expm1(-dtYears / (28.0 * Myr));
    double sinkingFelsic = 0.0, recycledBasalt = 0.0, sinkingWater = 0.0;
    double remainingWater = 0.0, returnedWater = 0.0, retainedWater = 0.0;
    double remainingLid = 0.0, surfaceArea = 0.0;
    double maficHost = 0.0, sunkMaficHost = 0.0;
    if (planet.carbon.carbonateMol > 0.0)
        for (int i = 0; i < n; ++i) maficHost += planet.basalt[i] + planet.basaltSediment[i];
    const double carbonatePerMafic = maficHost > 0.0 ? planet.carbon.carbonateMol / maficHost : 0.0;
    double shallowCarbon = 0.0, arrivingCarbon = 0.0, detachedCarbon = 0.0;
    std::vector<int> pathSlot(!compression.empty() || !paths.empty() ? grid.edges.size() : 0, -1);
    for (size_t slot = 0; slot < paths.size(); ++slot) {
        auto& contact = paths[slot];
        const auto& edge = grid.edges[contact.edge];
        const bool disconnected = columns[edge.left].lidM <= 0.0 || columns[edge.right].lidM <= 0.0 ||
            (!openedCells.empty() && (openedCells[edge.left] || openedCells[edge.right]));
        if (!disconnected) {
            pathSlot[contact.edge] = int(slot);
            continue;
        }
        const auto rock = slabPathInventory(contact.path);
        recycledBasalt += rock.basalt + rock.basaltSediment + rock.residue;
        sinkingFelsic += rock.felsicSediment;
        retainedWater += rock.shallowWater + rock.buriedWater;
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
        if (column.lidM > 0.0 && (openedCells.empty() || !openedCells[i])) {
            for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                const int edgeIndex = grid.cellEdges[i][k];
                const auto& edge = grid.edges[edgeIndex];
                const int other = grid.neighbors[i][k];
                if (columns[other].lidM <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
                const int slot = pathSlot.empty() ? -1 : pathSlot[edgeIndex];
                if (slot >= 0) {
                    if (paths[slot].donor != i) continue;
                    staged[k] = true;
                } else if (rock.excessKgM2 <= columns[other].load.sinking.excessKgM2) continue;
                // The denser side descends at a converging boundary (Stern
                // 2002, credits/planet.md) in proportion to the area swept.
                const double closing = dot(planet.velocity[edge.left] - planet.velocity[edge.right], edge.normal);
                if (closing <= 0.0) continue;
                // With no current membrane force, a caller may update an
                // established deep stock. All new contacts have to pay for entry.
                const bool established = planet.tectonics.slabBasalt[i][k] > 0.0;
                if (compression.empty() && !staged[k] && established && buoyancy > 0.0) {
                    swept[k] = closing * edge.length * buoyancy;
                } else if (!compression.empty() && (staged[k] || column.load.sinkingLidM > 0.0)) {
                    const double damage = std::max(planet.tectonics.damage[i], planet.tectonics.damage[other]);
                    const double deep = slabPullMass.empty() ? 0.0 : slabPullMass[i][k];
                    const double attached = deep + (slot >= 0 ? paths[slot].path.signedAttachedKg : 0.0);
                    const double slide = forcedSlideM(edge, compression[edgeIndex], column.lidM, damage,
                                                       rock.excessKgM2, attached,
                                                       closing * dtYears * solid);
                    swept[k] = slide * edge.length / dtYears;
                    staged[k] = staged[k] || swept[k] > 0.0;
                }
                closingArea += swept[k];
            }
        }

        const double area = grid.area[i];
        const double sinking = -exact::expm1(-dtYears * closingArea / area);
        // The accepted area carries the excess weight of exactly the
        // solid layer fractions and root that leave this column.
        const double enteredMass = sinking * area * std::max(0.0, rock.excessKgM2);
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
