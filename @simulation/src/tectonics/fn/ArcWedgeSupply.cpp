#include "tectonics/fn/SubductionInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustHydration.hpp"

#include <algorithm>
#include <utility>

namespace derivean::tectonics {

geometry::Vec3 subductionParallelTransport(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

// Projects volcanic-arc delivery `arcOffsetM` behind the trench along the overriding
// great-circle normal on the icosahedral mesh (Syracuse & Abers 2006; Lallemand et al. 2005).
grid::TriangleSample projectArcWedge(const grid::IcoGrid& mesh, int32_t edgeIndex, int side, double arcOffsetM) {
    const auto& edge = mesh.edges[std::size_t(edgeIndex)];
    const double angle = std::clamp(arcOffsetM, 0.0, geometry::PlanetRadius) / geometry::PlanetRadius;
    double across = 0.0, along = 1.0;
    core::exact::sincos(angle, across, along);
    const geometry::Vec3 trench = normalized(mesh.centre[std::size_t(edge.left)] + mesh.centre[std::size_t(edge.right)]) * along;
    const geometry::Vec3 toward = edge.normal * (side == 0 ? 1.0 : -1.0);
    const int32_t overriding = side == 0 ? edge.right : edge.left;
    auto wedge = grid::locateTriangle(mesh, trench + toward * across, overriding);
    double weight = 0.0;
    for (std::size_t k = 0; k < wedge.v.size(); ++k) {
        if (dot(mesh.centre[std::size_t(wedge.v[k])], toward) <= 0.0) wedge.w[k] = 0.0;
        weight += wedge.w[k];
    }
    if (weight > 0.0) {
        for (double& share : wedge.w) share /= weight;
    } else {
        wedge = {{overriding, overriding, overriding}, {1.0, 0.0, 0.0}};
    }
    return wedge;
}

std::shared_ptr<const ArcGeometry> buildArcGeometry(std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers) {
    auto geometry = std::make_shared<ArcGeometry>();
    geometry->grid = std::move(grid);
    const grid::IcoGrid& mesh = *geometry->grid;
    geometry->wedge.resize(mesh.edges.size());

    // Syracuse & Abers (2006), Fig. 8b, credits/planet.md. Baseline cache at the midpoint
    // of the measured interquartile interval (SlabArcOffsetM = 227.5 km); dynamic-dip slabs
    // project via projectArcWedge(mesh, edge, side, slabArcOffsetM(dipRad)).
    const auto build = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            geometry->wedge[std::size_t(e)][0] = projectArcWedge(mesh, e, 0, petrology::SlabArcOffsetM);
            geometry->wedge[std::size_t(e)][1] = projectArcWedge(mesh, e, 1, petrology::SlabArcOffsetM);
        }
    };
    const int edges = int(mesh.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, build, 2048);
    else build(0, edges);
    return geometry;
}

void supplyWedge(std::span<ArcSupply> arc, const grid::TriangleSample& wedge, ArcSupply released,
                 std::vector<int32_t>* touchedCells, std::vector<double>* stepArcWater) {
    const auto addCell = [&](int32_t cell, double basalt, double water, double sweptAreaM2,
                             double activeLengthMYears, double dipLengthMYears) {
        auto& dst = arc[std::size_t(cell)];
        dst.basalt += basalt;
        dst.water += water;
        dst.sweptAreaM2 += sweptAreaM2;
        dst.activeLengthMYears += activeLengthMYears;
        dst.dipLengthMYears += dipLengthMYears;
        if (stepArcWater && water > 0.0) {
            if ((*stepArcWater)[std::size_t(cell)] == 0.0 && touchedCells) touchedCells->push_back(cell);
            (*stepArcWater)[std::size_t(cell)] += water;
        }
    };
    const std::size_t largest = std::size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    ArcSupply remainder = released;
    for (std::size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double basalt = released.basalt * wedge.w[k];
        const double water = released.water * wedge.w[k];
        const double area = released.sweptAreaM2 * wedge.w[k];
        const double lengthTime = released.activeLengthMYears * wedge.w[k];
        const double dipLengthTime = released.dipLengthMYears * wedge.w[k];
        addCell(wedge.v[k], basalt, water, area, lengthTime, dipLengthTime);
        remainder.basalt -= basalt;
        remainder.water -= water;
        remainder.sweptAreaM2 -= area;
        remainder.activeLengthMYears -= lengthTime;
        remainder.dipLengthMYears -= dipLengthTime;
    }
    addCell(wedge.v[largest], remainder.basalt, remainder.water, remainder.sweptAreaM2,
            remainder.activeLengthMYears, remainder.dipLengthMYears);
}

void supplySedimentMelt(std::span<MagmaticCrust> magma, const grid::TriangleSample& wedge, MagmaticStock melt) {
    const std::size_t largest = std::size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    MagmaticStock remainder = melt;
    for (std::size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double vol = melt.volume * wedge.w[k];
        const double enth = melt.enthalpy * wedge.w[k];
        const double wat = melt.water * wedge.w[k];
        auto& dst = magma[std::size_t(wedge.v[k])].felsic;
        dst.volume += vol;
        dst.enthalpy += enth;
        dst.water += wat;
        remainder.volume -= vol;
        remainder.enthalpy -= enth;
        remainder.water -= wat;
    }
    auto& dst = magma[std::size_t(wedge.v[largest])].felsic;
    dst.volume += remainder.volume;
    dst.enthalpy += remainder.enthalpy;
    dst.water += remainder.water;
}

void relaminateFelsic(std::span<double> felsic, const grid::TriangleSample& wedge, double volume) {
    if (felsic.empty() || !(volume > 0.0)) return;
    const std::size_t largest = std::size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    double remainder = volume;
    for (std::size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double vol = volume * wedge.w[k];
        felsic[std::size_t(wedge.v[k])] += vol;
        remainder -= vol;
    }
    felsic[std::size_t(wedge.v[largest])] += remainder;
}

SlabWater withdrawSlabHydration(CrustAlteration& crust, double area, double basalt, double attached, double swept) {
    if (attached <= 0.0 || swept <= 0.0) return {};
    const double upper = std::min(basalt, area * petrology::CrustHydrationDepthM);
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

} // namespace derivean::tectonics
